import math
from snakemake.workflow import workflow
import os

# Assign config variables
proteomes = config['proteomes']
output_directory = config['output_directory']
min_genes = config['min_genes']

# Get relative script directories from workflow location
snakemake_dir = f'{workflow.basedir}/bin'
snakemake_envs = f'{workflow.basedir}/envs'
rename_proteomes = f'{snakemake_dir}/rename_proteomes.py'
explode_clusters = f'{snakemake_dir}/explode_clusters.py'
subset_clusters = f'{snakemake_dir}/Matrix_Subset_Clusters.py'
generate_speciesrax_families = f'{snakemake_dir}/generate_speciesrax_families.py'
validate_gene_trees = f'{snakemake_dir}/validate_trees.r'
prep_for_tax2tree = f'{snakemake_dir}/prep_for_tax2tree.py'
taxonomies = f'{workflow.basedir}/taxonomies'

print("Found {} proteomes to process, writing to {}".format(len(proteomes), output_directory))
        
rule all:
    input:
        f'{output_directory}/12_final_species_tree/plover_species_tree.tree'

###########################
##### GENERATE CLUSTERS #####
###########################

rule rename_and_concatenate_proteomes:
    input:
        proteomes
    output:
        fasta=f'{output_directory}/1_proteomes.fasta',
        done=touch(f'{output_directory}/done/1_proteomes.fasta.done'),
    params:
        space_sep = lambda wildcards, input, output, threads: ' '.join(input)
    resources:
        mem_mb = 10000, #Bacilli used ~4GB so this is overkill but at least it won't crash
    log:
        f'{output_directory}/'+'logs/1_rename_and_concatenate_proteomes.log'
    conda:
        "envs/General.yml" 
    shell:
        # Necessary at least because phanotate makes some duplicate names?
        '{rename_proteomes} --proteome-files {params.space_sep} > {output.fasta} 2> {log}'

rule orthology_cluster:
    input:
        f'{output_directory}/1_proteomes.fasta'
    output:
        clusters=f'{output_directory}/2_shared_genes_detection/orthology_cluster.tsv',
        done=touch(f'{output_directory}/done/2_shared_genes_detection.done'),
    threads:
        32
    params:
        output_prefix = lambda wildcards, input, output, threads: output.clusters.replace('_cluster.tsv','')
    resources:
        mem_mb = 10000, #Bacilli used ~4GB so this is overkill but at least it won't crash
        runtime = "5d",
    conda:
        "envs/mmseqs2-v14.7e284.yml"
    log:
        f'{output_directory}/'+'logs/2_shared_genes_detection.log'
    shell:
        'mmseqs easy-cluster --cluster-mode 1 -c 0.8 {input} {params.output_prefix} tmp --threads {threads} &> {log}'

checkpoint explode_cluster_seqs:
    input:
        proteomes=f'{output_directory}/1_proteomes.fasta',
        clusters=f'{output_directory}/2_shared_genes_detection/orthology_cluster.tsv'
    output:
        done = directory(f'{output_directory}/3_all_shared_genes_seqs/3.0_original_seqs'),
    log:
        f'{output_directory}/'+'logs/3_all_shared_genes_seqs.log'
    resources:
        mem_mb = 10000, 
    conda:
        "envs/General.yml" 
    shell:
        'mkdir -p {output_directory}/3_all_shared_genes_seqs/ && mkdir -p {output_directory}/3_all_shared_genes_seqs/3.0_original_seqs/ && {explode_clusters} --mmseqs-clusters {input.clusters} --proteome {input.proteomes} --output-directory {output_directory}/3_all_shared_genes_seqs/3.0_original_seqs &> {log}'

###########################################################
##### CHECKPOINT: COUNT FIRST FEW CLUSTERS MADE AND REFINE #####
###########################################################

def detect_initial_clusters(wildcards):
    checkpoint_output = checkpoints.explode_cluster_seqs.get(**wildcards).output[0]
    cluster = expand(f"{output_directory}/3_all_shared_genes_seqs/3.4_hhsearch/"+"{cluster}.hhr", cluster = glob_wildcards(os.path.join(checkpoint_output, "{cluster}.faa")).cluster)
    return [cluster for cluster in cluster]

rule initial_famsa:
    input:
        faa = f"{output_directory}/3_all_shared_genes_seqs/3.0_original_seqs/"+"{cluster}.faa"
    output:
        aln = f"{output_directory}/3_all_shared_genes_seqs/3.1_famsa/"+"{cluster}.aln"
    conda:
        "envs/famsa.yml"
    shell:
        'mkdir -p {output_directory}/3_all_shared_genes_seqs/3.1_famsa && famsa {input.faa} {output.aln}'

rule hhmakes:
    input:
        aln = f"{output_directory}/3_all_shared_genes_seqs/3.1_famsa/"+"{cluster}.aln"
    output:
        hhm = f"{output_directory}/3_all_shared_genes_seqs/3.2_hhmakes/"+"{cluster}.hhm"
    conda:
        "hhsuite"
    shell:
        'mkdir -p {output_directory}/3_all_shared_genes_seqs/3.2_hhmakes && /home/n10461116/git/hh-suite/hh-suite/build/bin/hhmake -i {input.aln} -o {output.hhm}'

rule ffindex_build:
    input:
        files = expand(f"{output_directory}/3_all_shared_genes_seqs/3.1_famsa/"+"{cluster}.aln", cluster=glob_wildcards(f"{output_directory}/3_all_shared_genes_seqs/3.0_original_seqs/{{cluster}}.faa").cluster),
    output:
        data = f"{output_directory}/3_all_shared_genes_seqs/3.3_ffindex/dbs_a3m_wo_ss.ffdata",
        index = f"{output_directory}/3_all_shared_genes_seqs/3.3_ffindex/dbs_a3m_wo_ss.ffindex",
    conda:
        "hhsuite"
    params:
        input_folder = f"{output_directory}/3_all_shared_genes_seqs/3.1_famsa/"
    shell:
        """
        mkdir -p {output_directory}/3_all_shared_genes_seqs/3.3_ffindex && /home/n10461116/git/hh-suite/hh-suite/build/bin/ffindex_build -s {output_directory}/3_all_shared_genes_seqs/3.3_ffindex/dbs_msa.ff{{data,index}}  {params.input_folder}
        /home/n10461116/git/hh-suite/hh-suite/build/bin/ffindex_apply {output_directory}/3_all_shared_genes_seqs/3.3_ffindex/dbs_msa.ff{{data,index}} \
        -i {output_directory}/3_all_shared_genes_seqs/3.3_ffindex/dbs_a3m_wo_ss.ffindex -d {output_directory}/3_all_shared_genes_seqs/3.3_ffindex/dbs_a3m_wo_ss.ffdata \
        -- /home/n10461116/git/hh-suite/hh-suite/build/bin/hhconsensus -M 50 -maxres 65535 -i stdin -oa3m stdout -v 0
        """

rule rename_ffindex:
    input:
        data = f"{output_directory}/3_all_shared_genes_seqs/3.3_ffindex/dbs_a3m_wo_ss.ffdata",
        index = f"{output_directory}/3_all_shared_genes_seqs/3.3_ffindex/dbs_a3m_wo_ss.ffindex",
    output:
        data = f"{output_directory}/3_all_shared_genes_seqs/3.3_ffindex/dbs_a3m.ffdata",
        index = f"{output_directory}/3_all_shared_genes_seqs/3.3_ffindex/dbs_a3m.ffindex",
    shell:
        """
        rm {output_directory}/3_all_shared_genes_seqs/3.3_ffindex/dbs_msa.ff{{data,index}}
        mv {input.data} {output.data}
        mv {input.index} {output.index}
        """

rule ffindex_apply:
    input:
        data = f"{output_directory}/3_all_shared_genes_seqs/3.3_ffindex/dbs_a3m.ffdata",
        index = f"{output_directory}/3_all_shared_genes_seqs/3.3_ffindex/dbs_a3m.ffindex",
    output:
        data_done = f"{output_directory}/3_all_shared_genes_seqs/3.3_ffindex/dbs_hmm.ffdata",
        index_done = f"{output_directory}/3_all_shared_genes_seqs/3.3_ffindex/dbs_hmm.ffindex",
    conda:
        "hhsuite"
    shell:
        """
        /home/n10461116/git/hh-suite/hh-suite/build/bin/ffindex_apply {output_directory}/3_all_shared_genes_seqs/3.3_ffindex/dbs_a3m.ff{{data,index}} \
        -i {output_directory}/3_all_shared_genes_seqs/3.3_ffindex/dbs_hmm.ffindex -d {output_directory}/3_all_shared_genes_seqs/3.3_ffindex/dbs_hmm.ffdata -- /home/n10461116/git/hh-suite/hh-suite/build/bin/hhmake -i stdin -o stdout -v 0
        """

rule cstranslate:
    input:
        data = f"{output_directory}/3_all_shared_genes_seqs/3.3_ffindex/dbs_hmm.ffdata",
        index = f"{output_directory}/3_all_shared_genes_seqs/3.3_ffindex/dbs_hmm.ffindex",
    output:
        data_done = f"{output_directory}/3_all_shared_genes_seqs/3.3_ffindex/dbs_cs219.ffdata",
        index_done = f"{output_directory}/3_all_shared_genes_seqs/3.3_ffindex/dbs_cs219.ffindex",
    conda:
        "hhsuite"
    shell:
        """
        /home/n10461116/git/hh-suite/hh-suite/build/bin/cstranslate -f -x 0.3 -c 4 -I a3m -i {output_directory}/3_all_shared_genes_seqs/3.3_ffindex/dbs_a3m -o {output_directory}/3_all_shared_genes_seqs/3.3_ffindex/dbs_cs219 
        """

rule hhsearch:
    input:
        data = f"{output_directory}/3_all_shared_genes_seqs/3.3_ffindex/dbs_cs219.ffdata",
        index = f"{output_directory}/3_all_shared_genes_seqs/3.3_ffindex/dbs_cs219.ffindex",
        hhm = f"{output_directory}/3_all_shared_genes_seqs/3.2_hhmakes/"+"{cluster}.hhm"
    output:
        out = f"{output_directory}/3_all_shared_genes_seqs/3.4_hhsearch/"+"{cluster}.hhr"
    conda:
        "hhsuite"
    params:
        database = f"{output_directory}/3_all_shared_genes_seqs/3.3_ffindex/dbs"
    shell:
        "mkdir -p {output_directory}/3_all_shared_genes_seqs/3.4_hhsearch && /home/n10461116/git/hh-suite/hh-suite/build/bin/hhsearch -i {input.hhm} -d {params.database} -blasttab {output.out}"

rule concatenate_hhsearch:
    input:
        detect_initial_clusters
    output:
        hhr = f"{output_directory}/3_all_shared_genes_seqs/3.4_hhsearch/0.concatenated.hhr"
    shell:
        # Concatenate all the hhr files into one file
        # Also add the header (also in tsv format): query target #match/tLen alnLen #mismatch #gapOpen qstart qend tstart tend eval score
        """
        cat {output_directory}/3_all_shared_genes_seqs/3.4_hhsearch/*.hhr > {output.hhr}
        echo -e "query\ttarget\tnum_match_or_tLen\talnLen\tnum_mismatch\tnum_gapOpen\tqstart\tqend\ttstart\ttend\teval\tscore" | cat - {output.hhr} > temp && mv temp {output.hhr}
        """

rule single_linkage_clustering:
    input:
        hhr = f"{output_directory}/3_all_shared_genes_seqs/3.4_hhsearch/0.concatenated.hhr"
    output:
        clusters = f"{output_directory}/3_all_shared_genes_seqs/3.4_hhsearch/0.clusters.csv"
    conda:
        "pypy"
    shell:
        """
        pypy /home/n10461116/git/plover/testing/single_linkage_clustering.py --input {output_directory}/3_all_shared_genes_seqs
        """

rule explode_new_clusters:
    input:
        clusters = f"{output_directory}/3_all_shared_genes_seqs/3.4_hhsearch/0.clusters.csv"
    output:
        new_clusters = directory(f"{output_directory}/3_all_shared_genes_seqs/3.5_refined_clusters")
    conda:
        "pypy"
    shell:
        """
        pypy /home/n10461116/git/plover/testing/clusters_to_seq_files.py --input {output_directory}/3_all_shared_genes_seqs
        """

##########################################
##### CONTINUE TO REDUCE CLUSTER COUNT #####
##########################################

rule reduce_cluster_count_choosing:
    input:
        new_clusters = f"{output_directory}/3_all_shared_genes_seqs/3.5_refined_clusters"
    output:
        chosen_paths=f'{output_directory}/4_reduce_count_of_genes_for_analysis/orthology_clusters_subset',
        done=touch(f'{output_directory}/done/4_reduce_count_of_genes_for_analysis.done'),
    conda:
        "envs/subset_clusters.yml"
    log:
        f'{output_directory}/'+'logs/4_reduce_count_of_genes_for_analysis.log'
    resources:
        runtime = "2d",
        mem_mb = 350000, #Bacilli used ~30GB so this is overkill but at least it won't crash
    threads:
        1
    params:
        cluster_dir = f'{output_directory}/3_all_shared_genes_seqs/3.5_refined_clusters',
        min_genes = min_genes,
    shell:
        """
        {subset_clusters} --cluster-fasta-files {params.cluster_dir} --min-covers {params.min_genes} --output-directory {output_directory} 2> {log}
        """

checkpoint reduce_cluster_count_softlink:
    input:
        chosen_paths=f'{output_directory}/4_reduce_count_of_genes_for_analysis/orthology_clusters_subset',
        done=f'{output_directory}/done/4_reduce_count_of_genes_for_analysis.done'
    output:
        cluster_dir = directory(f'{output_directory}/5_chosen_shared_genes')        
    conda:
        "envs/General.yml" 
    shell:
        'mkdir -p {output} && cat {input.chosen_paths} |parallel ln -nsf {{}} {output.cluster_dir}/'

#########################################
##### CHECKPOINT: COUNT CLUSTERS MADE #####
#########################################

def detect_groups(wildcards):
    checkpoint_output = checkpoints.reduce_cluster_count_softlink.get(**wildcards).output[0]
    groups = expand(f"{output_directory}/done/8_gene_trees_done/" + "{group}.done", group = glob_wildcards(os.path.join(checkpoint_output, "{group}.faa")).group)
    return [group for group in groups]

##########################
##### PROCESS CLUSTERS #####
##########################

rule align_clusters:
    input:
        unaligned_files = f"{output_directory}/5_chosen_shared_genes/" + "{group}.faa"
    output:
        done = touch(f'{output_directory}/done/6_alignments_done/'+'{group}.done'),
    conda:
        "envs/famsa.yml" 
    threads: 2
    resources:
        mem_mb = 6000, # Very overkill... maybe ?
        runtime = "2d",
    log:
        f'{output_directory}/'+'logs/6_alignments/{group}.log'
    benchmark:
        f'{output_directory}/'+'benchmarks/6_alignments/{group}.txt'
    params:
        output_directory = output_directory,
    shell:
        'mkdir -p {params.output_directory}/6_alignments && famsa -t {threads} {params.output_directory}/5_chosen_shared_genes/{wildcards.group}.faa {params.output_directory}/6_alignments/{wildcards.group}.aln &> {log}'

rule bmge:
    input:
        f'{output_directory}/done/6_alignments_done/'+'{group}.done',
    output:
        touch(f'{output_directory}/done/7_alignment_trimming_done/'+'{group}.done'),
    conda:
        "envs/bmge-v1.12.yml"
    log:
        f'{output_directory}/'+'logs/7_alignment_trimming/{group}.log'
    benchmark:
        f'{output_directory}/'+'benchmarks/7_alignment_trimming/{group}.txt'
    resources:
        mem_mb = 8000,
        runtime = "2d"
    params:
        output_directory = output_directory,
    shell:
        'mkdir -p {params.output_directory}/7_alignment_trimming && bmge -i {params.output_directory}/6_alignments/{wildcards.group}.aln -of {params.output_directory}/7_alignment_trimming/{wildcards.group}.bmge -t AA -m BLOSUM30 &> {log}'

# rule gene_trees:
#     input:
#         f'{output_directory}/done/7_alignment_trimming_done/'+'{group}.done',
#     output:
#         touch(f'{output_directory}/done/8_gene_trees_done/'+'{group}.done'),
#     conda:
#         "envs/iqtree-v2.2.2.9.yml"
#     threads: 20
#     resources:
#         mem_mb = 80000,
#     log:
#         f'{output_directory}/'+'logs/8_gene_trees/{group}.log'
#     benchmark:
#         f'{output_directory}/'+'benchmarks/8_gene_trees/{group}.txt'
#     params:
#         output_directory = output_directory,
#     shell:
#         'mkdir -p {params.output_directory}/8_gene_trees && iqtree -st AA -s {params.output_directory}/7_alignment_trimming/{wildcards.group}.bmge --redo -keep-ident -nt {threads} -madd LG4X,LG4M,LG+C10,LG+C20,LG+C30,LG+C40,LG+C50,LG+C60,C10,C20,C30,C40,C50,C60 -m TEST -bb 1000 -alrt 1000 -pre {params.output_directory}/8_gene_trees/{wildcards.group} &> {log}'

rule gene_trees:
    input:
        f'{output_directory}/done/7_alignment_trimming_done/'+'{group}.done',
    output:
        touch(f'{output_directory}/done/8_gene_trees_done/'+'{group}.done'),
    conda:
        "envs/iqtree-v2.2.2.9.yml"
    threads: 20
    resources:
        mem_mb = 80000,
    log:
        f'{output_directory}/'+'logs/8_gene_trees/{group}.log'
    benchmark:
        f'{output_directory}/'+'benchmarks/8_gene_trees/{group}.txt'
    params:
        output_directory = output_directory,
    shell:
        'mkdir -p {params.output_directory}/8_gene_trees && iqtree -st AA -s {params.output_directory}/7_alignment_trimming/{wildcards.group}.bmge --redo -keep-ident -nt {threads} -m LG+G -bb 1000 -alrt 1000 -pre {params.output_directory}/8_gene_trees/{wildcards.group} &> {log}'


rule gene_trees_done:
    input:
        detect_groups
    output:
        touch(f'{output_directory}/done/8_all_gene_trees_done.done')

rule validate_gene_trees:
    input:
        f'{output_directory}/done/8_all_gene_trees_done.done'
    output:
        touch(f'{output_directory}/done/8.5_gene_trees_validated.done')
    conda:
        "envs/ape_R.yml"
    shell:
        'Rscript {validate_gene_trees} --tree-files {output_directory}/8_gene_trees'

rule generate_speciesrax_families:
    input:
        f'{output_directory}/done/8.5_gene_trees_validated.done'
    output:
        families_done = touch(f'{output_directory}/done/9_speciesrax_families.done'),
        families = f'{output_directory}/9_families.txt'
    conda:
        "envs/General.yml"
    resources:
        mem_mb = 1000,
        runtime = "1d"
    params:
        gene_trees_directory = f'{output_directory}/8_gene_trees',
        clusters_exploded_directory = f'{output_directory}/5_chosen_shared_genes'
    shell:
        '{generate_speciesrax_families} --gene-trees-directory {params.gene_trees_directory} --clusters-exploded-directory {params.clusters_exploded_directory} > {output.families}'

rule speciesrax:
    input:
        families = f'{output_directory}/9_families.txt'
    output:
        done = touch(f'{output_directory}/done/10_speciesrax.done'),
        species_tree = f'{output_directory}/10_speciesrax/species_trees/inferred_species_tree.newick',
    threads: 32
    resources:
        mem_mb = 350_000
    params:
        prefix = lambda wildcards, input, output: output.species_tree.replace('/species_trees/inferred_species_tree.newick', '')
    benchmark:
        f'{output_directory}/benchmarks/10_speciesrax.txt'
    conda:
        "generax-v2.0.4"
    log:
        f'{output_directory}/logs/10_speciesrax.log'
    shell:
        'mpiexec -np {threads} generax --families {input.families} --strategy SKIP --si-strategy HYBRID --species-tree MiniNJ --rec-model UndatedDTL --per-family-rates --prune-species-tree --si-estimate-bl --si-quartet-support --prefix {params.prefix} &> {log}'

rule prep_for_tax2tree:
    input:
        {taxonomies}
    output:
        tsv=f'{output_directory}/11_prepare_taxonomy/taxonomy_for_tax2tree.tsv'
    conda:
        "envs/General.yml"
    resources:
        mem_mb = 1000,
    params:
        middle = f'{output_directory}/11_prepare_taxonomy/prep_for_tax2tree'
    shell:
        "mkdir -p 11_prepare_taxonomy && cut -f1,3 {input} > {params.middle} && {prep_for_tax2tree} --input {params.middle} > {output.tsv}"

rule tax2tree:
    input:
        map=f'{output_directory}/11_prepare_taxonomy/taxonomy_for_tax2tree.tsv',
        species_tree=f'{output_directory}/10_speciesrax/species_trees/inferred_species_tree.newick',
    output:
        tree=f'{output_directory}/12_final_species_tree/plover_species_tree.tree',
    conda:
        "envs/tax2tree.yml",
    resources:
        mem_mb = 1000,
    shell:
        "mkdir -p 12_final_species_tree && t2t decorate --consensus-map {input.map} -o {output.tree} -t {input.species_tree}"