import math
from snakemake.workflow import workflow
import os
import glob

# Assign config variables
# proteomes = config['proteomes']
nucleotides = config['nucleotides']
output_directory = config['output_directory']
min_genes = config['min_genes']

# Get relative script directories from workflow location
snakemake_dir = f'{workflow.basedir}/bin'
snakemake_envs = f'{workflow.basedir}/envs'
orfFinder = f'{snakemake_dir}/ORFfinder'
rename_proteomes = f'{snakemake_dir}/rename_proteomes.py'
explode_clusters = f'{snakemake_dir}/explode_clusters.py'
subset_clusters = f'{snakemake_dir}/Matrix_Subset_Clusters.py'
generate_speciesrax_families = f'{snakemake_dir}/generate_speciesrax_families.py'
validate_gene_trees = f'{snakemake_dir}/validate_trees.r'
prep_for_tax2tree = f'{snakemake_dir}/prep_for_tax2tree.py'
taxonomies = f'{workflow.basedir}/taxonomies'
create_chunks = f'{snakemake_dir}/create_chunks.py'

print("Found {} nucleotides to process, writing to {}".format(len(nucleotides), output_directory))
        
rule all:
    input:
        f'{output_directory}/12_final_species_tree/plover_species_tree.tree'

###########################
##### GENERATE CLUSTERS #####
###########################

rule make_orfs:
    input:
        nucleotides
    output:
        orfs_folder = directory(f'{output_directory}/0_orfs'),
        done=touch(f'{output_directory}/done/0_orfs.done'),
    conda:
        "envs/General.yml"
    shell:
        """
        mkdir -p {output.orfs_folder}
        mkdir -p {output.orfs_folder}/nucleotides
        mkdir -p {output.orfs_folder}/proteins
        export LD_LIBRARY_PATH=$HOME/local/lib:$LD_LIBRARY_PATH 
        export PATH=$HOME/local/bin:$PATH

        for file in {nucleotides}; do
            input_file="$file"
            basename_file_without_extension=$(basename "$file" .fna)  # Or change extension based on your file format
            output_file_n="{output.orfs_folder}/nucleotides/${{basename_file_without_extension}}.ffn"
            output_file_p="{output.orfs_folder}/proteins/${{basename_file_without_extension}}.faa"
            
            {orfFinder} -in "$input_file" -out "$output_file_n" -outfmt 1
            {orfFinder} -in "$input_file" -out "$output_file_p" -outfmt 0
        done
        """

rule rename_and_concatenate_proteomes:
    input:
        f'{output_directory}/done/0_orfs.done'
    output:
        fasta=f'{output_directory}/1_proteomes.fasta',
        nuc_fasta=f'{output_directory}/1_nucleomes.fasta',
        done=touch(f'{output_directory}/done/1_proteomes.fasta.done'),
    params:
        # space_sep = lambda wildcards, input, output, threads: ' '.join(input)
        proteome_path = f'{output_directory}/0_orfs/proteins',
        nucleome_path = f'{output_directory}/0_orfs/nucleotides'
    resources:
        mem_mb = 10000, #Bacilli used ~4GB so this is overkill but at least it won't crash
    log:
        f'{output_directory}/'+'logs/1_rename_and_concatenate_proteomes.log'
    conda:
        "envs/General.yml" 
    shell:
        # Necessary at least because phanotate makes some duplicate names?
        """
        {rename_proteomes} --proteome-files {params.proteome_path} > {output.fasta} 2> {log}
        {rename_proteomes} --proteome-files {params.nucleome_path} > {output.nuc_fasta} 2>> {log}
        """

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

rule explode_cluster_seqs:
    input:
        proteomes=f'{output_directory}/1_proteomes.fasta',
        clusters=f'{output_directory}/2_shared_genes_detection/orthology_cluster.tsv'
    output:
        done = directory(f'{output_directory}/3_all_shared_genes_seqs'),
    log:
        f'{output_directory}/'+'logs/3_all_shared_genes_seqs.log'
    resources:
        mem_mb = 10000, 
    conda:
        "envs/General.yml" 
    shell:
        'mkdir -p {output_directory}/3_all_shared_genes_seqs/ && python {explode_clusters} --mmseqs-clusters {input.clusters} --proteome {input.proteomes} --output-directory {output_directory}/3_all_shared_genes_seqs/ &> {log}'

##########################################
##### CONTINUE TO REDUCE CLUSTER COUNT #####
##########################################

rule reduce_cluster_count_choosing:
    input:
        new_clusters = f"{output_directory}/3_all_shared_genes_seqs"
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
        cluster_dir = f'{output_directory}/3_all_shared_genes_seqs',
        min_genes = min_genes,
    shell:
        """
        {subset_clusters} --cluster-fasta-files {params.cluster_dir} --min-covers {params.min_genes} --output-directory {output_directory} 2> {log}
        """

rule reduce_cluster_count_softlink:
    input:
        chosen_paths=f'{output_directory}/4_reduce_count_of_genes_for_analysis/orthology_clusters_subset',
        done=f'{output_directory}/done/4_reduce_count_of_genes_for_analysis.done'
    output:
        cluster_dir = directory(f'{output_directory}/5_chosen_shared_genes')        
    conda:
        "envs/General.yml" 
    shell:
        'mkdir -p {output} && cat {input.chosen_paths} |parallel ln -nsf {{}} {output.cluster_dir}/'

checkpoint create_chunks:
    input:
        cluster_dir = f'{output_directory}/5_chosen_shared_genes'
    output:
        chunks = directory(f'{output_directory}/5.5_chosen_shared_genes_chunks')
    conda:
        "envs/subset_clusters.yml"
    shell:
        "python {create_chunks} --input {input.cluster_dir} --output {output.chunks} --chunk-size 400"

#########################################
##### CHECKPOINT: COUNT CLUSTERS MADE #####
#########################################

def detect_groups(wildcards):
    checkpoint_output = checkpoints.create_chunks.get(**wildcards).output[0]
    chunks = expand(f"{output_directory}/done/8_gene_trees_done/" + "{chunk}.done", chunk = glob_wildcards(os.path.join(checkpoint_output, "{chunk}")).chunk)
    return [chunk for chunk in chunks]

##########################
##### PROCESS CLUSTERS #####
##########################

rule align_clusters:
    input:
        unaligned_files = f"{output_directory}/5.5_chosen_shared_genes_chunks/" + "{chunk}"
    output:
        done = touch(f'{output_directory}/done/6_alignments_done/'+'{chunk}.done'),
    conda:
        "envs/famsa.yml" 
    threads: 2
    resources:
        mem_mb = 6000, # Very overkill... maybe ?
        runtime = "2d",
    log:
        f'{output_directory}/'+'logs/6_alignments/{chunk}.log'
    benchmark:
        f'{output_directory}/'+'benchmarks/6_alignments/{chunk}.txt'
    params:
        output_directory = output_directory,
    shell:
        """
        mkdir -p {params.output_directory}/6_alignments
        cat {params.output_directory}/5.5_chosen_shared_genes_chunks/{wildcards.chunk} | parallel -j1 famsa -t {threads} {params.output_directory}/5_chosen_shared_genes/{{}} {params.output_directory}/6_alignments/{{}}.aln &> {log}
        """ 

rule bmge:
    input:
        f'{output_directory}/done/6_alignments_done/'+'{chunk}.done',
    output:
        touch(f'{output_directory}/done/7_alignment_trimming_done/'+'{chunk}.done'),
    conda:
        "envs/bmge-v1.12.yml"
    log:
        f"{output_directory}/logs/7_alignment_trimming/"+"{chunk}.log"
    benchmark:
        f'{output_directory}/'+'benchmarks/7_alignment_trimming/{chunk}.txt'
    resources:
        mem_mb = 8000,
        runtime = "2d"
    params:
        output_directory = output_directory,
    shell:
        """
        mkdir -p {params.output_directory}/7_alignment_trimming
        cat {params.output_directory}/5.5_chosen_shared_genes_chunks/{wildcards.chunk} | parallel -j1 '
            if [[ '{{}}' =~ \.faa$ ]]; then 
                bmge -i {params.output_directory}/6_alignments/{{}}.aln -of {params.output_directory}/7_alignment_trimming/{{}}.bmge -t AA -m BLOSUM30 &> {log}
            else 
                bmge -i {params.output_directory}/6_alignments/{{}}.aln -of {params.output_directory}/7_alignment_trimming/{{}}.bmge -t DNA &> {log}
            fi
        '
        """
        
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
        f'{output_directory}/done/7_alignment_trimming_done/'+'{chunk}.done',
    output:
        touch(f'{output_directory}/done/8_gene_trees_done/'+'{chunk}.done'),
    conda:
        "envs/iqtree-v2.2.2.9.yml"
    threads: 20
    resources:
        mem_mb = 80000,
    log:
        f'{output_directory}/'+'logs/8_gene_trees/{chunk}'
    benchmark:
        f'{output_directory}/'+'benchmarks/8_gene_trees/{chunk}.txt'
    params:
        output_directory = output_directory,
    shell:
        """
        mkdir -p {params.output_directory}/8_gene_trees
        
        cat {params.output_directory}/5.5_chosen_shared_genes_chunks/{wildcards.chunk} | parallel -j1 '
            if [[ '{{}}' =~ \.faa$ ]]; then
                iqtree -st AA -s {params.output_directory}/7_alignment_trimming/{{}}.bmge --redo -keep-ident -nt {threads} -m LG+G -bb 1000 -nm 500 -alrt 1000 -pre {params.output_directory}/8_gene_trees/{{}} &> {log}
            else
                iqtree -st DNA -s {params.output_directory}/7_alignment_trimming/{{}}.bmge --redo -keep-ident -nt {threads} -m HKY+G -bb 1000 -nm 500 -alrt 1000 -pre {params.output_directory}/8_gene_trees/{{}} &> {log}
            fi
        '
        """

rule gene_trees_done:
    input:
        detect_groups
    output:
        touch(f'{output_directory}/done/8_all_gene_trees_done.done')

rule validate_gene_trees:
    input:
        f'{output_directory}/done/8_all_gene_trees_done.done',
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
        'mpiexec -np {threads} generax --families {input.families} --strategy SKIP --si-strategy HYBRID --species-tree MiniNJ --rec-model UndatedDTL --per-family-rates --prefix {params.prefix} &> {log}'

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