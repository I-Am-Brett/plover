import math
from snakemake.workflow import workflow
import os
import glob

# Assign config variables
# proteomes = config['proteomes']
nucleotides = config['nucleotides']
output_directory = os.path.join(config['output_directory'])
os.makedirs(output_directory, exist_ok=True)
with open(os.path.join(output_directory, 'nucleotide_list.txt'), 'w') as f:
    for item in nucleotides:
        f.write("%s\n" % item)
min_genes = config['min_genes']
gene_tree_type = config['gene_tree_type']
if gene_tree_type == 'fasttree' or gene_tree_type == 'iqtree':
    pass
else:
    raise ValueError("gene_tree_type must be 'fasttree' or 'iqtree'")
    exit()
organism_group = config['organism_group']
if organism_group == 'bacteria' or organism_group == 'virus':
    pass
else:
    raise ValueError("organism_group must be 'bacteria' or 'virus'")
    exit()
# Get relative script directories from workflow location
snakemake_dir = f'{workflow.basedir}/bin'
snakemake_envs = f'{workflow.basedir}/envs'
create_orf_chunks = f'{snakemake_dir}/create_orf_chunks.py'
orfFinder = f'{snakemake_dir}/ORFfinder'
rename_proteomes = f'{snakemake_dir}/rename_proteomes.py'
explode_clusters = f'{snakemake_dir}/explode_clusters.py'
subset_clusters = f'{snakemake_dir}/Matrix_Subset_Clusters.py'
generate_speciesrax_families = f'{snakemake_dir}/generate_speciesrax_families.py'
validate_gene_trees = f'{snakemake_dir}/validate_trees.r'
prep_for_tax2tree = f'{snakemake_dir}/prep_for_tax2tree.py'
taxonomies = f'{workflow.basedir}/taxonomies'
create_chunks = f'{snakemake_dir}/create_chunks.py'
monophyletic_tester = f'{snakemake_dir}/monophyletic_tester.py'

print("Found {} nucleotides to process, writing to {}".format(len(nucleotides), output_directory))
        
rule all:
    input:
        f'{output_directory}/done/8_all_gene_trees_done.done'

###########################
##### GENERATE CLUSTERS #####
###########################

checkpoint make_orf_chunks:
    input:
        nucleotides
    output:
        orf_chunks_folder = directory(f'{output_directory}/0_orfs/chunks'),
    conda:
        f"{snakemake_envs}/general.yml"
    threads: 1
    resources:
        mem_mb = 10000
    params:
        orfs_folder = f'{output_directory}/0_orfs',
        nucleotides_list = f'{output_directory}/nucleotide_list.txt'
    log:
        f'{output_directory}/'+'logs/0_orfs/make_chunks.log'
    benchmark:
        f'{output_directory}/'+'benchmarks/0_orfs/make_chunks.txt'
    shell:
        "python {create_orf_chunks} --input {params.nucleotides_list} --output {params.orfs_folder} --chunk-num 100 &> {log}"

def detect_orf_chunks(wildcards):
    checkpoint_output = checkpoints.make_orf_chunks.get(**wildcards).output[0]
    orf_chunks = expand(f"{output_directory}/done/0_orfs/" + "{orf_chunk}.done", orf_chunk = glob_wildcards(os.path.join(checkpoint_output, "{orf_chunk}")).orf_chunk)
    return [orf_chunk for orf_chunk in orf_chunks if orf_chunk != '.snakemake_timestamp']

rule make_orfs:
    input:
        orf_chunks_files = f"{output_directory}/0_orfs/chunks/" + "{orf_chunk}"
    output:
        done=touch(f'{output_directory}/done/0_orfs/'+'{orf_chunk}.done'),
    conda:
        "prokka"
    threads: 1
    resources:
        mem_mb = 8000
    params:
        orfs_folder = directory(f'{output_directory}/0_orfs'),
    benchmark:
        f'{output_directory}/'+'benchmarks/0_orfs/{orf_chunk}.txt'
    shell:
        """
        if [[ '{organism_group}' == 'virus' ]]; then
            export LD_LIBRARY_PATH=$HOME/local/lib:$LD_LIBRARY_PATH 
            export PATH=$HOME/local/bin:$PATH

            cat {input.orf_chunks_files} | parallel -j1 '
            input_file={{}}
            basename_file_without_extension=$(basename "{{}}" .fna)  # Or change extension based on your file format
            output_file_n="{params.orfs_folder}/nucleotides/${{basename_file_without_extension}}.ffn"
            output_file_p="{params.orfs_folder}/proteins/${{basename_file_without_extension}}.faa"
            
            {orfFinder} -in "$input_file" -out "$output_file_n" -outfmt 1
            {orfFinder} -in "$input_file" -out "$output_file_p" -outfmt 0
            '
        else
            mkdir -p {params.orfs_folder}/nucleotides
            mkdir -p {params.orfs_folder}/proteins
            mkdir -p {params.orfs_folder}/prokka
            cat {input.orf_chunks_files} | parallel -j1 '
            input_file={{}}
            basename_file_without_extension=$(basename "{{}}" .fna)  # Or change extension based on your file format
            cp_output_file_n="{params.orfs_folder}/nucleotides/${{basename_file_without_extension}}.ffn"
            cp_output_file_p="{params.orfs_folder}/proteins/${{basename_file_without_extension}}.faa"

            prokka "$input_file" --outdir {params.orfs_folder}/prokka/${{basename_file_without_extension}} --force --prefix ${{basename_file_without_extension}}
            cp {params.orfs_folder}/prokka/${{basename_file_without_extension}}/${{basename_file_without_extension}}.ffn $cp_output_file_n
            cp {params.orfs_folder}/prokka/${{basename_file_without_extension}}/${{basename_file_without_extension}}.faa $cp_output_file_p
            '
        fi
        
        """

rule orfs_done:
    input:
        detect_orf_chunks
    output:
        touch(f'{output_directory}/done/0_orfs.done')

rule rename_and_concatenate_proteomes:
    input:
        f'{output_directory}/done/0_orfs.done'
    output:
        fasta=f'{output_directory}/1_proteomes.fasta',
        nuc_fasta=f'{output_directory}/1_nucleomes.fasta',
        done=touch(f'{output_directory}/done/1_proteomes.fasta.done'),
    params:
        proteome_path = f'{output_directory}/0_orfs/proteins',
        nucleome_path = f'{output_directory}/0_orfs/nucleotides'
    resources:
        mem_mb = 12000, #Bacilli used ~4GB so this is overkill but at least it won't crash
    log:
        f'{output_directory}/'+'logs/1_rename_and_concatenate_proteomes.log'
    conda:
        f"{snakemake_envs}/general.yml" 
    benchmark:
        f'{output_directory}/'+'benchmarks/1_rename_and_concatenate_proteomes.txt'
    shell:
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
        mem_mb = 256000, #Bacilli used ~4GB so this is overkill but at least it won't crash
        runtime = "5d",
    conda:
        f"{snakemake_envs}/mmseqs2-v14.7e284.yml"
    log:
        f'{output_directory}/'+'logs/2_shared_genes_detection.log'
    benchmark:
        f'{output_directory}/'+'benchmarks/2_shared_genes_detection.txt'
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
        mem_mb = 50000, 
    conda:
        f"{snakemake_envs}/general.yml" 
    benchmark:
        f'{output_directory}/'+'benchmarks/3_all_shared_genes_seqs.txt'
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
        f"{snakemake_envs}/subset_clusters.yml"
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
    benchmark:
        f'{output_directory}/'+'benchmarks/4_reduce_count_of_genes_for_analysis.txt'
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
        f"{snakemake_envs}/general.yml" 
    benchmark:
        f'{output_directory}/'+'benchmarks/5_chosen_shared_genes.txt'
    shell:
        'mkdir -p {output} && cat {input.chosen_paths} |parallel ln -nsf {{}} {output.cluster_dir}/'

checkpoint create_chunks:
    input:
        cluster_dir = f'{output_directory}/5_chosen_shared_genes'
    output:
        chunks = directory(f'{output_directory}/5.5_chosen_shared_genes_chunks')
    benchmark:
        f'{output_directory}/'+'benchmarks/5.5_chosen_shared_genes_chunks.txt'
    conda:
        f"{snakemake_envs}/subset_clusters.yml"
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
        f"{snakemake_envs}/famsa.yml" 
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
        f"{snakemake_envs}/bmge-v1.12.yml"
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
                bmge -i {params.output_directory}/6_alignments/{{}}.aln -of {params.output_directory}/7_alignment_trimming/{{}}.bmge -t AA -m BLOSUM30 -h 0.75 &> {log}
            else 
                bmge -i {params.output_directory}/6_alignments/{{}}.aln -of {params.output_directory}/7_alignment_trimming/{{}}.bmge -t DNA -h 0.95 &> {log}
            fi
        '
        """

rule gene_trees:
    input:
        f'{output_directory}/done/7_alignment_trimming_done/'+'{chunk}.done',
    output:
        touch(f'{output_directory}/done/8_gene_trees_done/'+'{chunk}.done'),
    conda:
        f"{snakemake_envs}/gene_trees.yml"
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
            if [[ '{gene_tree_type}' == 'iqtree' ]]; then
                if [[ '{{}}' =~ \.faa$ ]]; then
                    iqtree -st AA -s {params.output_directory}/7_alignment_trimming/{{}}.bmge --redo -keep-ident -nt {threads} -m LG+G -bb 1000 -nm 500 -alrt 1000 -pre {params.output_directory}/8_gene_trees/{{}} &> {log}
                else
                    iqtree -st DNA -s {params.output_directory}/7_alignment_trimming/{{}}.bmge --redo -keep-ident -nt {threads} -m HKY+G -bb 1000 -nm 500 -alrt 1000 -pre {params.output_directory}/8_gene_trees/{{}} &> {log}
                fi
            fi
        '
        """

rule gene_trees_done:
    input:
        detect_groups
    output:
        touch(f'{output_directory}/done/8_all_gene_trees_done.done')

