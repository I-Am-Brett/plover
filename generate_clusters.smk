import math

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

print("Found {} proteomes to process, writing to {}".format(len(proteomes), output_directory))

rule all:
    input:
        f'{output_directory}/done/5_reduce_cluster_count_softlink.done'
        # f'{output_directory}/orthology_cluster_seqs.done'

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
        clusters=f'{output_directory}/2_orthology/orthology_cluster.tsv',
        done=touch(f'{output_directory}/done/2_orthology_clusters.tsv.done'),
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
        f'{output_directory}/'+'logs/2_orthology_cluster.log'
    shell:
        'mmseqs easy-cluster --cluster-mode 1 {input} {params.output_prefix} tmp --threads {threads} &> {log}'

rule explode_cluster_seqs:
    input:
        proteomes=f'{output_directory}/1_proteomes.fasta',
        clusters=f'{output_directory}/2_orthology/orthology_cluster.tsv'
    output:
        cluster_dir=directory(f'{output_directory}/3_orthology_clusters_before_reduction'),
        done=touch(f'{output_directory}/done/3_orthology_cluster_seqs.done'),
    log:
        f'{output_directory}/'+'logs/3_explode_cluster_seqs.log'
    resources:
        mem_mb = 10000, 
    conda:
        "envs/General.yml" 
    shell:
        'mkdir -p {output.cluster_dir} && {explode_clusters} --mmseqs-clusters {input.clusters} --proteome {input.proteomes} --output-directory {output.cluster_dir} &> {log}'

rule reduce_cluster_count_choosing:
    input:
        done=f'{output_directory}/done/3_orthology_cluster_seqs.done',
    output:
        chosen_paths=f'{output_directory}/4_subsetted_clusters/orthology_clusters_subset',
        done=touch(f'{output_directory}/done/4_reduce_cluster_count_choice.done'),
    conda:
        "pandas"
    log:
        f'{output_directory}/'+'logs/4_reduce_cluster_count_choice.log'
    resources:
        runtime = "2d",
        mem_mb = 80000, #Bacilli used ~30GB so this is overkill but at least it won't crash
    threads:
        16
    params:
        cluster_dir = f'{output_directory}/3_orthology_clusters_before_reduction',
        min_genes = min_genes,
    shell:
        """
        {subset_clusters} --cluster-fasta-files {params.cluster_dir} --min-covers {params.min_genes} --exclude-multiple-copy-genes True --output-directory {output_directory} --threads {threads} 2> {log}
        sed -i -e "s/\x1B[^m]*m//g" {log}
        """

rule reduce_cluster_count_softlink:
    input:
        chosen_paths=f'{output_directory}/4_subsetted_clusters/orthology_clusters_subset',
        done=f'{output_directory}/done/3_orthology_cluster_seqs.done',
    output:
        cluster_dir=directory(f'{output_directory}/5_orthology_clusters'),
        done=touch(f'{output_directory}/done/5_reduce_cluster_count_softlink.done'),
    conda:
        "envs/General.yml" 
    shell:
        'mkdir -p {output.cluster_dir} && cat {input.chosen_paths} |parallel ln -nsf {{}} {output.cluster_dir}/'