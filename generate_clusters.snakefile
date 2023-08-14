
proteomes = config['proteomes']
output_directory = config['output_directory']

print("Found {} proteomes to process, writing to {}".format(len(proteomes), output_directory))

total_threads = 64

rule all:
    input:
        f'{output_directory}/orthology_cluster_seqs.done'

rule rename_and_concatenate_proteomes:
    input:
        proteomes
    output:
        fasta=f'{output_directory}/proteomes.fasta',
        done=touch(f'{output_directory}/proteomes.fasta.done'),
    params:
        space_sep = lambda wildcards, input, output, threads: ' '.join(input)
    log:
        'logs/rename_and_concatenate_proteomes.log'
    conda:
        "mybase" # probably not necessary any more
    shell:
        # Necessary at least because phanotate makes some duplicate names?
        'bin/rename_proteomes.py --proteome-files {params.space_sep} > {output.fasta} 2> {log}'

rule orthology_cluster:
    input:
        f'{output_directory}/proteomes.fasta'
    output:
        clusters=f'{output_directory}/orthology_cluster.tsv',
        done=touch(f'{output_directory}/orthology_clusters.tsv.done'),
    threads:
        total_threads
    params:
        output_prefix = lambda wildcards, input, output, threads: output.clusters.replace('_cluster.tsv','')
    conda:
        "mmseqs2-v14.7e284"
    log:
        'logs/orthology_cluster.log'
    shell:
        'mmseqs easy-cluster --cluster-mode 1 {input} {params.output_prefix} tmp --threads {threads} &> {log}'

rule explode_cluster_seqs:
    input:
        proteomes=f'{output_directory}/proteomes.fasta',
        clusters=f'{output_directory}/orthology_cluster.tsv'
    output:
        cluster_dir=directory(f'{output_directory}/orthology_clusters'),
        done=touch(f'{output_directory}/orthology_cluster_seqs.done'),
    conda:
        "mybase"
    shell:
        'mkdir -p {output.cluster_dir} && bin/explode_clusters.py --mmseqs-clusters {input.clusters} --proteome {input.proteomes} --output-directory {output.cluster_dir}'



