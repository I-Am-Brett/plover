import glob

proteome_folder = '/work/microbiome/msingle/rossenzhao/vogdb211/esearch-21042023/proteins/'
# proteomes = [os.path.join(proteome_folder, p) for p in [
#     'NC_000867.1.faa',
#     'NC_000871.1.faa',
#     'NC_000872.1.faa',
#     'NC_000896.1.faa',
#     'NC_001317.1.faa',
#     'NC_001423.1.faa',
#     'NC_001604.1.faa',
#     'NC_001609.1.faa',
#     'NC_001629.1.faa',
#     'NC_001697.1.faa',
# ]]
proteomes = glob.glob(os.path.join(proteome_folder, '*.faa'))
print("Found {} proteomes to process".format(len(proteomes)))

total_threads = 64

rule all:
    input:
        'data/orthology_cluster_seqs.done'

rule rename_and_concatenate_proteomes:
    input:
        proteomes
    output:
        fasta='data/proteomes.fasta',
        done='data/proteomes.fasta.done',
    params:
        space_sep = lambda wildcards, input, output, threads: ' '.join(input)
    log:
        'logs/rename_and_concatenate_proteomes.log'
    conda:
        "mybase" # probably not necessary any more
    shell:
        # Necessary at least because phanotate makes some duplicate names?
        'bin/rename_proteomes.py --proteome-files {params.space_sep} > {output.fasta} 2> {log} && touch {output.done}'

rule orthology_cluster:
    input:
        'data/proteomes.fasta'
    output:
        clusters='data/orthology_cluster.tsv',
        done='data/orthology_clusters.tsv.done',
    threads:
        total_threads
    params:
        output_prefix = lambda wildcards, input, output, threads: output.clusters.replace('_cluster.tsv','')
    conda:
        "mmseqs2-v14.7e284"
    log:
        'logs/orthology_cluster.log'
    shell:
        'mmseqs easy-cluster --cluster-mode 1 {input} {params.output_prefix} tmp --threads {threads} &> {log} && touch {output.done}'

rule explode_cluster_seqs:
    input:
        proteomes='data/proteomes.fasta',
        clusters='data/orthology_cluster.tsv'
    output:
        cluster_dir=directory('data/orthology_clusters'),
        done='data/orthology_cluster_seqs.done',
    conda:
        "mybase"
    shell:
        'mkdir -p {output.cluster_dir} && bin/explode_clusters.py --mmseqs-clusters {input.clusters} --proteome {input.proteomes} --output-directory {output.cluster_dir} && touch {output.done}'



