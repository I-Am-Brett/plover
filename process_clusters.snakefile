import glob

cluster_dir = 'data/orthology_clusters'
cluster_files = glob.glob(f'{cluster_dir}/*.faa')
cluster_names = [os.path.basename(f) for f in cluster_files]

rule all:
    input:
        # expand('data/alignments/{cluster}.aln.done', cluster = cluster_names),
        # expand('data/gene_trees/{cluster}.aln.contree.done', cluster = cluster_names),
        'data/speciesrax.done',

rule align_clusters:
    input:
        cluster_fasta = 'data/orthology_clusters/{cluster}',
    output:
        aln = 'data/alignments/{cluster}.aln',
        done = 'data/alignments/{cluster}.aln.done',
    # conda:
    #     "mafft-v7.520"
    threads: 4
    log:
        'logs/alignments/{cluster}.log'
    benchmark:
        'benchmarks/alignments/{cluster}.txt'
    shell:
        'mafft-linsi --thread {threads} {input.cluster_fasta} > {output.aln} 2> {log} && touch {output.done}'
        
# rule gene_trees_mfp:
#     input:
#         aln = 'data/alignments/{cluster}.aln',
#     output:
#         tree = 'data/gene_trees/{cluster}.aln.contree',
#         done = 'data/gene_trees/{cluster}.aln.contree.done',
#     conda:
#         "iqtree-v2.2.2.9"
#     threads: 4
#     log:
#         'logs/gene_trees/{cluster}.log'
#     benchmark:
#         'benchmarks/gene_trees/{cluster}.txt'
#     params:
#         output_prefix = lambda wildcards, input, output: output.tree.replace('.treefile', '')
#     shell:
#         'iqtree -st AA -s {input.aln} -nt {threads} -m MFP -bb 1000 -alrt 1000 -pre {params.output_prefix} > {log} && touch {output.done}'
        
rule gene_trees_lg_g:
    input:
        aln = 'data/alignments/{cluster}.aln',
    output:
        tree = 'data/gene_trees_lg_g/{cluster}.aln.contree',
        done = 'data/gene_trees_lg_g/{cluster}.aln.contree.done',
    conda:
        "iqtree-v2.2.2.9"
    threads: 4
    resources:
        mem_mb = 8000,
        runtime = "1d",
    retries: 3 # intended for checkpoint/resume, not actual fail. Not sure how to tell the difference.
    log:
        'logs/gene_trees/{cluster}.log'
    benchmark:
        'benchmarks/gene_trees_lg_g/{cluster}.txt'
    params:
        output_prefix = lambda wildcards, input, output: output.tree.replace('.contree', '')
    shell:
        'iqtree -st AA -s {input.aln} -nt {threads} -m LG+G -bb 1000 -alrt 1000 -pre {params.output_prefix} > {log} && touch {output.done}'

rule generate_speciesrax_families:
    output:
        families = 'data/families_speciesrax.txt',
        done = 'data/families_speciesrax.done',
    params:
        gene_trees_directory = 'data/gene_trees',
        clusters_exploded_directory = 'data/orthology_clusters',
        mapping_files_directory = 'data/mapping_files'
    shell:
        'mkdir -p {params.mapping_files_directory} && bin/generate_speciesrax_families.py --gene-trees-directory {params.gene_trees_directory} --clusters-exploded-directory {params.clusters_exploded_directory} --mapping-files-directory {params.mapping_files_directory} > {output.families} && touch {output.done}'

rule species_rax:
    input:
        families = 'data/families_speciesrax.txt',
        gene_trees = expand('data/gene_trees_lg_g/{cluster}.aln.contree', cluster = cluster_names)
    output:
        done = 'data/speciesrax.done',
    threads: 64 # no idea how long it takes
    conda:
        "generax-v2.0.4"
    log:
        'logs/speciesrax.log'
    shell:
        'mpiexec -np {threads} generax --families {input.families} --strategy SKIP --si-strategy HYBRID --species-tree MiniNJ --rec-model UndatedDTL --per-family-rates --prune-species-tree --si-estimate-bl --si-quartet-support --prefix data/speciesrax 2> {log} && touch {output.done}'
