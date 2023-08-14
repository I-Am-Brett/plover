import glob

output_directory = config['output_directory']

cluster_dir = f'{output_directory}/orthology_clusters'
cluster_files = glob.glob(f'{cluster_dir}/*.faa')
cluster_names = [os.path.basename(f) for f in cluster_files]

rule all:
    input:
        # expand(f'{output_directory}/alignments/{cluster}.aln.done', cluster = cluster_names),
        # expand(f'{output_directory}/gene_trees/{cluster}.aln.contree.done', cluster = cluster_names),
        f'{output_directory}/speciesrax.done',

rule align_clusters:
    input:
        cluster_fasta = f'{output_directory}/orthology_clusters/'+'{cluster}',
    output:
        aln = f'{output_directory}/alignments/'+'{cluster}.aln',
        done = touch(f'{output_directory}/alignments/'+'{cluster}.aln.done'),
    conda:
        "mafft-v7.520"
    threads: 4
    log:
        'logs/alignments/{cluster}.log'
    benchmark:
        'benchmarks/alignments/{cluster}.txt'
    shell:
        'mafft-linsi --thread {threads} {input.cluster_fasta} > {output.aln} 2> {log}'
        
# rule gene_trees_mfp:
#     input:
#         aln = f'{output_directory}/alignments/{cluster}.aln',
#     output:
#         tree = f'{output_directory}/gene_trees/{cluster}.aln.contree',
#         done = f'{output_directory}/gene_trees/{cluster}.aln.contree.done',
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
        aln = f'{output_directory}/alignments/'+'{cluster}.aln',
    output:
        tree = f'{output_directory}/gene_trees_lg_g/'+'{cluster}.aln.contree',
        done = touch(f'{output_directory}/gene_trees_lg_g/'+'{cluster}.aln.contree.done'),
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
        'iqtree -st AA -s {input.aln} -nt {threads} -m LG+G -bb 1000 -alrt 1000 -pre {params.output_prefix} > {log}'

rule generate_speciesrax_families:
    output:
        families = f'{output_directory}/families_speciesrax.txt',
        done = touch(f'{output_directory}/families_speciesrax.done'),
    params:
        gene_trees_directory = f'{output_directory}/gene_trees_lg_g',
        clusters_exploded_directory = f'{output_directory}/orthology_clusters',
        mapping_files_directory = f'{output_directory}/mapping_files'
    shell:
        'mkdir -p {params.mapping_files_directory} && bin/generate_speciesrax_families.py --gene-trees-directory {params.gene_trees_directory} --clusters-exploded-directory {params.clusters_exploded_directory} --mapping-files-directory {params.mapping_files_directory} > {output.families}'

rule species_rax:
    input:
        families = f'{output_directory}/families_speciesrax.txt',
        gene_trees = expand(f'{output_directory}/gene_trees_lg_g/'+'{cluster}.aln.contree', cluster = cluster_names)
    output:
        done = touch(f'{output_directory}/speciesrax.done'),
        species_tree = f'{output_directory}/speciesrax/species_trees/inferred_species_tree.newick',
    threads: 64 # no idea how long it takes
    params:
        prefix = lambda wildcards, input, output: output.species_tree.replace('/species_trees/inferred_species_tree.newick', '')
    conda:
        "generax-v2.0.4"
    log:
        'logs/speciesrax.log'
    shell:
        'mpiexec -np {threads} generax --families {input.families} --strategy SKIP --si-strategy HYBRID --species-tree MiniNJ --rec-model UndatedDTL --per-family-rates --prune-species-tree --si-estimate-bl --si-quartet-support --prefix {params.prefix} &> {log}'
