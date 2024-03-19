import glob

output_directory = config['output_directory']

# Get relative script directories from workflow location
snakemake_dir = f'{workflow.basedir}/bin'
generate_speciesrax_families = f'{snakemake_dir}/generate_speciesrax_families.py'
prep_for_tax2tree = f'{snakemake_dir}/prep_for_tax2tree.py'
taxonomies = f'{workflow.basedir}/taxonomies'

#Clustering
cluster_dir = f'{output_directory}/orthology_clusters'
cluster_files = glob.glob(f'{cluster_dir}/*.faa')
# cluster_files = cluster_files[:3] #debug
cluster_names = [os.path.basename(f) for f in cluster_files]

clusters_by_size = {}
# Small size clusters are so quick to calculate, that they should be chunked together
# to avoid the overhead of running a bunch of small jobs.
# This is a bit of a hack.
print("Gathering cluster sizes...")
small_cluster_sizes = {}
current_small_cluster = 0
for cluster in cluster_files:
    size = os.path.getsize(cluster)
    # print(cluster, size)
    if size < 10*300: # roughly 10 seqs by 300 amino acids
        # Do not put more than 100 clusters in any small cluster group
        if current_small_cluster not in small_cluster_sizes:
            small_cluster_sizes[current_small_cluster] = 0
        if small_cluster_sizes[current_small_cluster] > 100:
            current_small_cluster += 1
            small_cluster_sizes[current_small_cluster] = 0
        small_cluster_sizes[current_small_cluster] += 1
        cluster_group = f'small{current_small_cluster}'
    else:
        cluster_group = os.path.basename(cluster)
    clusters_by_size[cluster] = cluster_group
    clusters_by_size[os.path.basename(cluster)] = cluster_group

# print('\n'.join([c for c, g in clusters_by_size.items() if clusters_by_size[c] == 'small0']))
# sys.exit(1)

# print(clusters_by_size)
print("Found {} clusters and {} groupings".format(len(cluster_files), len(set(clusters_by_size.values()))))

# input function for align_clusters
def get_unaligned_fasta_files_for_group(wildcards):
    return [f'{output_directory}/orthology_clusters/{cluster}' for cluster in cluster_names if clusters_by_size[cluster] == wildcards.group]

rule all:
    input:
        # f'{output_directory}/speciesrax.done',
        f'{output_directory}/tax2tree.tree'

rule align_clusters:
    input:
        get_unaligned_fasta_files_for_group
    output:
        done = touch(f'{output_directory}/alignments_done/'+'{group}.done'),
    conda:
        "mafft-v7.520"
    threads: 4
    resources:
        mem_mb = 10000, # NC002667_55.faa which is 1200*500 seqs or so, takes >4GB, though most take <1GB
        runtime = "1d",
    log:
        f'{output_directory}/'+'logs/alignments/{group}.log'
    benchmark:
        f'{output_directory}/'+'benchmarks/alignments/{group}.txt'
    params:
        output_directory = output_directory,
        stubs = lambda wildcards: '\n'.join([cluster for cluster in cluster_names if clusters_by_size[cluster] == wildcards.group]),
    shell:
        'mkdir -p {params.output_directory}/alignments && echo "{params.stubs}" |parallel -j1 mafft-linsi --thread {threads} {params.output_directory}/orthology_clusters/{{}} ">" {params.output_directory}/alignments/{{}}.aln 2> {log}'
        
#     shell:
#         'iqtree -st AA -s {input.aln} -nt {threads} -m MFP -bb 1000 -alrt 1000 -pre {params.output_prefix} > {log} && touch {output.done}'

rule bmge:
    input:
        f'{output_directory}/alignments_done/'+'{group}.done',
    output:
        touch(f'{output_directory}/bmge_done/'+'{group}.done'),
    conda:
        "bmge-v1.12"
    resources:
        runtime = "1d",
    log:
        f'{output_directory}/'+'logs/bmge/{group}.log'
    benchmark:
        f'{output_directory}/'+'benchmarks/bmge/{group}.txt'
    params:
        output_directory = output_directory,
        stubs = lambda wildcards: '\n'.join([cluster for cluster in cluster_names if clusters_by_size[cluster] == wildcards.group]),
    shell:
        'mkdir -p {params.output_directory}/bmge/ && echo "{params.stubs}" |parallel -j1 bmge -i {params.output_directory}/alignments/{{}}.aln -of {params.output_directory}/bmge/{{}}.bmge.faa -t AA -m BLOSUM30 &> {log}'
        
rule gene_trees_lg_g:
    input:
        f'{output_directory}/bmge_done/'+'{group}.done',
    output:
        touch(f'{output_directory}/gene_trees_lg_g_done/'+'{group}.done'),
    conda:
        "iqtree-v2.2.2.9"
    threads: 4
    resources:
        mem_mb = 8000,
        runtime = "1d",
    retries: 3 # intended for checkpoint/resume, not actual fail. Not sure how to tell the difference. Won't work for the ultra-small group.
    log:
        f'{output_directory}/'+'logs/gene_trees_lg_g/{group}.log'
    benchmark:
        f'{output_directory}/'+'benchmarks/gene_trees_lg_g/{group}.txt'
    params:
        output_directory = output_directory,
        stubs = lambda wildcards: '\n'.join([cluster for cluster in cluster_names if clusters_by_size[cluster] == wildcards.group]),
    shell: # This can be a bit annoying. IQTREE fails with non-zero exitstatus when there's a finished tree file, but it's not actually an error.
        'mkdir -p {params.output_directory}/gene_trees_lg_g/ && echo "{params.stubs}" |parallel -j1 iqtree -st AA -s {params.output_directory}/bmge/{{}}.bmge.faa -nt {threads} -m LG+G -bb 1000 -alrt 1000 -pre {params.output_directory}/gene_trees_lg_g/{{}}.aln &> {log}'

rule gene_trees_done:
    input:
        expand(f'{output_directory}/gene_trees_lg_g_done/'+'{group}.done', group=set(clusters_by_size.values())),
    output:
        done = touch(f'{output_directory}/gene_trees_done.done'),

rule generate_speciesrax_families:
    output:
        families = f'{output_directory}/families_speciesrax.txt',
        done = touch(f'{output_directory}/families_speciesrax.done'),
    params:
        gene_trees_directory = f'{output_directory}/gene_trees_lg_g',
        clusters_exploded_directory = f'{output_directory}/orthology_clusters',
        mapping_files_directory = f'{output_directory}/mapping_files'
    log:
        f'{output_directory}/'+'logs/families_speciesrax.log'
    resources:
        mem_mb = 1000,
        runtime = "1h",
    shell:
        'mkdir -p {params.mapping_files_directory} && {generate_speciesrax_families} --gene-trees-directory {params.gene_trees_directory} --clusters-exploded-directory {params.clusters_exploded_directory} --mapping-files-directory {params.mapping_files_directory} > {output.families}'

rule species_rax:
    input:
        families = f'{output_directory}/families_speciesrax.txt',
        gene_trees_done = f'{output_directory}/gene_trees_done.done'
    output:
        done = touch(f'{output_directory}/speciesrax.done'),
        species_tree = f'{output_directory}/speciesrax/species_trees/inferred_species_tree.newick',
    threads: 8
    resources:
        queue = 'microbiome',
        mem_mb = 500_000, #256_000, # family derep (~1100 species) used 153GB max_vms, but only max_rss 24GB.
        runtime = "2w", # Still getting a feel for this.
    params:
        prefix = lambda wildcards, input, output: output.species_tree.replace('/species_trees/inferred_species_tree.newick', '')
    benchmark:
        f'{output_directory}/'+'benchmarks/speciesrax.txt'
    conda:
        "generax-v2.0.4"
    log:
        f'{output_directory}/'+'logs/speciesrax.log'
    shell:
        'mpiexec -np {threads} generax --families {input.families} --strategy SKIP --si-strategy HYBRID --species-tree MiniNJ --rec-model UndatedDTL --per-family-rates --prune-species-tree --si-estimate-bl --si-quartet-support --prefix {params.prefix} &> {log}'

rule prep_for_tax2tree:
    input:
        {taxonomies}
    output:
        tsv=f'{output_directory}/taxonomy_for_tax2tree.tsv'
    conda:
        "mybase"
    resources:
        mem_mb = 1000,
        runtime = "1h",
    params:
        middle = f'{output_directory}/for_prep_for_tax2tree'
    shell:
        "cut -f1,3 {input} > {params.middle} && {prep_for_tax2tree} --input {params.middle} > {output.tsv}"

rule tax2tree:
    input:
        map=f'{output_directory}/taxonomy_for_tax2tree.tsv',
        species_tree=f'{output_directory}/speciesrax/species_trees/inferred_species_tree.newick',
    output:
        tree=f'{output_directory}/tax2tree.tree',
    conda:
        "envs/tax2tree.yml"
    resources:
        mem_mb = 1000,
        runtime = "1h",
    shell:
        "t2t decorate --consensus-map {input.map} -o {output.tree} -t {input.species_tree}"
        