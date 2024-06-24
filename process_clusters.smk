import glob

output_directory = config['output_directory']

# Get relative script directories from workflow location
snakemake_dir = f'{workflow.basedir}/bin'
snakemake_envs = f'{workflow.basedir}/envs'
generate_speciesrax_families = f'{snakemake_dir}/generate_speciesrax_families.py'
validate_gene_trees = f'{snakemake_dir}/validate_trees.r'
prep_for_tax2tree = f'{snakemake_dir}/prep_for_tax2tree.py'
taxonomies = f'{workflow.basedir}/taxonomies'

#Clustering
cluster_dir = f'{output_directory}/5_orthology_clusters'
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
    return [f'{output_directory}/5_orthology_clusters/{cluster}' for cluster in cluster_names if clusters_by_size[cluster] == wildcards.group]

rule all:
    input:
        # f'{output_directory}/speciesrax.done',
        f'{output_directory}/12_tax2tree.tree'

rule align_clusters:
    input:
        get_unaligned_fasta_files_for_group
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
        stubs = lambda wildcards: '\n'.join([cluster for cluster in cluster_names if clusters_by_size[cluster] == wildcards.group]),
    shell:
        'mkdir -p {params.output_directory}/6_alignments && echo "{params.stubs}" | parallel -j1 famsa -t {threads} {params.output_directory}/5_orthology_clusters/{{}} {params.output_directory}/6_alignments/{{}}.aln &> {log}'

rule bmge:
    input:
        f'{output_directory}/done/6_alignments_done/'+'{group}.done',
    output:
        touch(f'{output_directory}/done/7_bmge_done/'+'{group}.done'),
    conda:
        "envs/bmge-v1.12.yml"
    log:
        f'{output_directory}/'+'logs/7_bmge/{group}.log'
    benchmark:
        f'{output_directory}/'+'benchmarks/7_bmge/{group}.txt'
    resources:
        mem_mb = 8000,
        runtime = "2d"
    params:
        output_directory = output_directory,
        stubs = lambda wildcards: '\n'.join([cluster for cluster in cluster_names if clusters_by_size[cluster] == wildcards.group]),
    shell:
        'mkdir -p {params.output_directory}/7_bmge/ && echo "{params.stubs}" |parallel -j1 bmge -i {params.output_directory}/6_alignments/{{}}.aln -of {params.output_directory}/7_bmge/{{}}.bmge.faa -t AA -m BLOSUM30 &> {log}'
        
rule gene_trees_lg_g:
    input:
        f'{output_directory}/done/7_bmge_done/'+'{group}.done',
    output:
        touch(f'{output_directory}/done/8_gene_trees_lg_g_done/'+'{group}.done'),
    conda:
        "envs/iqtree-v2.2.2.9.yml"
    threads: 20
    resources:
        mem_mb = 80000,
    log:
        f'{output_directory}/'+'logs/8_gene_trees_lg_g/{group}.log'
    benchmark:
        f'{output_directory}/'+'benchmarks/8_gene_trees_lg_g/{group}.txt'
    params:
        output_directory = output_directory,
        stubs = lambda wildcards: '\n'.join([cluster for cluster in cluster_names if clusters_by_size[cluster] == wildcards.group]),
    shell: # This can be a bit annoying. IQTREE fails with non-zero exitstatus when there's a finished tree file, but it's not actually an error.
        'mkdir -p {params.output_directory}/8_gene_trees_lg_g/ && echo "{params.stubs}" |parallel -j1 iqtree -st AA -s {params.output_directory}/7_bmge/{{}}.bmge.faa -nt {threads} -m LG+G -bb 1000 -alrt 1000 -pre {params.output_directory}/8_gene_trees_lg_g/{{}}.aln &> {log}'

rule gene_trees_done:
    input:
        expand(f'{output_directory}/done/8_gene_trees_lg_g_done/'+'{group}.done', group=set(clusters_by_size.values())),
    output:
        done = touch(f'{output_directory}/done/8_gene_trees_done.done'),

rule validate_gene_trees:
    input:
        f'{output_directory}/done/8_gene_trees_done.done',
    output:
        touch(f"{output_directory}/done/8.5_gene_trees_validated.done"),
    conda:
        "envs/ape_R.yml",
    resources:
        mem_mb = 4000,
    threads: 1,
    shell:
        "Rscript {validate_gene_trees} --tree-files {output_directory}/8_gene_trees_lg_g"

rule generate_speciesrax_families:
    output:
        families = f'{output_directory}/9_families_alerax.txt',
        families_done = touch(f'{output_directory}/done/9_families_alerax.done'),
    params:
        gene_trees_directory = f'{output_directory}/8_gene_trees_lg_g',
        clusters_exploded_directory = f'{output_directory}/5_orthology_clusters',
    log:
        f'{output_directory}/'+'logs/9_families_alerax.log'
    resources:
        mem_mb = 1000,
    shell:
        '{generate_speciesrax_families} --gene-trees-directory {params.gene_trees_directory} --clusters-exploded-directory {params.clusters_exploded_directory} > {output.families}'

rule alerax:
    input:
        families = f'{output_directory}/9_families_alerax.txt',
        validation_done = f"{output_directory}/done/8.5_gene_trees_validated.done",
    output:
        done = touch(f'{output_directory}/done/10_alerax.done'),
        species_tree = f'{output_directory}/10_alerax/species_trees/inferred_species_tree.newick',
    threads: 32
    resources:
        queue = 'microbiome',
        mem_mb = 350_000, #256_000, # family derep (~1100 species) used 153GB max_vms, but only max_rss 24GB.
    params:
        prefix = lambda wildcards, input, output: output.species_tree.replace('/species_trees/inferred_species_tree.newick', '')
    benchmark:
        f'{output_directory}/'+'benchmarks/10_alerax.txt'
    conda:
        "generax-v2.0.4"
    log:
        f'{output_directory}/'+'logs/10_alerax.log'
    shell:
        #'mpiexec -np {threads} /home/n10461116/git/Better_Alerax/AleRax/build/bin/alerax --families {input.families} --species-tree-search HYBRID --species-tree MiniNJ --rec-model UndatedDTL --model-parametrization PER-FAMILY --prune-species-tree --prefix {params.prefix} &> {log}'
        #'mpiexec -np {threads} generax --families {input.families} --strategy SKIP --si-strategy HYBRID --species-tree MiniNJ --rec-model UndatedDTL --per-family-rates --prune-species-tree --si-estimate-bl --si-quartet-support --prefix {params.prefix} &> {log}'
        'mpiexec -np {threads} generax --families {input.families} --strategy SKIP --si-strategy HYBRID --species-tree MiniNJ --rec-model UndatedDTL --per-family-rates --prune-species-tree --si-estimate-bl --si-quartet-support --prefix {params.prefix} &> {log}'

rule prep_for_tax2tree:
    input:
        {taxonomies}
    output:
        tsv=f'{output_directory}/11_taxonomy_for_tax2tree.tsv'
    conda:
        "envs/General.yml"
    resources:
        mem_mb = 1000,
    params:
        middle = f'{output_directory}/11_for_prep_for_tax2tree'
    shell:
        "cut -f1,3 {input} > {params.middle} && {prep_for_tax2tree} --input {params.middle} > {output.tsv}"

rule tax2tree:
    input:
        map=f'{output_directory}/11_taxonomy_for_tax2tree.tsv',
        species_tree=f'{output_directory}/10_alerax/species_trees/inferred_species_tree.newick',
    output:
        tree=f'{output_directory}/12_tax2tree.tree',
    conda:
        "envs/tax2tree.yml",
    resources:
        mem_mb = 1000,
    shell:
        "t2t decorate --consensus-map {input.map} -o {output.tree} -t {input.species_tree}"
        