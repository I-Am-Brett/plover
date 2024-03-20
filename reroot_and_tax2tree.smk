output_directory = config['output_directory']
outgroup_taxon = config['outgroup_taxon']
print(outgroup_taxon)

# Get relative script directories from workflow location
snakemake_dir = f'{workflow.basedir}/bin'
reroot = f'{snakemake_dir}/reroot.py'
taxonomies = f'{workflow.basedir}/taxonomies'

trees = ['inferred_species_tree.newick', 'starting_species_tree.newick']

wildcard_constraints:
    tree = r'(inferred_species_tree.newick|starting_species_tree.newick)'

rule all:
    input:
        expand(f'{output_directory}'+'/14_tax2tree/{tree}', tree=trees)

rule reroot:
    input:
        taxonomy={taxonomies},
        tree = f'{output_directory}'+'/10_speciesrax/species_trees/{tree}',
    output:
        tree = f'{output_directory}'+'/13_rerooted/{tree}'
    conda:
        "envs/reroot.yml"
    params:
        middle = f'{output_directory}/13_rerooted/for_reroot',
        outgroup_taxon = outgroup_taxon
    shell:
        'cut -f1,3 {input.taxonomy} > {params.middle} && {reroot} --taxonomy {params.middle} --tree {input.tree} --outgroup-taxon {params.outgroup_taxon} --output-tree {output.tree}'

rule tax2tree:
    input:
        map=f'{output_directory}/11_taxonomy_for_tax2tree.tsv',
        species_tree=f'{output_directory}'+'/13_rerooted/{tree}',
    output:
        tree=f'{output_directory}'+'/14_tax2tree/{tree}',
        tree_no_numbers = f'{output_directory}'+'/14_tax2tree/{tree}.no_numbers'
    conda:
        "envs/tax2tree.yml"
    shell:
        "t2t decorate --consensus-map {input.map} -o {output.tree} -t {input.species_tree} && " \
        "t2t decorate --consensus-map {input.map} -o {output.tree_no_numbers} -t {input.species_tree} --no-suffix"

# rule assess_taxonomic_consistency:
#     input:
#         tree=f'{output_directory}/tax2tree.tree',
#         taxonomy=f'{output_directory}/taxonomy_for_tax2tree.tsv',
#     output:
#         f'{output_directory}/consistency_report.txt',
