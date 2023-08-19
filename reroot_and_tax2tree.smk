output_directory = config['output_directory']
outgroup_taxon = config['outgroup_taxon']

rule all:
    input:
        f'{output_directory}/rerooted_tax2tree.tree',

rule reroot:
    input:
        taxonomy='taxonomies',
        tree = f'{output_directory}/speciesrax/species_trees/inferred_species_tree.newick',
    output:
        tree = f'{output_directory}/rerooted.nwk'
    conda:
        "envs/reroot.yml"
    params:
        middle = f'{output_directory}/for_reroot',
        outgroup_taxon = outgroup_taxon
    shell:
        'cut -f1,3 {input.taxonomy} > {params.middle} && bin/reroot.py --taxonomy {params.middle} --tree {input.tree} --outgroup-taxon {params.outgroup_taxon} --output-tree {output.tree}'

rule tax2tree:
    input:
        map=f'{output_directory}/taxonomy_for_tax2tree.tsv',
        species_tree=f'{output_directory}/rerooted.nwk',
    output:
        tree=f'{output_directory}/rerooted_tax2tree.tree',
    conda:
        "envs/tax2tree.yml"
    shell:
        "t2t decorate --consensus-map {input.map} -o {output.tree} -t {input.species_tree}"

# rule assess_taxonomic_consistency:
#     input:
#         tree=f'{output_directory}/tax2tree.tree',
#         taxonomy=f'{output_directory}/taxonomy_for_tax2tree.tsv',
#     output:
#         f'{output_directory}/consistency_report.txt',
