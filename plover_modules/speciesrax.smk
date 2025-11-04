generate_speciesrax_families = f'{snakemake_dir}/speciesrax/generate_speciesrax_families.py'
monophyletic_tester = f'{snakemake_dir}/speciesrax/monophyletic_tester.py'

rule generate_speciesrax_families:
    input:
        f'{done_dir}/8_all_gene_trees_made_binary.done'
    output:
        families_done = touch(f'{output_directory}/done/9_speciesrax_families.done'),
        families = f'{output_directory}/9_families.txt'
    conda:
        f"{snakemake_envs}/general.yml"
    resources:
        mem_mb = 1000,
        runtime = "1d"
    params:
        gene_trees_directory = f'{output_directory}/8_gene_trees',
        clusters_exploded_directory = f'{output_directory}/5_chosen_shared_genes'
    benchmark:
        f'{output_directory}/benchmarks/9_generate_speciesrax_families.txt'
    shell:
        '{generate_speciesrax_families} --gene-trees-directory {params.gene_trees_directory} --clusters-exploded-directory {params.clusters_exploded_directory} > {output.families}'

rule speciesrax:
    input:
        families = f'{output_directory}/9_families.txt'
    output:
        done = touch(f'{output_directory}/done/10_speciesrax.done'),
        species_tree = f'{output_directory}/10_speciesrax/species_trees/inferred_species_tree.newick',
    threads: 32
    resources:
        mem_mb = 350_000
    params:
        prefix = lambda wildcards, input, output: output.species_tree.replace('/species_trees/inferred_species_tree.newick', '')
    benchmark:
        f'{output_directory}/benchmarks/10_speciesrax.txt'
    conda:
        f"{snakemake_envs}/generax-v2.0.4.yml"
    log:
        f'{output_directory}/logs/10_speciesrax.log'
    shell:
        'mpiexec -np {threads} generax --families {input.families} --strategy SKIP --si-strategy HYBRID --species-tree MiniNJ --rec-model UndatedDTL --per-family-rates --prefix {params.prefix} &> {log}'

rule copy_species_tree:
    input:
        species_tree = f'{output_directory}/10_speciesrax/species_trees/inferred_species_tree.newick'
    output:
        touch(f'{output_directory}/done/10_species_tree_copied.done'),
        final_tree = f'{output_directory}/plover_species_tree.nwk'
    shell:
        'cp {input.species_tree} {output.final_tree}'

rule test_monophyleticity:
    input:
        species_tree = f'{output_directory}/plover_species_tree.nwk',
        taxonomy = {taxonomies}
    output:
        touch(f'{output_directory}/done/11_monophyleticity_test.done')
    conda:
        f"{snakemake_envs}/monophyletic_tester.yml"
    params:
        mono_output = f'{output_directory}/11_monophyleticity_test'
    shell:
        'mkdir {params.mono_output} && python {monophyletic_tester} --tree {input.species_tree} --tax {input.taxonomy} --output {params.mono_output}/monophyleticity_test.tsv'