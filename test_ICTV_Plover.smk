from snakemake.workflow import workflow
import os
from collections import defaultdict

config_input_folder = config["input"]
output_directory = config["output"]

# Get relative script directories from workflow location
snakemake_dir = f'{workflow.basedir}/bin'
snakemake_envs = f'{workflow.basedir}/envs'
create_orf_chunks = f'{snakemake_dir}/create_orf_chunks.py'
orfFinder = f'{snakemake_dir}/ORFfinder'
rename_proteomes = f'{snakemake_dir}/rename_proteomes.py'
explode_clusters = f'{snakemake_dir}/explode_clusters.py'
subset_clusters = f'{snakemake_dir}/Matrix_Subset_Clusters.py'
generate_speciesrax_families = f'{snakemake_dir}/generate_speciesrax_families.py'
validate_gene_trees = f'{snakemake_dir}/validate_trees.r'
prep_for_tax2tree = f'{snakemake_dir}/prep_for_tax2tree.py'
taxonomies = f'{workflow.basedir}/taxonomies'
create_chunks = f'{snakemake_dir}/create_chunks.py'
monophyletic_tester = f'{snakemake_dir}/monophyletic_tester.py'

chunk_files = os.listdir(f'{config_input_folder}')

rule all:
    input:
        expand(f'{output_directory}/done/8_gene_trees_done/'+'{chunk}.done', chunk = chunk_files)


rule align_clusters:
    input:
        unaligned_files = f'{config_input_folder}/'+'{chunk}'
    output:
        done = touch(f'{output_directory}/done/6_alignments_done/'+'{chunk}.done'),
    conda:
        f"{snakemake_envs}/famsa.yml" 
    threads: 1
    resources:
        mem_mb = 4000, # Very overkill... maybe ?
        runtime = "14d",
    log:
        f'{output_directory}/'+'logs/6_alignments/{chunk}.log'
    benchmark:
        f'{output_directory}/'+'benchmarks/6_alignments/{chunk}.txt'
    params:
        output_directory = output_directory,
    shell:
        """
        mkdir -p {params.output_directory}/6_alignments
        cat {config_input_folder}/{wildcards.chunk} | parallel -j1 famsa -t {threads} {params.output_directory}/5_chosen_shared_genes/{{}} {params.output_directory}/6_alignments/{{}}.aln &> {log}
        """ 

rule bmge:
    input:
        f'{output_directory}/done/6_alignments_done/'+'{chunk}.done',
    output:
        touch(f'{output_directory}/done/7_alignment_trimming_done/'+'{chunk}.done'),
    conda:
        f"{snakemake_envs}/bmge-v1.12.yml"
    log:
        f"{output_directory}/logs/7_alignment_trimming/"+"{chunk}.log"
    benchmark:
        f'{output_directory}/'+'benchmarks/7_alignment_trimming/{chunk}.txt'
    resources:
        mem_mb = 4000,
        runtime = "14d"
    params:
        output_directory = output_directory,
    shell:
        """
        mkdir -p {params.output_directory}/7_alignment_trimming
        cat {config_input_folder}/{wildcards.chunk} | parallel -j1 '
            if [[ '{{}}' =~ \.faa$ ]]; then 
                bmge -i {params.output_directory}/6_alignments/{{}}.aln -of {params.output_directory}/7_alignment_trimming/{{}}.bmge -t AA -m BLOSUM30 &> {log}
            else 
                bmge -i {params.output_directory}/6_alignments/{{}}.aln -of {params.output_directory}/7_alignment_trimming/{{}}.bmge -t DNA &> {log}
            fi
        '
        """

rule gene_trees:
    input:
        f'{output_directory}/done/7_alignment_trimming_done/'+'{chunk}.done',
    output:
        touch(f'{output_directory}/done/8_gene_trees_done/'+'{chunk}.done'),
    conda:
        f"{snakemake_envs}/gene_trees.yml"
    threads: 1
    resources:
        mem_mb = 4000,
    log:
        f'{output_directory}/'+'logs/8_gene_trees/{chunk}'
    benchmark:
        f'{output_directory}/'+'benchmarks/8_gene_trees/{chunk}.txt'
    params:
        output_directory = output_directory,
    shell:
        """
        mkdir -p {params.output_directory}/8_gene_trees
        cat {config_input_folder}/{wildcards.chunk} | parallel -j1 '
            if [[ '{{}}' =~ \.faa$ ]]; then
                iqtree -st AA -s {params.output_directory}/7_alignment_trimming/{{}}.bmge --redo -keep-ident -nt {threads} -m LG+G -bb 1000 -nm 500 -alrt 1000 -pre {params.output_directory}/8_gene_trees/{{}} &> {log}
            else
                iqtree -st DNA -s {params.output_directory}/7_alignment_trimming/{{}}.bmge --redo -keep-ident -nt {threads} -m HKY+G -bb 1000 -nm 500 -alrt 1000 -pre {params.output_directory}/8_gene_trees/{{}} &> {log}
            fi
        '
        """

# rule validate_gene_trees:
#     input:
#         f'{output_directory}/done/8_all_gene_trees_done.done',
#     output:
#         touch(f'{output_directory}/done/8.5_gene_trees_validated.done')
#     conda:
#         f"{snakemake_envs}/ape_R.yml"
#     shell:
#         'Rscript {validate_gene_trees} --tree-files {output_directory}/8_gene_trees'
