validate_gene_trees = f'{snakemake_dir}/gene_tree_prediction/validate_trees.r'

def detect_groups(wildcards):
    checkpoint_output = checkpoints.create_chunks.get(**wildcards).output[0]
    if gene_tree_type == 'iqtree':
        chunks = expand(f"{output_directory}/done/8_gene_trees_done/iqtree_" + "{chunk}.done", chunk = glob_wildcards(os.path.join(checkpoint_output, "{chunk}")).chunk)
    else:
        chunks = expand(f"{output_directory}/done/8_gene_trees_done/fasttree_" + "{chunk}.done", chunk = glob_wildcards(os.path.join(checkpoint_output, "{chunk}")).chunk)
    return [chunk for chunk in chunks if chunk != '.snakemake_timestamp']

rule align_clusters:
    input:
        unaligned_files = f"{output_directory}/5.5_chosen_shared_genes_chunks/" + "{chunk}"
    output:
        done = touch(f'{output_directory}/done/6_alignments_done/'+'{chunk}.done'),
    conda:
        f"{snakemake_envs}/famsa.yml" 
    threads: 2
    resources:
        mem_mb = 32000, # Very overkill... maybe ?
        runtime = "2d",
    log:
        f'{output_directory}/'+'logs/6_alignments/{chunk}'
    benchmark:
        f'{output_directory}/'+'benchmarks/6_alignments/{chunk}.txt'
    params:
        output_directory = output_directory,
    shell:
        """
        mkdir -p {params.output_directory}/6_alignments
        cat {params.output_directory}/5.5_chosen_shared_genes_chunks/{wildcards.chunk} | parallel -j1 'famsa -t {threads} {params.output_directory}/5_chosen_shared_genes/{{}} {params.output_directory}/6_alignments/{{}}.aln &> {log}_{{}}.log'
        """ 

rule bmge:
    input:
        f'{output_directory}/done/6_alignments_done/'+'{chunk}.done',
    output:
        touch(f'{output_directory}/done/7_alignment_trimming_done/'+'{chunk}.done'),
    conda:
        f"{snakemake_envs}/bmge-v1.12.yml"
    log:
        f"{output_directory}/logs/7_alignment_trimming/"+"{chunk}"
    benchmark:
        f'{output_directory}/'+'benchmarks/7_alignment_trimming/{chunk}.txt'
    resources:
        mem_mb = 8000,
        runtime = "2d"
    params:
        output_directory = output_directory,
    shell:
        """
        mkdir -p {params.output_directory}/7_alignment_trimming
        cat {params.output_directory}/5.5_chosen_shared_genes_chunks/{wildcards.chunk} | parallel -j1 '
            bmge -i {params.output_directory}/6_alignments/{{}}.aln -of {params.output_directory}/7_alignment_trimming/{{}}.bmge -t AA -m BLOSUM30 -h 0.8 &> {log}_{{}}.log
            if [ ! -s {params.output_directory}/7_alignment_trimming/{{}}.bmge ]; then
                echo "File {params.output_directory}/7_alignment_trimming/{{}}.bmge is empty. Copying original..." >> {log}_{{}}.log
                cp {params.output_directory}/6_alignments/{{}}.aln {params.output_directory}/7_alignment_trimming/{{}}.bmge
            fi
        '
        """

rule gene_trees_iqtree:
    input:
        f'{output_directory}/done/7_alignment_trimming_done/'+'{chunk}.done',
    output:
        touch(f'{output_directory}/done/8_gene_trees_done/iqtree_'+'{chunk}.done'),
    conda:
        f"{snakemake_envs}/gene_trees.yml"
    threads: 1
    resources:
        mem_mb = 320000,
    log:
        f'{output_directory}/'+'logs/8_gene_trees/{chunk}'
    benchmark:
        f'{output_directory}/'+'benchmarks/8_gene_trees/{chunk}.txt'
    params:
        output_directory = output_directory,
    shell:
        """
        mkdir -p {params.output_directory}/8_gene_trees
        cat {params.output_directory}/5.5_chosen_shared_genes_chunks/{wildcards.chunk} | parallel -j1 '
            if [[ ! -s {params.output_directory}/7_alignment_trimming/{{}}.bmge ]]; then
                echo "File {params.output_directory}/7_alignment_trimming/{{}}.bmge is empty. Skipping..." &> {log}_{{}}.log
            else
                if [[ $(grep -c "^>" {params.output_directory}/7_alignment_trimming/{{}}.bmge) -lt 4 ]]; then
                    echo "File {params.output_directory}/7_alignment_trimming/{{}}.bmge has fewer than 4 sequences. Skipping..." &> {log}_{{}}.log
                else
                    if [[ ! -f {params.output_directory}/8_gene_trees/{{}}.contree ]]; then
                        iqtree -st AA -s {params.output_directory}/7_alignment_trimming/{{}}.bmge -keep-ident -nt {threads} -m LG+G -bb 1000 -nm 500 -alrt 1000 -pre {params.output_directory}/8_gene_trees/{{}} &> {log}_{{}}.log
                    fi
                fi
            fi
        '
        """

rule gene_trees_fasttree:
    input:
        f'{output_directory}/done/7_alignment_trimming_done/'+'{chunk}.done',
    output:
        touch(f'{output_directory}/done/8_gene_trees_done/fasttree_'+'{chunk}.done'),
    conda:
        f"{snakemake_envs}/gene_trees.yml"
    threads: 1
    resources:
        mem_mb = 240000,
    log:
        f'{output_directory}/'+'logs/8_gene_trees/{chunk}'
    benchmark:
        f'{output_directory}/'+'benchmarks/8_gene_trees/{chunk}.txt'
    params:
        output_directory = output_directory,
    shell:
        """
        mkdir -p {params.output_directory}/8_gene_trees
        cat {params.output_directory}/5.5_chosen_shared_genes_chunks/{wildcards.chunk} | parallel -j1 '
            if [[ ! -s {params.output_directory}/7_alignment_trimming/{{}}.bmge ]]; then
                echo "File {params.output_directory}/7_alignment_trimming/{{}}.bmge is empty. Skipping..." &> {log}_{{}}.log
            else
                if [[ $(grep -c "^>" {params.output_directory}/7_alignment_trimming/{{}}.bmge) -lt 4 ]]; then
                    echo "File {params.output_directory}/7_alignment_trimming/{{}}.bmge has fewer than 4 sequences. Skipping..." &> {log}_{{}}.log
                else
                    fasttree {params.output_directory}/7_alignment_trimming/{{}}.bmge > {params.output_directory}/8_gene_trees/{{}}.contree 2> {log}_{{}}.log 
                fi
            fi
        '
        """

rule gene_trees_done:
    input:
        detect_groups
    output:
        touch(f'{output_directory}/done/8_all_gene_trees_done.done')

rule refine_gene_tree_folder:
    input:
        f'{output_directory}/done/8_all_gene_trees_done.done'
    output:
        touch(f'{output_directory}/done/8_gene_trees_refined.done')
    resources:
        mem_mb = 20000,
    threads: 1,
    shell:
        """
        tar --exclude='*.contree' --exclude='gene_tree_support.tar.gz' -czvf {output_directory}/8_gene_trees/gene_tree_support.tar.gz {output_directory}/8_gene_trees && \
        find {output_directory}/8_gene_trees -type f -not -name '*.contree' -not -name 'gene_tree_support.tar.gz' -delete
        """
#        find {output_directory}/8_gene_trees -type f -not -name '*.contree' -not -name 'gene_tree_support.tar.gz' -delete    

rule validate_gene_trees:
    input:
        f'{output_directory}/done/8_gene_trees_refined.done',
    output:
        touch(f'{output_directory}/done/8.5_gene_trees_validated.done')
    conda:
        f"{snakemake_envs}/ape_R.yml"
    shell:
        'Rscript {validate_gene_trees} --tree-files {output_directory}/8_gene_trees'