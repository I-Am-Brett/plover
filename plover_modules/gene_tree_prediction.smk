make_trees_binary = f'{snakemake_dir}/gene_tree_prediction/make_trees_binary.py'
count_unique_sequences_py = f'{snakemake_dir}/gene_tree_prediction/count_unique_seqs.py'

# make_gene_cluster_reduction_chunks always emits exactly max_chunks chunk files, so the chunk
# set is statically known (no checkpoint/glob_wildcards required).
def detect_groups(wildcards):
    return expand(f"{done_dir}/8_gene_trees/{{n}}.done", n=range(max_chunks))

rule align_gene_families:
    input:
        gene_cluster_reduction_chunk = f"{output_directory}/5_chosen_shared_genes/chunks/" + "chunk_{gene_cluster_reduction_chunk}.txt",
    output:
        done = touch(f'{done_dir}/6_alignments/'+'{gene_cluster_reduction_chunk}.done'),
    conda:
        f"{snakemake_envs}/famsa.yml" 
    threads: min(2, max_cpus)
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_chunk(wildcards, input, 500, 8000, "gene_cluster_reduction_chunk"),
        runtime = 2880,
    benchmark:
        f'{benchmarks_dir}/6_alignments/'+'{gene_cluster_reduction_chunk}.txt'
    shell:
        """
        # Empty (padded) chunk: nothing to do, mark done and exit.
        if [[ ! -s {input.gene_cluster_reduction_chunk} ]]; then
            exit 0
        fi

        cat {input.gene_cluster_reduction_chunk} | parallel -j1 '

        input_file={{}}

        # Strip extension and path
        basename_file_without_extension=$(basename "$input_file" | sed "s/\.[^.]*$//")

        # Get first few characters for subfolder structure
        folder1=${{basename_file_without_extension:0:2}}
        folder2=${{basename_file_without_extension:2:2}}

        # Determine output directories / subdirectories based on filenames.
        if [[ ${{#basename_file_without_extension}} -lt 2 ]]; then
            famsa_output_dir="{output_directory}/6_alignments"
        elif [[ ${{#basename_file_without_extension}} -lt 4 ]]; then
            famsa_output_dir="{output_directory}/6_alignments/$folder1"
        else
            famsa_output_dir="{output_directory}/6_alignments/$folder1/$folder2"
        fi

        # Make the subdirectories if necessary
        mkdir -p "$famsa_output_dir"

        output_file="$famsa_output_dir/${{basename_file_without_extension}}.aln"

        # Skip if output file already exists
        if [[ -s "$output_file" ]]; then
            exit 0
        fi

        # Run famsa
        famsa -t {threads} {{}} $output_file
        '
        """ 

rule trim_gene_family_alignments:
    input:
        gene_cluster_reduction_chunk = f"{output_directory}/5_chosen_shared_genes/chunks/" + "chunk_{gene_cluster_reduction_chunk}.txt",
        aln_done = f"{done_dir}/6_alignments/" + '{gene_cluster_reduction_chunk}.done',
    output:
        touch(f'{done_dir}/7_alignment_trimming/'+'{gene_cluster_reduction_chunk}.done'),
    conda:
        f"{snakemake_envs}/bmge-v1.12.yml"
    benchmark:
        f'{benchmarks_dir}/7_alignment_trimming/'+'{gene_cluster_reduction_chunk}.txt'
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_chunk(wildcards, input, 500, 4000, "gene_cluster_reduction_chunk"),
        runtime = 2880
    shell:
        """
        # Empty (padded) chunk: nothing to do, mark done and exit.
        if [[ ! -s {input.gene_cluster_reduction_chunk} ]]; then
            exit 0
        fi

        cat {input.gene_cluster_reduction_chunk} | parallel -j1 '
        input_file={{}}

        # Strip extension and path
        basename_file_without_extension=$(basename "$input_file" | sed "s/\.[^.]*$//")

        # Get first few characters for subfolder structure
        folder1=${{basename_file_without_extension:0:2}}
        folder2=${{basename_file_without_extension:2:2}}

        # Determine output directories / subdirectories based on filenames.
        if [[ ${{#basename_file_without_extension}} -lt 2 ]]; then
            bmge_output_dir="{output_directory}/7_alignment_trimming"
            famsa_input_file="{output_directory}/6_alignments/${{basename_file_without_extension}}.aln"
        elif [[ ${{#basename_file_without_extension}} -lt 4 ]]; then
            bmge_output_dir="{output_directory}/7_alignment_trimming/$folder1"
            famsa_input_file="{output_directory}/6_alignments/$folder1/${{basename_file_without_extension}}.aln"
        else
            bmge_output_dir="{output_directory}/7_alignment_trimming/$folder1/$folder2"
            famsa_input_file="{output_directory}/6_alignments/$folder1/$folder2/${{basename_file_without_extension}}.aln"
        fi

        # Make the subdirectories if necessary
        mkdir -p "$bmge_output_dir"

        output_file="$bmge_output_dir/${{basename_file_without_extension}}.bmge"

        # Skip if output file already exists
        if [[ -s "$output_file" ]]; then
            exit 0
        fi

        # Run BMGE iteratively. Starting with -h score of 0.4, 0.6, 0.8, then 1. After each iteration, check if the output file has fewer headers (>) than the input file. If so, continue to retry. If it has the same headers, break the loop. If we go through all the values and still have fewer headers, just copy the input file to the output file.
        for h in 0.6 0.8 0.99 1; do
            for g in 0.6 0.8 0.99 1; do
                echo "Running BMGE with -h $h and -g $g"
                bmge -i $famsa_input_file -of $output_file -h $h -g $g -t AA -m BLOSUM62
                if [[ $(grep -c "^>" $output_file) -eq $(grep -c "^>" $famsa_input_file) ]]; then
                    break 2
                fi
                if [[ $h == 1 ]]; then
                    if [[ $g == 1 ]]; then
                        cp $famsa_input_file $output_file
                    fi
                fi
            done
        done
        '
        """

rule predict_gene_trees:
    input:
        gene_cluster_reduction_chunk = f'{output_directory}/5_chosen_shared_genes/chunks/chunk_' + '{gene_cluster_reduction_chunk}.txt',
        done = f'{done_dir}/7_alignment_trimming/'+'{gene_cluster_reduction_chunk}.done',
    output:
        touch(f'{done_dir}/8_gene_trees/'+'{gene_cluster_reduction_chunk}.done'),
    conda:
        f"{snakemake_envs}/gene_trees.yml"
    threads: lambda wildcards, input: get_threads_chunk(wildcards, input, 0.5, 1, "gene_cluster_reduction_chunk"),
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_chunk(wildcards, input, 54000, 4000, "gene_cluster_reduction_chunk"),
        runtime = 2880,
    benchmark:
        f'{benchmarks_dir}/8_gene_trees/'+'{gene_cluster_reduction_chunk}.txt'
    shell:
        """
        # Empty (padded) chunk: nothing to do, mark done and exit.
        if [[ ! -s {input.gene_cluster_reduction_chunk} ]]; then
            exit 0
        fi

        cat {input.gene_cluster_reduction_chunk} | parallel -j1 '

        input_file={{}}

        # Strip extension and path
        basename_file_without_extension=$(basename "$input_file" | sed "s/\.[^.]*$//")

        # Get first few characters for subfolder structure
        folder1=${{basename_file_without_extension:0:2}}
        folder2=${{basename_file_without_extension:2:2}}

        # Determine output directories / subdirectories based on filenames.
        if [[ ${{#basename_file_without_extension}} -lt 2 ]]; then
            gene_tree_output_dir="{output_directory}/8_gene_trees"
            bmge_input_file="{output_directory}/7_alignment_trimming/${{basename_file_without_extension}}.bmge"
        elif [[ ${{#basename_file_without_extension}} -lt 4 ]]; then
            gene_tree_output_dir="{output_directory}/8_gene_trees/$folder1"
            bmge_input_file="{output_directory}/7_alignment_trimming/$folder1/${{basename_file_without_extension}}.bmge"
        else
            gene_tree_output_dir="{output_directory}/8_gene_trees/$folder1/$folder2"
            bmge_input_file="{output_directory}/7_alignment_trimming/$folder1/$folder2/${{basename_file_without_extension}}.bmge"
        fi

        # Make the subdirectories if necessary
        mkdir -p "$gene_tree_output_dir"

        output_prefix="$gene_tree_output_dir/${{basename_file_without_extension}}"
        output_file="$output_prefix.treefile"

        # Skip if output file already exists
        if [[ -s "$output_file" ]]; then
            exit 0
        fi

        # If gene_tree_tool == "auto", get the filesize of the input file. If it is more than 0.5MB, use FastTree, otherwise use iqtree
        if [[ "{gene_tree_tool}" == "auto" ]]; then
            bmge_input_file_size=$(stat -c%s "$bmge_input_file")
            if [[ $bmge_input_file_size -gt 500000 ]]; then
                gene_tree_strategy="fasttree"
            else
                gene_tree_strategy="iqtree"
            fi
        else
            gene_tree_strategy="{gene_tree_tool}"
        fi

        if [[ $gene_tree_strategy == "fasttree" ]]; then
            fasttree_log_file="$output_prefix.fasttree.log"
            #If the input file is more than 1GB use the -fastest option
            if [[ $bmge_input_file_size -gt 1000000000 ]]; then
                FastTreeMP -fastest -log $fasttree_log_file $bmge_input_file > $output_prefix.treefile
            else
                FastTreeMP -log $fasttree_log_file $bmge_input_file > $output_prefix.treefile
            fi
        elif [[ $gene_tree_strategy == "iqtree" ]]; then
            unique_count=$(python {count_unique_sequences_py} "$bmge_input_file")
            echo "Unique sequences: $unique_count"
            if [[ "$unique_count" -le 4 ]]; then
                iqtree -st AA -s "$bmge_input_file" -keep-ident -nt AUTO -m LG+G -bb 1000 -nm 1000 -alrt 1000 -pre "$output_prefix" -safe -wbt
            else
                iqtree -st AA -s "$bmge_input_file" -nt AUTO --mrate E,I,R,I+R -bb 1000 -nm 1000 -alrt 1000 -pre "$output_prefix" -safe -wbt
            fi
        fi
        '
        """

rule gene_trees_done:
    input:
        detect_groups
    output:
        touch(f'{done_dir}/8_all_gene_trees_done.done')

rule validate_gene_trees:
    input:
        f'{done_dir}/8_all_gene_trees_done.done'
    output:
        touch(f'{done_dir}/9_all_gene_trees_made_binary.done')
    resources:
        mem_mb=min(16000, max_mem * 1024),
        runtime = 960
    conda:
        f"{snakemake_envs}/plover_scripts.yml"
    log:
        f'{log_dir}/9_gene_trees_validation.log'
    benchmark:
        f'{benchmarks_dir}/9_gene_trees_validation.txt'
    shell:
        'python {make_trees_binary} --tree-files {output_directory}/8_gene_trees >> {log} 2>&1'

rule compress_gene_trees:
    input:
        f'{done_dir}/9_all_gene_trees_made_binary.done'
    output:
        touch(f'{done_dir}/9_all_gene_trees_compressed.done')
    resources:
        mem_mb=min(16000, max_mem * 1024),
        runtime = 480
    conda:
        f"{snakemake_envs}/plover_scripts.yml"
    params:
        gene_tree_folder = f"{output_directory}/8_gene_trees",
        output_trees = f"{output_directory}/9_gene_trees_clean/contrees.txt",
        output_order = f"{output_directory}/9_gene_trees_clean/contree_ids.txt",
        output_gene_locations = f"{output_directory}/9_gene_trees_clean/contree_locations.txt",
        output_gene_tree_folder = f"{output_directory}/9_gene_trees_clean"
    benchmark:
        f'{benchmarks_dir}/9_compress_gene_trees.txt'
    shell:
        """
        mkdir -p {params.output_gene_tree_folder}
        find {params.gene_tree_folder} -name '*.treefile' | sort > {params.output_gene_locations}
        while read path; do
            echo $(basename $path) >> {params.output_order}
            head -n 1 $path >> {params.output_trees}
        done < {params.output_gene_locations}
        """