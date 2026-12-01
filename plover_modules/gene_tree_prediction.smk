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
    params:
        rusage = f'{benchmarks_dir}/6_alignments/'+'{gene_cluster_reduction_chunk}.rusage',
    benchmark:
        f'{benchmarks_dir}/6_alignments/'+'{gene_cluster_reduction_chunk}.txt'
    shell:
        """
        rm -f {params.rusage}
        # Empty (padded) chunk: nothing to do, mark done and exit.
        if [[ ! -s {input.gene_cluster_reduction_chunk} ]]; then
            exit 0
        fi

        cat {input.gene_cluster_reduction_chunk} | {timed} {params.rusage} parallel -j1 '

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
    params:
        rusage = f'{benchmarks_dir}/7_alignment_trimming/'+'{gene_cluster_reduction_chunk}.rusage',
    shell:
        """
        rm -f {params.rusage}
        # Empty (padded) chunk: nothing to do, mark done and exit.
        if [[ ! -s {input.gene_cluster_reduction_chunk} ]]; then
            exit 0
        fi

        cat {input.gene_cluster_reduction_chunk} | {timed} {params.rusage} parallel -j1 '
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

# aligner: bratt
# BRATT (https://github.com/I-Am-Brett/BRATT, scripts copied from commit c2ecec4; keep them identical)
# aligns only the domain a cluster's genes share: hmmalign to the clustering's subfamily HMMs, placed
# by the HMMER hits between subfamilies that homology detection already computed. Then BMGE -h 0.8
# -g 0.8 (0.95 if 0.8 keeps nothing) and genes left with <= bratt_max_short_residues residues
# removed. Genes outside the cluster's main domain family are not in its alignment. It writes
# 7_alignment_trimming/<nested id>.bmge, so predict_gene_trees is the same for both aligners.
# A cluster BRATT cannot align (no domain family, BMGE keeps nothing, no genes left) goes through
# the FAMSA -> BMGE route above instead; those ids are listed in 6_alignments/bratt_fallback/.
bratt_scripts = f'{snakemake_dir}/gene_tree_prediction/bratt'
bratt_inputs = f'{output_directory}/6_alignments/bratt_inputs'

rule bratt_prepare_inputs:
    input:
        exploded = f'{done_dir}/5_chosen_shared_genes/exploded.done',
        chosen = f'{output_directory}/4_reduce_gene_families/orthology_clusters_subset',
    output:
        order = f'{bratt_inputs}/order.txt',
    params:
        clusters = f'{output_directory}/3_final_homolog_clusters.tsv',
        subfamilies = f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_cluster.tsv',
        supercluster_map = f'{output_directory}/2_shared_genes_detection/hmms/supercluster_map.csv',
        hmmsearch = f'{output_directory}/2_shared_genes_detection/hmms/total_hmmsearch.csv',
        proteins = f'{output_directory}/1_proteomes.fasta',
        rusage = f'{benchmarks_dir}/6_alignments/bratt_prepare_inputs.rusage',
    conda:
        f"{snakemake_envs}/bratt.yml"
    threads: 1
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/1_proteomes.fasta', 3, 8000),
        runtime = 480,
    log:
        f'{log_dir}/6_alignments/bratt_prepare_inputs.log'
    benchmark:
        f'{benchmarks_dir}/6_alignments/bratt_prepare_inputs.txt'
    shell:
        """
        rm -f {params.rusage}
        {timed} {params.rusage} python {bratt_scripts}/prepare_inputs.py --clusters {params.clusters} --subfamilies {params.subfamilies} \
            --supercluster-map {params.supercluster_map} --hmmsearch {params.hmmsearch} \
            --proteins {params.proteins} --subset {input.chosen} --outdir {bratt_inputs}/clusters \
            --order {output.order} &> {log}
        """

rule bratt_align_gene_families:
    input:
        gene_cluster_reduction_chunk = f"{output_directory}/5_chosen_shared_genes/chunks/" + "chunk_{gene_cluster_reduction_chunk}.txt",
        order = f'{bratt_inputs}/order.txt',
    output:
        done = touch(f'{done_dir}/7_alignment_trimming_bratt/' + '{gene_cluster_reduction_chunk}.done'),
    conda:
        f"{snakemake_envs}/bratt.yml"
    threads: min(2, max_cpus)
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_chunk(wildcards, input, 500, 8000, "gene_cluster_reduction_chunk"),
        runtime = 2880,
    params:
        ids = f'{output_directory}/6_alignments/bratt_chunks/' + 'chunk_{gene_cluster_reduction_chunk}.txt',
        fallback = f'{output_directory}/6_alignments/bratt_fallback/' + 'chunk_{gene_cluster_reduction_chunk}.txt',
        hmm_dir = f'{output_directory}/2_shared_genes_detection/hmms/hmms',
        work = f'{output_directory}/6_alignments/bratt',
        rusage = f'{benchmarks_dir}/7_alignment_trimming_bratt/' + '{gene_cluster_reduction_chunk}.rusage',
    log:
        f'{log_dir}/7_alignment_trimming_bratt/' + '{gene_cluster_reduction_chunk}.log'
    benchmark:
        f'{benchmarks_dir}/7_alignment_trimming_bratt/' + '{gene_cluster_reduction_chunk}.txt'
    shell:
        """
        rm -f {params.rusage}
        # Empty (padded) chunk: nothing to do, mark done and exit.
        if [[ ! -s {input.gene_cluster_reduction_chunk} ]]; then
            exit 0
        fi

        # Cluster ids: the chunk lists the clusters' .faa paths.
        mkdir -p $(dirname {params.ids}) $(dirname {params.fallback})
        sed 's#.*/##; s/\\.[^.]*$//' {input.gene_cluster_reduction_chunk} > {params.ids}

        {timed} {params.rusage} python {bratt_scripts}/align_clusters.py --clusters {params.ids} --inputs {bratt_inputs}/clusters \
            --hmm-dir {params.hmm_dir} --alignments {params.work} --trimmed {output_directory}/7_alignment_trimming \
            --trimmed-ext .bmge --max-short-residues {bratt_max_short_residues} --threads {threads} &> {log}

        # Clusters BRATT could not align: FAMSA on the whole proteins, then BMGE as above.
        : > {params.fallback}
        while read input_file; do
            id=$(basename "$input_file" | sed "s/\\.[^.]*$//")
            if [[ ${{#id}} -lt 2 ]]; then sub=""
            elif [[ ${{#id}} -lt 4 ]]; then sub="/${{id:0:2}}"
            else sub="/${{id:0:2}}/${{id:2:2}}"
            fi
            output_file="{output_directory}/7_alignment_trimming$sub/$id.bmge"
            if [[ -s "$output_file" ]]; then
                continue
            fi
            if [[ ! -s "{params.work}$sub/$id/summary.json" ]]; then
                echo "BRATT left no summary for cluster $id" >> {log}
                exit 1
            fi
            echo "$id" >> {params.fallback}
            echo "cluster $id: BRATT could not align it ($(grep -o '"status": "[a-z_]*"' {params.work}$sub/$id/summary.json)), FAMSA -> BMGE instead" >> {log}
            famsa_input_file="{output_directory}/6_alignments$sub/$id.aln"
            mkdir -p "{output_directory}/6_alignments$sub" "{output_directory}/7_alignment_trimming$sub"
            if [[ ! -s "$famsa_input_file" ]]; then
                {timed} {params.rusage} famsa -t {threads} "$input_file" "$famsa_input_file" >> {log} 2>&1
            fi
            for h in 0.6 0.8 0.99 1; do
                for g in 0.6 0.8 0.99 1; do
                    {timed} {params.rusage} bmge -i $famsa_input_file -of $output_file -h $h -g $g -t AA -m BLOSUM62 >> {log} 2>&1 || true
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
        done < {input.gene_cluster_reduction_chunk}
        """

def alignment_done(wildcards):
    step = '7_alignment_trimming_bratt' if aligner == 'bratt' else '7_alignment_trimming'
    return f'{done_dir}/{step}/{wildcards.gene_cluster_reduction_chunk}.done'

rule predict_gene_trees:
    input:
        gene_cluster_reduction_chunk = f'{output_directory}/5_chosen_shared_genes/chunks/chunk_' + '{gene_cluster_reduction_chunk}.txt',
        done = alignment_done,
    output:
        touch(f'{done_dir}/8_gene_trees/'+'{gene_cluster_reduction_chunk}.done'),
    conda:
        f"{snakemake_envs}/gene_trees.yml"
    threads: lambda wildcards, input: get_threads_chunk(wildcards, input, 0.5, 1, "gene_cluster_reduction_chunk"),
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_chunk(wildcards, input, 54000, 4000, "gene_cluster_reduction_chunk"),
        runtime = 2880,
    params:
        rusage = f'{benchmarks_dir}/8_gene_trees/'+'{gene_cluster_reduction_chunk}.rusage',
    benchmark:
        f'{benchmarks_dir}/8_gene_trees/'+'{gene_cluster_reduction_chunk}.txt'
    shell:
        """
        rm -f {params.rusage}
        # Empty (padded) chunk: nothing to do, mark done and exit.
        if [[ ! -s {input.gene_cluster_reduction_chunk} ]]; then
            exit 0
        fi

        cat {input.gene_cluster_reduction_chunk} | {timed} {params.rusage} parallel -j1 '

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
        done_marker="$output_prefix.plover_done"

        # Skip only trees that FINISHED. A non-empty .treefile proves nothing:
        # IQ-TREE writes it early and rewrites it in place as the search improves,
        # so a killed run leaves a complete-looking tree behind.
        if [[ -e "$done_marker" ]]; then
            exit 0
        fi
        # Runs from before the marker existed: recognise a finished one by its
        # own end-of-run output and give it a marker.
        if [[ -e "$output_prefix.ckp.gz" || -e "$output_prefix.log" ]]; then
            # IQ-TREE: finished only once it wrote its report and the final
            # "Date and Time:" line of its log. Otherwise rerunning with the same
            # prefix resumes from the checkpoint.
            if [[ -s "$output_prefix.iqtree" ]] && grep -q "^Date and Time:" "$output_prefix.log" 2>/dev/null; then
                touch "$done_marker"
                exit 0
            fi
        elif [[ -s "$output_file" && $(tail -c 2 "$output_file" | tr -d "[:space:]") == *";" ]]; then
            # FastTree prints the whole tree in one go when it finishes.
            touch "$done_marker"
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
            # Write to a temporary file: the redirect creates its target before
            # FastTree has written anything.
            if [[ $bmge_input_file_size -gt 1000000000 ]]; then
                FastTreeMP -fastest -log $fasttree_log_file $bmge_input_file > "$output_file.tmp" && mv "$output_file.tmp" "$output_file" && touch "$done_marker"
            else
                FastTreeMP -log $fasttree_log_file $bmge_input_file > "$output_file.tmp" && mv "$output_file.tmp" "$output_file" && touch "$done_marker"
            fi
        elif [[ $gene_tree_strategy == "iqtree" ]]; then
            unique_count=$(python {count_unique_sequences_py} "$bmge_input_file")
            echo "Unique sequences: $unique_count"
            if [[ "$unique_count" -le 4 ]]; then
                iqtree -st AA -s "$bmge_input_file" -keep-ident -nt AUTO -m LG+G -bb 1000 -nm 1000 -alrt 1000 -pre "$output_prefix" -safe -wbt && touch "$done_marker"
            else
                iqtree -st AA -s "$bmge_input_file" -nt AUTO --mrate E,I,R,I+R -bb 1000 -nm 1000 -alrt 1000 -pre "$output_prefix" -safe -wbt && touch "$done_marker"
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
    params:
        rusage = f'{benchmarks_dir}/9_gene_trees_validation.rusage',
    benchmark:
        f'{benchmarks_dir}/9_gene_trees_validation.txt'
    shell:
        """
        rm -f {params.rusage}
        {timed} {params.rusage} python {make_trees_binary} --tree-files {output_directory}/8_gene_trees >> {log} 2>&1
        """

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
        output_gene_tree_folder = f"{output_directory}/9_gene_trees_clean",
        rusage = f'{benchmarks_dir}/9_compress_gene_trees.rusage',
    benchmark:
        f'{benchmarks_dir}/9_compress_gene_trees.txt'
    shell:
        """
        rm -f {params.rusage}
        mkdir -p {params.output_gene_tree_folder}
        {timed} {params.rusage} bash -c '
        find {params.gene_tree_folder} -name "*.treefile" | sort > {params.output_gene_locations}
        while read path; do
            echo $(basename $path) >> {params.output_order}
            head -n 1 $path >> {params.output_trees}
        done < {params.output_gene_locations}
        '
        """