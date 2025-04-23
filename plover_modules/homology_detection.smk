explode_clusters = f'{snakemake_dir}/homology_detection/explode_clusters.py'
reformat_clusters = f'{snakemake_dir}/homology_detection/reformat_plm_clusters.py'

checkpoint mmseqs2_orthology_cluster:
    input:
        f'{output_directory}/1_proteomes.fasta'
    output:
        clusters=f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_cluster.tsv',
        done=touch(f'{done_dir}/2_shared_genes_detection/mmseqs2.done'),
    threads:
        32
    params:
        output_prefix = f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog',
        mmseqs2_dir = f'{output_directory}/2_shared_genes_detection/mmseqs2',
    resources:
        mem_mb =  lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/1_proteomes.fasta', 8, 8000),
        runtime = "2d",
    conda:
        f"{snakemake_envs}/mmseqs2-v14.7e284.yml"
    log:
        f'{output_directory}/'+'logs/2_shared_genes_detection/mmseqs2.log'
    shell:
        """
        mkdir -p {params.mmseqs2_dir} 
        mmseqs easy-cluster --cluster-mode 1 -c 0.8 {input} {params.output_prefix} tmp --threads {threads} &> {log}
        """

def determine_if_fast_or_full_homology_detection(wildcards):
    if f"{homology_search}" == "fast":
        return f'{done_dir}/3_final_homolog_clusters_symlink_mmseqs2.done'
    else:
        return f'{done_dir}/3_final_homolog_clusters_symlink_plm.done'

rule symlink_mmseqs2:
    input:
        f'{output_directory}/done/2_shared_genes_detection/mmseqs2.done'
    output:
        done=touch(f'{done_dir}/3_final_homolog_clusters_symlink_mmseqs2.done'),
    params:
        orthology_source = f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_cluster.tsv',
        orthology_target = f'{output_directory}/3_final_homolog_clusters.tsv',
    shell:
        """
        ln -nsf {params.orthology_source} {params.orthology_target}
        exit 1
        """

rule explode_mmseqs2_seqs:
    input:
        proteome = f'{output_directory}/1_proteomes.fasta',
        mmseqs2_clusters = f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_cluster.tsv',
        mmseqs2_done = f'{done_dir}/2_shared_genes_detection/mmseqs2.done',
    output:
        clusters_dir = directory(f"{output_directory}/2_shared_genes_detection/plm/clusters"),
        consensus_file = f"{output_directory}/2_shared_genes_detection/plm/consensus.txt",
        clusters_done = touch(f"{done_dir}/2_shared_genes_detection/explode_mmseqs2_seqs.done"),
    log:
        f'{output_directory}/'+'logs/2_shared_genes_detection/explode_mmseqs2_seqs.log'
    resources:
        mem_mb =  lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/1_proteomes.fasta', 8, 8000),
    conda:
        f"pypy" 
    shell:
        """
        mkdir -p {output.clusters_dir}
        python {explode_clusters} --input-clusters {input.mmseqs2_clusters} --proteome {input.proteome} --output-clusters {output.clusters_dir} --output-consensus {output.consensus_file} --multi-copy {multi_copy_genes} &> {log}
        """

checkpoint make_homology_detection_chunks:
    input:
        clusters_dir = f'{output_directory}/2_shared_genes_detection/plm/clusters',
        clusters_done = f'{done_dir}/2_shared_genes_detection/explode_mmseqs2_seqs.done',
    output:
        homology_detection_chunks_folder = directory(f'{output_directory}/2_shared_genes_detection/plm/chunks'),
        homology_detection_chunks_done = touch(f'{done_dir}/2_shared_genes_detection/chunks.done'),
    conda:
        "pypy"
    threads: 1
    resources:
        mem_mb = 10000
    log:
        f'{log_dir}/2_shared_genes_detection/make_chunks.log'
    shell:
        """
        mkdir -p {output.homology_detection_chunks_folder}
        python {create_chunks} --input {input.clusters_dir} --output {output.homology_detection_chunks_folder} --max-chunks {max_chunks} --type homology_detection &> {log}
        """

def detect_mmseqs2_clusters(wildcards):
    checkpoint_output = checkpoints.make_homology_detection_chunks.get(**wildcards).output[0]
    homology_detection_chunks = expand(f"{done_dir}/2_shared_genes_detection/hmmemits/chunk_" + "{homology_detection_chunk}.done", homology_detection_chunk = glob_wildcards(os.path.join(checkpoint_output, f"chunk_"+"{homology_detection_chunk}.txt")).homology_detection_chunk)
    return [homology_detection_chunk for homology_detection_chunk in homology_detection_chunks]

rule homology_detection_alignment:
    input:
        homology_detection_chunk = f"{output_directory}/2_shared_genes_detection/plm/chunks/chunk_"+"{homology_detection_chunk}.txt"
    output:
        cluster_chunk_aln_done = touch(f"{done_dir}/2_shared_genes_detection/alignments/"+"chunk_{homology_detection_chunk}.done")
    threads: 2
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_chunk(wildcards, input, 5000, 4000, "homology_detection_chunk"),
        runtime = "2d",
    conda:
        f"{snakemake_envs}/famsa.yml"
    shell:
        """
        cat {input.homology_detection_chunk} | parallel -j1 '

        input_file={{}}

        # Strip extension and path
        basename_file_without_extension=$(basename "$input_file" | sed "s/\.[^.]*$//")

        # Get first few characters for subfolder structure
        folder1=${{basename_file_without_extension:0:2}}
        folder2=${{basename_file_without_extension:2:2}}

        # Determine output directories / subdirectories based on filenames.
        if [[ ${{#basename_file_without_extension}} -lt 2 ]]; then
            famsa_output_dir="{output_directory}/2_shared_genes_detection/plm/alignments"
        elif [[ ${{#basename_file_without_extension}} -lt 4 ]]; then
            famsa_output_dir="{output_directory}/2_shared_genes_detection/plm/alignments/$folder1"
        else
            famsa_output_dir="{output_directory}/2_shared_genes_detection/plm/alignments/$folder1/$folder2"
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

rule homology_detection_hmmbuild:
    input:
        homology_detection_chunk = f"{output_directory}/2_shared_genes_detection/plm/chunks/chunk_"+"{homology_detection_chunk}.txt",
        cluster_chunk_aln_done = f"{done_dir}/2_shared_genes_detection/alignments/"+"chunk_{homology_detection_chunk}.done",
    output:
        cluster_chunk_hmmbuild_done = touch(f"{done_dir}/2_shared_genes_detection/hmms/"+"chunk_{homology_detection_chunk}.done")
    threads: 1
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_chunk(wildcards, input, 5000, 12000, "homology_detection_chunk"),
        runtime = "2d",
    conda:
        f"bretthmmer"
    shell:
        """
        cat {input.homology_detection_chunk} | parallel -j1 '

        input_file={{}}

        # Strip extension and path
        basename_file_without_extension=$(basename "$input_file" | sed "s/\.[^.]*$//")

        # Get first few characters for subfolder structure
        folder1=${{basename_file_without_extension:0:2}}
        folder2=${{basename_file_without_extension:2:2}}

        # Determine output directories / subdirectories based on filenames.
        if [[ ${{#basename_file_without_extension}} -lt 2 ]]; then
            hmmbuild_output_dir="{output_directory}/2_shared_genes_detection/plm/hmms"
            famsa_input_dir="{output_directory}/2_shared_genes_detection/plm/alignments"
        elif [[ ${{#basename_file_without_extension}} -lt 4 ]]; then
            hmmbuild_output_dir="{output_directory}/2_shared_genes_detection/plm/hmms/$folder1"
            famsa_input_dir="{output_directory}/2_shared_genes_detection/plm/alignments/$folder1"
        else
            hmmbuild_output_dir="{output_directory}/2_shared_genes_detection/plm/hmms/$folder1/$folder2"
            famsa_input_dir="{output_directory}/2_shared_genes_detection/plm/alignments/$folder1/$folder2"
        fi

        # Make the subdirectories if necessary
        mkdir -p "$hmmbuild_output_dir"

        output_file="$hmmbuild_output_dir/${{basename_file_without_extension}}.hmm"
        famsa_input_file="$famsa_input_dir/${{basename_file_without_extension}}.aln"

        # Skip if output file already exists
        if [[ -s "$output_file" ]]; then
            exit 0
        fi

        # Run hmmbuild
        hmmbuild --amino $output_file $famsa_input_file
        '
        """

rule homology_detection_hmmemit:
    input:
        homology_detection_chunk = f"{output_directory}/2_shared_genes_detection/plm/chunks/chunk_"+"{homology_detection_chunk}.txt",
        cluster_chunk_hmmbuild_done = f"{done_dir}/2_shared_genes_detection/hmms/"+"chunk_{homology_detection_chunk}.done",
    output:
        cluster_chunk_hmmemit_done = touch(f"{done_dir}/2_shared_genes_detection/hmmemits/"+"chunk_{homology_detection_chunk}.done")
    threads: 1
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_chunk(wildcards, input, 5000, 12000, "homology_detection_chunk"),
        runtime = "2d",
    conda:
        f"bretthmmer"
    shell:
        """
        cat {input.homology_detection_chunk} | parallel -j1 '

        input_file={{}}

        # Strip extension and path
        basename_file_without_extension=$(basename "$input_file" | sed "s/\.[^.]*$//")

        # Get first few characters for subfolder structure
        folder1=${{basename_file_without_extension:0:2}}
        folder2=${{basename_file_without_extension:2:2}}

        # Determine output directories / subdirectories based on filenames.
        if [[ ${{#basename_file_without_extension}} -lt 2 ]]; then
            hmmemit_output_dir="{output_directory}/2_shared_genes_detection/plm/consensus_seqs"
            hmmbuild_input_dir="{output_directory}/2_shared_genes_detection/plm/hmms"
        elif [[ ${{#basename_file_without_extension}} -lt 4 ]]; then
            hmmemit_output_dir="{output_directory}/2_shared_genes_detection/plm/consensus_seqs/$folder1"
            hmmbuild_input_dir="{output_directory}/2_shared_genes_detection/plm/hmms/$folder1"
        else
            hmmemit_output_dir="{output_directory}/2_shared_genes_detection/plm/consensus_seqs/$folder1/$folder2"
            hmmbuild_input_dir="{output_directory}/2_shared_genes_detection/plm/hmms/$folder1/$folder2"
        fi

        # Make the subdirectories if necessary
        mkdir -p "$hmmemit_output_dir"

        output_file="$hmmemit_output_dir/${{basename_file_without_extension}}.consensus"
        hmmbuild_input_file="$hmmbuild_input_dir/${{basename_file_without_extension}}.hmm"

        # Skip if output file already exists
        if [[ -s "$output_file" ]]; then
            exit 0
        fi

        # Run hmmbuild
        hmmemit -c $hmmbuild_input_file > $output_file
        '
        """

rule intermediary_check_refined:
    input:
        detect_mmseqs2_clusters
    output:
        touch(f"{done_dir}/2_shared_genes_detection/all_conseus_seqs_emitted.done")

rule combine_consensus_refined:
    input:
        ancient(f"{done_dir}/2_shared_genes_detection/all_conseus_seqs_emitted.done")
    output:
        done = touch(f"{done_dir}/2_shared_genes_detection/all_consensus_seqs_combined.done")
    conda:
        "bretthmmer"
    params:
        consensus_folder = f"{output_directory}/2_shared_genes_detection/plm/consensus_seqs",
        true_consensus = f"{output_directory}/2_shared_genes_detection/plm/consensus.txt",
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/1_proteomes.fasta', 8, 8000),
    shell:
        """
        find {params.consensus_folder} -type f -print0 -name "*.consensus" | xargs -0 cat >> {params.true_consensus}
        """

rule plm_cluster:
    input:
        consensus_seqs_combined = f"{done_dir}/2_shared_genes_detection/all_consensus_seqs_combined.done",
    output:
        plm_cluster_done = touch(f"{done_dir}/2_shared_genes_detection/plm_cluster.done"),
    conda:
        "foldseek"
    params:
        plm_dir = f"{output_directory}/2_shared_genes_detection/plm/plm_cluster",
        prostt5_dir = f"{output_directory}/2_shared_genes_detection/plm/plm_cluster/prostt5",
        seq_db = f"{output_directory}/2_shared_genes_detection/plm/plm_cluster/db",
        padded_seq_db = f"{output_directory}/2_shared_genes_detection/plm/plm_cluster/db_pad",
        results_db = f"{output_directory}/2_shared_genes_detection/plm/plm_cluster/results_db",
        output_tsv = f"{output_directory}/2_shared_genes_detection/plm/plm_cluster/plm_clusters.tsv",
        consensus_file = f"{output_directory}/2_shared_genes_detection/plm/consensus.txt",
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/2_shared_genes_detection/plm/consensus.txt', 10000, 16000),
        gpus = lambda wildcards, input: get_gpu_count(wildcards, input, use_gpus),
    threads: 1,
    log:
        f'{output_directory}/'+'logs/2_shared_genes_detection/plm_cluster.log'
    shell:
        """
        # Make folders
        rm -rf {params.plm_dir}
        mkdir -p {params.plm_dir}
        mkdir -p {params.prostt5_dir}
        mkdir -p {params.seq_db}
        mkdir -p {params.padded_seq_db}
        mkdir -p {params.results_db}

        # Download ProstT5
        foldseek databases ProstT5 weights {params.prostt5_dir} &> {log}
        echo 'ProstT5 downloaded' >> {log}

        # Create sequence database
        if [[ {use_gpus} == "true" ]]; then
            foldseek createdb {params.consensus_file} {params.seq_db}/db --prostt5-model weights --gpu {resources.gpus} >> {log}
        else
            foldseek createdb {params.consensus_file} {params.seq_db}/db --prostt5-model weights >> {log}
        fi
        echo 'Database created' >> {log}

        # Create padded sequence database
        foldseek makepaddedseqdb {params.seq_db}/db {params.padded_seq_db}/db_pad >> {log}
        echo 'Padded database created' >> {log}

        # Run foldseek search
        if [[ {use_gpus} == "true" ]]; then
            foldseek search {params.seq_db}/db {params.padded_seq_db}/db_pad {params.results_db}/result_db tmp --gpu {resources.gpus} >> {log}
        else
            foldseek search {params.seq_db}/db {params.padded_seq_db}/db_pad {params.results_db}/result_db tmp >> {log}
        fi
        echo 'Search done' >> {log}

        # Run foldseek convertalis
        foldseek convertalis {params.seq_db}/db {params.padded_seq_db}/db_pad {params.results_db}/result_db {params.output_tsv} >> {log}
        """

rule reformat_plm_clusters:
    input:
        f'{done_dir}/2_shared_genes_detection/plm_cluster.done'
    output:
        done=touch(f'{done_dir}/2_shared_genes_detection/plm_cluster_reformat.done'),
    conda:
        "pypy"
    params:
        starting_clusters = f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_cluster.tsv',
        plm_clusters = f'{output_directory}/2_shared_genes_detection/plm/plm_cluster/plm_clusters.tsv',
        output_csv = f'{output_directory}/2_shared_genes_detection/plm/filtered_plm_search.csv',
        output_clusters = f'{output_directory}/2_shared_genes_detection/plm/plm_homolog_clusters.tsv',
    threads: 1,
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/2_shared_genes_detection/plm/plm_cluster/plm_clusters.tsv', 160, 4000),
    shell:
        """
        python {reformat_clusters} --input {params.plm_clusters} --starting-clusters {params.starting_clusters} --output-clusters {params.output_clusters} --output-csv {params.output_csv}
        """

rule symlink_plm:
    input:
        f'{done_dir}/2_shared_genes_detection/plm_cluster_reformat.done'
    output:
        done=touch(f'{done_dir}/3_final_homolog_clusters_symlink_plm.done'),
    params:
        orthology_source = f'{output_directory}/2_shared_genes_detection/plm/plm_homolog_clusters.tsv',
        orthology_target = f'{output_directory}/3_final_homolog_clusters.tsv',
    shell:
        """
        ln -nsf {params.orthology_source} {params.orthology_target}
        """

rule homology_detection_finished:
    input:
        determine_if_fast_or_full_homology_detection
    output:
        touch(f'{done_dir}/3_final_homolog_clusters.done')