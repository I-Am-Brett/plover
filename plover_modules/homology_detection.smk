reformat_clusters = f'{snakemake_dir}/homology_detection/reformat_plm_clusters.py'

checkpoint mmseqs2_orthology_cluster:
    input:
        f'{output_directory}/1_proteomes.fasta'
    output:
        clusters=f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_cluster.tsv',
        rep_clusters=f"{output_directory}/2_shared_genes_detection/mmseqs2/homolog_rep_seq.fasta",
        done=touch(f'{done_dir}/2_shared_genes_detection/mmseqs2.done'),
    threads:
        8
    params:
        output_prefix = f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog',
        mmseqs2_dir = f'{output_directory}/2_shared_genes_detection/mmseqs2',
    resources:
        mem_mb =  lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/1_proteomes.fasta', 20, 8000),
        runtime = "48h",
    conda:
        f"{snakemake_envs}/mmseqs2-v14.7e284.yml"
    log:
        f'{log_dir}/2_shared_genes_detection/mmseqs2.log'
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
        f'{done_dir}/2_shared_genes_detection/mmseqs2.done'
    output:
        done=touch(f'{done_dir}/3_final_homolog_clusters_symlink_mmseqs2.done'),
    params:
        orthology_source = f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_cluster.tsv',
        orthology_target = f'{output_directory}/3_final_homolog_clusters.tsv',
    shell:
        """
        ln -nsf {params.orthology_source} {params.orthology_target}
        """

rule plm_cluster_create_db:
    input:
        rep_clusters=f"{output_directory}/2_shared_genes_detection/mmseqs2/homolog_rep_seq.fasta",
        mmseqs2_done=f'{done_dir}/2_shared_genes_detection/mmseqs2.done',
        prostt5_present=f'{external_tools}/done/prostt5.done'
    output:
        plm_cluster_create_db_done = touch(f"{done_dir}/2_shared_genes_detection/plm_cluster_create_db.done"),
    conda:
        "foldseek"
    params:
        plm_dir = f"{output_directory}/2_shared_genes_detection/plm",
        seq_db = f"{output_directory}/2_shared_genes_detection/plm/db",
        prostt5_path = f"{external_tools}/prostt5/weights",
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_rep_seq.fasta', 3000, 16000),
        gpus = lambda wildcards, input: get_gpu_count(wildcards, input, use_gpus),
        runtime = "2d",
    threads: 1,
    log:
        f'{log_dir}/2_shared_genes_detection/plm_cluster_createdb.log'
    shell:
        """
        # Make folders
        rm -rf {params.plm_dir}
        mkdir -p {params.seq_db}

        # Create sequence database
        if [[ {use_gpus} == "True" ]]; then
            foldseek createdb {input.rep_clusters} {params.seq_db}/db --prostt5-model {params.prostt5_path} --gpu 1 >> {log}
        else
            foldseek createdb {input.rep_clusters} {params.seq_db}/db --prostt5-model {params.prostt5_path} >> {log}
        fi
        echo 'Database created' >> {log}
        """

rule plm_cluster_create_padded_db:
    input:
        plm_cluster_create_db_done = f"{done_dir}/2_shared_genes_detection/plm_cluster_create_db.done",
    output:
        plm_cluster_create_padded_db_done = touch(f"{done_dir}/2_shared_genes_detection/plm_cluster_create_padded_db.done"),
    conda:
        "foldseek"
    params:
        plm_dir = f"{output_directory}/2_shared_genes_detection/plm",
        seq_db = f"{output_directory}/2_shared_genes_detection/plm/db",
        padded_seq_db = f"{output_directory}/2_shared_genes_detection/plm/db_pad",
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_rep_seq.fasta', 3000, 16000),
        runtime = "5h",
    threads: 1,
    log:
        f'{log_dir}/2_shared_genes_detection/plm_cluster_padded_db.log'
    shell:
        """
        # Make folders
        mkdir -p {params.padded_seq_db}

        # Create padded sequence database
        foldseek makepaddedseqdb {params.seq_db}/db {params.padded_seq_db}/db_pad >> {log}
        echo 'Padded database created' >> {log}
        """

rule plm_cluster_search:
    input:
        plm_cluster_create_padded_db_done = f"{done_dir}/2_shared_genes_detection/plm_cluster_create_padded_db.done",
    output:
        plm_cluster_foldseek_done = touch(f"{done_dir}/2_shared_genes_detection/plm_cluster_foldseek.done"),
    conda:
        "foldseek"
    params:
        plm_dir = f"{output_directory}/2_shared_genes_detection/plm",
        seq_db = f"{output_directory}/2_shared_genes_detection/plm/db",
        padded_seq_db = f"{output_directory}/2_shared_genes_detection/plm/db_pad",
        results_db = f"{output_directory}/2_shared_genes_detection/plm/results_db",
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_rep_seq.fasta', 3000, 16000),
        gpus = lambda wildcards, input: get_gpu_count(wildcards, input, use_gpus),
        runtime = "2d",
    threads: 1,
    log:
        f'{log_dir}/2_shared_genes_detection/plm_cluster_search.log'
    shell:
        """
        # Make folders
        mkdir -p {params.results_db}

        # Run foldseek search
        if [[ {use_gpus} == "True" ]]; then
            foldseek search {params.seq_db}/db {params.padded_seq_db}/db_pad {params.results_db}/result_db tmp --gpu {resources.gpus} >> {log}
        else
            foldseek search {params.seq_db}/db {params.padded_seq_db}/db_pad {params.results_db}/result_db tmp >> {log}
        fi
        echo 'Search done' >> {log}
        """

rule plm_cluster_conversion:
    input:
        plm_cluster_foldseek_done = f"{done_dir}/2_shared_genes_detection/plm_cluster_foldseek.done",
    output:
        plm_cluster_done_conversion = touch(f"{done_dir}/2_shared_genes_detection/plm_cluster_conversion.done"),
    conda:
        "foldseek"
    params:
        seq_db = f"{output_directory}/2_shared_genes_detection/plm/db",
        padded_seq_db = f"{output_directory}/2_shared_genes_detection/plm/db_pad",
        results_db = f"{output_directory}/2_shared_genes_detection/plm/results_db",
        output_tsv = f"{output_directory}/2_shared_genes_detection/plm/plm_clusters_unformatted.tsv",
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_rep_seq.fasta', 3000, 16000),
        runtime = "1d",
    threads: 1,
    log:
        f'{log_dir}/2_shared_genes_detection/plm_cluster_convertalis.log'
    shell:
        """
        # Run foldseek convertalis
        foldseek convertalis {params.seq_db}/db {params.padded_seq_db}/db_pad {params.results_db}/result_db {params.output_tsv} >> {log}
        """

checkpoint prepare_hmm_folders:
    input:
        plm_cluster_done_conversion = f"{done_dir}/2_shared_genes_detection/plm_cluster_conversion.done",
    output:
        output_folders = directory(f'{output_directory}/2_shared_genes_detection/hmms/'),
    conda:
        "pypy"
    params:
        starting_clusters = f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_cluster.tsv',
        plm_clusters = f'{output_directory}/2_shared_genes_detection/plm/plm_clusters_unformatted.tsv',
        output_csv = f'{output_directory}/2_shared_genes_detection/plm/filtered_plm_search.csv',
        species = f'{output_directory}/nucleotide_list.txt',
        analysis_type = "evaluate_plm",
        proteome = f'{output_directory}/1_proteomes.fasta',
    threads: 1,
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/2_shared_genes_detection/plm/plm_clusters_unformatted.tsv', 10, 4000),
        runtime = "2h",
    log:
        f'{log_dir}/2_shared_genes_detection/hmms/prepare_hmm_folders.log'
    shell:
        """
        python {reformat_clusters} --input {params.plm_clusters} --species {params.species} --starting-clusters {params.starting_clusters} --output-dir {output.output_folders} --output-csv {params.output_csv} --analysis-type {params.analysis_type} --proteome {params.proteome} &> {log}
        """

def hmm_folder_def(wildcards):
    checkpoint_output = checkpoints.prepare_hmm_folders.get(**wildcards).output[0]
    hmm_folders = expand(f'{done_dir}/2_shared_genes_detection/hmms/'+'{hmm_folder}/hmmsearch.done', hmm_folder = glob_wildcards(os.path.join(checkpoint_output, "{hmm_folder}", "unaligned")).hmm_folder)
    return [hmm_folder for hmm_folder in hmm_folders]

checkpoint evaluate_hmms_to_make:
    input:
        done1 = f"{done_dir}/2_shared_genes_detection/mmseqs2.done",
        folder = f"{output_directory}/2_shared_genes_detection/hmms/"+"{hmm_folder}",
    output:
        hmm_evaluation_folder = directory(f"{output_directory}/2_shared_genes_detection/hmms/"+"{hmm_folder}/chunks"),
    conda:
        "pypy"
    threads: 1
    resources:
        mem_mb = 10000,
        runtime = "1h",
    log:
        f"{log_dir}/2_shared_genes_detection/hmms/evaluate_hmms/"+"{hmm_folder}.log"
    params:
        unaligned_folder = f"{output_directory}/2_shared_genes_detection/hmms/"+"{hmm_folder}/unaligned",
        chunk_type = "homology_detection",
    shell:
        """
        mkdir -p {output.hmm_evaluation_folder}
        python {create_chunks} --input {params.unaligned_folder} --output {output.hmm_evaluation_folder} --max-chunks {max_chunks} --type {params.chunk_type} &> {log}
        """

def hmm_group_def(wildcards):
    checkpoint_output = checkpoints.evaluate_hmms_to_make.get(**wildcards).output[0]
    hmm_groups = expand(f'{done_dir}/2_shared_genes_detection/hmms/'+'{hmm_folder}/hmmbuild/{hmm_group}.done', hmm_group = glob_wildcards(os.path.join(checkpoint_output, "{hmm_group}.txt")).hmm_group, hmm_folder = wildcards.hmm_folder)
    return [hmm_group for hmm_group in hmm_groups]

rule align_for_hmms:
    input:
        chunk_list = f"{output_directory}/2_shared_genes_detection/hmms/"+"{hmm_folder}/chunks/{hmm_group}.txt",
    output:
        done = touch(f'{done_dir}/2_shared_genes_detection/hmms/'+'{hmm_folder}/align/{hmm_group}.done'),
    conda:
        "famsa"
    threads: 2
    params:
        align_output = f"{output_directory}/2_shared_genes_detection/hmms/"+"{hmm_folder}/align",
    shell:
        """
        mkdir -p {params.align_output}
        cat {input.chunk_list} | parallel -j1 '

        basename_file_without_extension=$(basename "{{}}" | sed "s/\.[^.]*$//")
        output_file="{params.align_output}/${{basename_file_without_extension}}.aln"

        # Skip if output file already exists
        if [[ -s "$output_file" ]]; then
            exit 0
        fi

        echo "Aligning {{}} to $output_file"
        famsa -t {threads} {{}} $output_file

        '
        """

rule hmmbuild:
    input:
        chunk_list = f"{output_directory}/2_shared_genes_detection/hmms/"+"{hmm_folder}/chunks/"+"{hmm_group}.txt",
        done1 = f'{done_dir}/2_shared_genes_detection/hmms/'+'{hmm_folder}/align/{hmm_group}.done',
    output:
        done = touch(f"{done_dir}/2_shared_genes_detection/hmms/"+"{hmm_folder}/hmmbuild/"+"{hmm_group}.done"),
    conda:
        "hhsuite"
    threads: 2
    params:
        hmmbuild_output = f"{output_directory}/2_shared_genes_detection/hmms/"+"{hmm_folder}/hmmbuild",
        align_folder = f"{output_directory}/2_shared_genes_detection/hmms/"+"{hmm_folder}/align",
    shell:
        """
        mkdir -p {params.hmmbuild_output}
        cat {input.chunk_list} | parallel -j1 '

        basename_file_without_extension=$(basename "{{}}" | sed "s/\.[^.]*$//")
        input_file="{params.align_folder}/${{basename_file_without_extension}}.aln"
        output_file="{params.hmmbuild_output}/${{basename_file_without_extension}}.hmm"

        # Skip if output file already exists
        if [[ -s "$output_file" ]]; then
            exit 0
        fi

        echo "Aligning {{}} to $output_file"
        hmmbuild --cpu {threads} $output_file $input_file

        '
        """

rule finish_hmmbuild:
    input:
        hmm_group_def,
    output:
        done = touch(f"{done_dir}/2_shared_genes_detection/hmms/"+"{hmm_folder}/hmmbuild.done"),
    
rule concatenate_hmms:
    input:
        f"{done_dir}/2_shared_genes_detection/hmms/"+"{hmm_folder}/hmmbuild.done"
    output:
        concatenated_hmm_file = f"{output_directory}/2_shared_genes_detection/hmms/"+"{hmm_folder}/concatenated.txt",
        done = touch(f"{done_dir}/2_shared_genes_detection/hmms/"+"{hmm_folder}/concatenated.done"),
    params:
        hmms = f"{output_directory}/2_shared_genes_detection/hmms/"+"{hmm_folder}/hmmbuild/",
    shell:
        """
        find {params.hmms} -name "*.hmm" -type f -print0 | xargs -0 cat >> {output.concatenated_hmm_file}
        """

rule hmmemit:
    input:
        concatenated_hmm_file = f"{output_directory}/2_shared_genes_detection/hmms/"+"{hmm_folder}/concatenated.txt",
        done = f"{done_dir}/2_shared_genes_detection/hmms/"+"{hmm_folder}/concatenated.done",
    output:
        emitted_hmm_file = f"{output_directory}/2_shared_genes_detection/hmms/"+"{hmm_folder}/"+"emitted.txt",
        done = touch(f"{done_dir}/2_shared_genes_detection/hmms/"+"{hmm_folder}/hmmemit.done"),
    conda:
        "hhsuite"
    shell:
        """
        hmmemit -C {input.concatenated_hmm_file} > {output.emitted_hmm_file}
        """

rule hmmsearch:
    input:
        emitted_hmm_file = f"{output_directory}/2_shared_genes_detection/hmms/"+"{hmm_folder}/"+"emitted.txt",
        concatenated_hmm_file = f"{output_directory}/2_shared_genes_detection/hmms/"+"{hmm_folder}/concatenated.txt",
        done = f"{done_dir}/2_shared_genes_detection/hmms/"+"{hmm_folder}/hmmemit.done",
    output:
        hmmsearch_results = f"{output_directory}/2_shared_genes_detection/hmms/"+"{hmm_folder}/"+"hmmsearch.txt",
        done = touch(f"{done_dir}/2_shared_genes_detection/hmms/"+"{hmm_folder}/"+"hmmsearch.done"),
    conda:
        "hhsuite"
    resources:
        mem_mb = 32000,
    threads: 2
    shell:
        """
        hmmsearch --cpu {threads} --tblout {output.hmmsearch_results} {input.concatenated_hmm_file} {input.emitted_hmm_file}
        """

rule reformat_clusters:
    input:
        hmm_folder_def
    output:
        done=touch(f'{done_dir}/2_shared_genes_detection/full_clustering.done'),
    conda:
        "pypy"
    params:
        starting_clusters = f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_cluster.tsv',
        hmms_dir = f"{output_directory}/2_shared_genes_detection/hmms/",
        output_clusters = f'{output_directory}/2_shared_genes_detection/full_homolog_clusters.tsv',
        output_csv = f'{output_directory}/2_shared_genes_detection/hmms/total_hmmsearch.csv',
        analysis_type = "evaluate_hmms",
    threads: 1,
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/2_shared_genes_detection/plm/plm_clusters_unformatted.tsv', 10, 4000),
        runtime = "2h",
    log:
        f'{log_dir}/2_shared_genes_detection/cluster_reformat.log'
    shell:
        """
        python {reformat_clusters} --starting-clusters {params.starting_clusters} --output-clusters {params.output_clusters} --output-dir {params.hmms_dir} --output-csv {params.output_csv} --analysis-type {params.analysis_type} &> {log}
        """

rule symlink_full:
    input:
        f'{done_dir}/2_shared_genes_detection/full_clustering.done'
    output:
        done=touch(f'{done_dir}/3_final_homolog_clusters_symlink_plm.done'),
    params:
        orthology_source = f'{output_directory}/2_shared_genes_detection/full_homolog_clusters.tsv',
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