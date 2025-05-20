reformat_clusters = f'{snakemake_dir}/homology_detection/reformat_plm_clusters.py'

checkpoint mmseqs2_orthology_cluster:
    input:
        f'{output_directory}/1_proteomes.fasta'
    output:
        clusters=f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_cluster.tsv',
        rep_clusters=f"{output_directory}/2_shared_genes_detection/mmseqs2/homolog_rep_seq.fasta",
        done=touch(f'{done_dir}/2_shared_genes_detection/mmseqs2.done'),
    threads:
        4
    params:
        output_prefix = f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog',
        mmseqs2_dir = f'{output_directory}/2_shared_genes_detection/mmseqs2',
    resources:
        mem_mb =  lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/1_proteomes.fasta', 8, 8000),
        runtime = "2d",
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
        runtime = "2d",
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
        runtime = "2d",
    threads: 1,
    log:
        f'{log_dir}/2_shared_genes_detection/plm_cluster_convertalis.log'
    shell:
        """
        # Run foldseek convertalis
        foldseek convertalis {params.seq_db}/db {params.padded_seq_db}/db_pad {params.results_db}/result_db {params.output_tsv} >> {log}
        """

rule make_diamond_db:
    input:
        rep_clusters=f"{output_directory}/2_shared_genes_detection/mmseqs2/homolog_rep_seq.fasta",
        mmseqs2_done=f'{done_dir}/2_shared_genes_detection/mmseqs2.done',
    output:
        done=touch(f'{done_dir}/2_shared_genes_detection/make_diamond_db.done'),
    conda:
        "BrettDiamond"
    params:
        diamond_dir = f"{output_directory}/2_shared_genes_detection/diamond",
        diamond_db = f"{output_directory}/2_shared_genes_detection/diamond/diamond_db",
    threads: 1,
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_rep_seq.fasta', 2000, 16000),
        runtime = "2d",
    log:
        f'{log_dir}/2_shared_genes_detection/diamond/make_db.log'
    shell:
        """
        mkdir -p {params.diamond_dir}
        diamond makedb --in {input.rep_clusters} -d {params.diamond_db} >> {log}
        """

rule diamond_search:
    input:
        rep_clusters=f"{output_directory}/2_shared_genes_detection/mmseqs2/homolog_rep_seq.fasta",
        make_db_done = f"{done_dir}/2_shared_genes_detection/make_diamond_db.done",
    output:
        diamond_results = f"{output_directory}/2_shared_genes_detection/diamond/diamond_results.tsv",
        done=touch(f'{done_dir}/2_shared_genes_detection/diamond_search.done'),
    conda:
        "BrettDiamond"
    params:
        diamond_db = f"{output_directory}/2_shared_genes_detection/diamond/diamond_db.dmnd",
    threads: 4,
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_rep_seq.fasta', 2000, 16000),
        runtime = "2d",
    log:
        f'{log_dir}/2_shared_genes_detection/diamond/search.log'
    shell:
        """
        diamond blastp -d {params.diamond_db} -q {input.rep_clusters} -o {output.diamond_results} --outfmt 6 -p {threads} >> {log}
        """

rule reformat_clusters:
    input:
        plm_cluster_done_conversion = f"{done_dir}/2_shared_genes_detection/plm_cluster_conversion.done",
        diamond_search_done = f"{done_dir}/2_shared_genes_detection/diamond_search.done",
    output:
        done=touch(f'{done_dir}/2_shared_genes_detection/full_clustering.done'),
    conda:
        "pypy"
    params:
        starting_clusters = f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_cluster.tsv',
        plm_clusters = f'{output_directory}/2_shared_genes_detection/plm/plm_clusters_unformatted.tsv',
        diamond_results = f"{output_directory}/2_shared_genes_detection/diamond/diamond_results.tsv",
        output_csv = f'{output_directory}/2_shared_genes_detection/plm/filtered_plm_search.csv',
        output_clusters = f'{output_directory}/2_shared_genes_detection/full_homolog_clusters.tsv',
    threads: 1,
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/2_shared_genes_detection/plm/plm_clusters_unformatted.tsv', 10, 4000),
        runtime = "1d",
    log:
        f'{log_dir}/2_shared_genes_detection/cluster_reformat.log'
    shell:
        """
        python {reformat_clusters} --input {params.plm_clusters} --starting-clusters {params.starting_clusters} --output-clusters {params.output_clusters} --output-csv {params.output_csv} --blast {params.diamond_results} 
        """

rule symlink_plm:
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