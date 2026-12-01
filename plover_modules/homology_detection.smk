reformat_clusters = f'{snakemake_dir}/homology_detection/reformat_plm_clusters.py'
extract_mmseqs2_cluster = f'{snakemake_dir}/homology_detection/extract_mmseqs2_cluster.py'

# A plain rule, not a checkpoint: nothing reads checkpoints.mmseqs2_orthology_cluster, and a
# checkpoint anywhere in the DAG makes Snakemake refuse --immediate-submit.
rule mmseqs2_orthology_cluster:
    input:
        f'{output_directory}/1_proteomes.fasta'
    output:
        clusters=f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_cluster.tsv',
        rep_clusters=f"{output_directory}/2_shared_genes_detection/mmseqs2/homolog_rep_seq.fasta",
        done=touch(f'{done_dir}/2_shared_genes_detection/mmseqs2.done'),
    threads:
        min(8, max_cpus)
    params:
        output_prefix = f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog',
        mmseqs2_dir = f'{output_directory}/2_shared_genes_detection/mmseqs2',
        rusage = f'{benchmarks_dir}/2_homology_detection/mmseqs2_orthology_cluster.rusage',
    resources:
        mem_mb =  lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/1_proteomes.fasta', 20, 8000),
        runtime = 480,
    conda:
        f"{snakemake_envs}/mmseqs2-v14.7e284.yml"
    log:
        f'{log_dir}/2_shared_genes_detection/mmseqs2.log'
    benchmark:
        f'{benchmarks_dir}/2_homology_detection/mmseqs2_orthology_cluster.txt'
    shell:
        """
        rm -f {params.rusage}
        mkdir -p {params.mmseqs2_dir}
        # Temp files go inside this run's output, not the node's /tmp: on this cluster /tmp is a
        # shared network mount, and MMseqs2 workflows resume from temp files they find there.
        rm -rf {params.mmseqs2_dir}/tmp
        {timed} {params.rusage} mmseqs easy-cluster --cluster-mode 1 -c 0.8 {input} {params.output_prefix} {params.mmseqs2_dir}/tmp --threads {threads} &> {log}
        rm -rf {params.mmseqs2_dir}/tmp
        """

def determine_source_cluster_done(wildcards):
    if f"{homology_search}" == "fast":
        return f'{done_dir}/2_shared_genes_detection/mmseqs2.done'
    else:
        return f'{done_dir}/2_shared_genes_detection/full_clustering.done'

def determine_source_cluster_path(wildcards):
    if f"{homology_search}" == "fast":
        return f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_cluster.tsv'
    else:
        return f'{output_directory}/2_shared_genes_detection/full_homolog_clusters.tsv'

def determine_homology_detection_target(wildcards):
    if f"{homology_search}" == "fast":
        return f'{done_dir}/3_final_homolog_clusters_symlink_mmseqs2.done'
    else:
        return f'{done_dir}/3_final_homolog_clusters_symlink_plm.done'

rule symlink_mmseqs2:
    input:
        f'{done_dir}/2_shared_genes_detection/mmseqs2.done'
    output:
        done=touch(f'{done_dir}/3_final_homolog_clusters_symlink_mmseqs2.done'),
        orthology_target = f'{output_directory}/3_final_homolog_clusters.tsv',
    params:
        orthology_source = f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_cluster.tsv',
        orthology_target = f'{output_directory}/3_final_homolog_clusters.tsv',
    resources:
        runtime = 60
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
        f"{snakemake_envs}/foldseek.yml"
    params:
        plm_dir = f"{output_directory}/2_shared_genes_detection/plm",
        seq_db = f"{output_directory}/2_shared_genes_detection/plm/db",
        prostt5_path = f"{external_tools}/prostt5/weights",
        rusage = f'{benchmarks_dir}/2_homology_detection/plm_cluster_create_db.rusage',
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_rep_seq.fasta', 100, 16000),
        gpu = lambda wildcards, input: get_gpu_count(wildcards, input, use_gpus),
        gpus = lambda wildcards, input: get_gpu_count(wildcards, input, use_gpus),  # what snakemake_mqsub reads
        runtime = 2880,
    threads: min(2, max_cpus),
    log:
        f'{log_dir}/2_shared_genes_detection/plm_cluster_createdb.log'
    benchmark: 
        f'{benchmarks_dir}/2_homology_detection/plm_cluster_create_db.txt'
    shell:
        """
        rm -f {params.rusage}
        # Make folders
        rm -rf {params.plm_dir}
        mkdir -p {params.seq_db}

        # Create sequence database
        if [[ {use_gpus} == "True" ]]; then
            {timed} {params.rusage} foldseek createdb {input.rep_clusters} {params.seq_db}/db --prostt5-model {params.prostt5_path} --gpu 1 --threads {threads} >> {log}
        else
            {timed} {params.rusage} foldseek createdb {input.rep_clusters} {params.seq_db}/db --prostt5-model {params.prostt5_path} --threads {threads} >> {log}
        fi
        echo 'Database created' >> {log}
        """

rule plm_cluster_create_padded_db:
    input:
        plm_cluster_create_db_done = f"{done_dir}/2_shared_genes_detection/plm_cluster_create_db.done",
    output:
        plm_cluster_create_padded_db_done = touch(f"{done_dir}/2_shared_genes_detection/plm_cluster_create_padded_db.done"),
    conda:
        f"{snakemake_envs}/foldseek.yml"
    params:
        plm_dir = f"{output_directory}/2_shared_genes_detection/plm",
        seq_db = f"{output_directory}/2_shared_genes_detection/plm/db",
        padded_seq_db = f"{output_directory}/2_shared_genes_detection/plm/db_pad",
        rusage = f'{benchmarks_dir}/2_homology_detection/plm_cluster_create_padded_db.rusage',
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_rep_seq.fasta', 3000, 16000),
        runtime = 300,
        gpu = 1 if use_gpus else 0,
        gpus = 1 if use_gpus else 0,  # what snakemake_mqsub reads
    threads: 1,
    log:
        f'{log_dir}/2_shared_genes_detection/plm_cluster_padded_db.log'
    benchmark:
        f'{benchmarks_dir}/2_homology_detection/plm_cluster_create_padded_db.txt'
    shell:
        """
        rm -f {params.rusage}
        # Make folders
        mkdir -p {params.padded_seq_db}

        # Create padded sequence database
        {timed} {params.rusage} foldseek makepaddedseqdb {params.seq_db}/db {params.padded_seq_db}/db_pad --threads {threads} >> {log}
        echo 'Padded database created' >> {log}
        """

rule plm_cluster_search:
    input:
        plm_cluster_create_padded_db_done = f"{done_dir}/2_shared_genes_detection/plm_cluster_create_padded_db.done",
    output:
        plm_cluster_foldseek_done = touch(f"{done_dir}/2_shared_genes_detection/plm_cluster_foldseek.done"),
    conda:
        f"{snakemake_envs}/foldseek.yml"
    params:
        plm_dir = f"{output_directory}/2_shared_genes_detection/plm",
        seq_db = f"{output_directory}/2_shared_genes_detection/plm/db",
        padded_seq_db = f"{output_directory}/2_shared_genes_detection/plm/db_pad",
        results_db = f"{output_directory}/2_shared_genes_detection/plm/results_db",
        tmp_dir = f"{output_directory}/2_shared_genes_detection/plm/tmp",
        rusage = f'{benchmarks_dir}/2_homology_detection/plm_cluster_search.rusage',
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_rep_seq.fasta', 3000, 16000),
        gpu = lambda wildcards, input: get_gpu_count(wildcards, input, use_gpus),
        gpus = lambda wildcards, input: get_gpu_count(wildcards, input, use_gpus),  # what snakemake_mqsub reads
        runtime = 2880,
    threads: 1,
    log:
        f'{log_dir}/2_shared_genes_detection/plm_cluster_search.log'
    benchmark:
        f'{benchmarks_dir}/2_homology_detection/plm_cluster_search.txt'
    shell:
        """
        rm -f {params.rusage}
        # Make folders
        mkdir -p {params.results_db}

        # Temp files go inside this run's output. The old fixed /tmp/prostt5_foldseek was shared
        # by every run on the cluster (/tmp is a network mount here), foldseek keeps its temp
        # files after a search, and it skips steps whose temp output already exists.
        rm -rf {params.tmp_dir}

        # Run foldseek search
        if [[ {use_gpus} == "True" ]]; then
            {timed} {params.rusage} foldseek search {params.seq_db}/db {params.padded_seq_db}/db_pad {params.results_db}/result_db {params.tmp_dir} --gpu {resources.gpu} --threads {threads} >> {log}
        else
            {timed} {params.rusage} foldseek search {params.seq_db}/db {params.padded_seq_db}/db_pad {params.results_db}/result_db {params.tmp_dir} --threads {threads} >> {log}
        fi
        rm -rf {params.tmp_dir}
        echo 'Search done' >> {log}
        """

rule plm_cluster_conversion:
    input:
        plm_cluster_foldseek_done = f"{done_dir}/2_shared_genes_detection/plm_cluster_foldseek.done",
    output:
        plm_cluster_done_conversion = touch(f"{done_dir}/2_shared_genes_detection/plm_cluster_conversion.done"),
    conda:
        f"{snakemake_envs}/foldseek.yml"
    params:
        seq_db = f"{output_directory}/2_shared_genes_detection/plm/db",
        padded_seq_db = f"{output_directory}/2_shared_genes_detection/plm/db_pad",
        results_db = f"{output_directory}/2_shared_genes_detection/plm/results_db",
        output_tsv = f"{output_directory}/2_shared_genes_detection/plm/plm_clusters_unformatted.tsv",
        rusage = f'{benchmarks_dir}/2_homology_detection/plm_cluster_conversion.rusage',
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_rep_seq.fasta', 3000, 16000),
        runtime = 180,
        gpu = 1 if use_gpus else 0,
        gpus = 1 if use_gpus else 0,  # what snakemake_mqsub reads
    threads: 1,
    log:
        f'{log_dir}/2_shared_genes_detection/plm_cluster_convertalis.log'
    benchmark:
        f'{benchmarks_dir}/2_homology_detection/plm_cluster_conversion.txt'
    shell:
        """
        rm -f {params.rusage}
        # Run foldseek convertalis
        {timed} {params.rusage} foldseek convertalis {params.seq_db}/db {params.padded_seq_db}/db_pad {params.results_db}/result_db {params.output_tsv} --threads {threads} >> {log}
        """

rule prepare_plm_clusters:
    input:
        plm_cluster_done_conversion = f"{done_dir}/2_shared_genes_detection/plm_cluster_conversion.done",
    output:
        done = touch(f"{done_dir}/2_shared_genes_detection/plm_clusters.done"),
    conda:
        f"{snakemake_envs}/plover_scripts.yml"
    params:
        starting_clusters = f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_cluster.tsv',
        plm_clusters = f'{output_directory}/2_shared_genes_detection/plm/plm_clusters_unformatted.tsv',
        output_csv = f'{output_directory}/2_shared_genes_detection/plm/filtered_plm_search.csv',
        species = f'{output_directory}/nucleotide_list.txt',
        analysis_type = "evaluate_plm",
        proteome = f'{output_directory}/1_proteomes.fasta',
        output_dir = f'{output_directory}/2_shared_genes_detection/hmms',
        rusage = f'{benchmarks_dir}/2_homology_detection/prepare_plm_clusters.rusage',
    threads: 1,
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/2_shared_genes_detection/plm/plm_clusters_unformatted.tsv', 32, 4000),
        runtime = 240,
    log:
        f'{log_dir}/2_shared_genes_detection/hmms/prepare_hmm_folders.log'
    benchmark:
        f'{benchmarks_dir}/2_homology_detection/prepare_plm_clusters.txt'
    shell:
        """
        rm -f {params.rusage}
        {timed} {params.rusage} python {reformat_clusters} --input {params.plm_clusters} --species {params.species} --starting-clusters {params.starting_clusters} --output-dir {params.output_dir} --output-csv {params.output_csv} --analysis-type {params.analysis_type} --proteome {params.proteome} &> {log}
        """

rule evaluate_hmms_to_make:
    input:
        done1 = f"{done_dir}/2_shared_genes_detection/mmseqs2.done",
        done2 = f"{done_dir}/2_shared_genes_detection/plm_clusters.done"
    output:
        hmm_chunks = expand(f"{output_directory}/2_shared_genes_detection/hmms/chunks/chunk_{{n}}.txt", n=range(max_chunks)),
    conda:
        f"{snakemake_envs}/plover_scripts.yml"
    threads: 1
    resources:
        mem_mb = min(4000, max_mem * 1024),
        runtime = 120,
    params:
        proteomes = f"{output_directory}/1_proteomes.fasta",
        mmseqs2_clusters = f"{output_directory}/2_shared_genes_detection/mmseqs2/homolog_cluster.tsv",
        plm_clusters = f"{output_directory}/2_shared_genes_detection/hmms/supercluster_map.csv",
        hmm_evaluation_folder = f"{output_directory}/2_shared_genes_detection/hmms/chunks/",
        chunk_type = "hmms1",
        rusage = f'{benchmarks_dir}/2_homology_detection/evaluate_hmms_to_make.rusage',
    log:
        f"{log_dir}/2_shared_genes_detection/hmms/evaluate_hmms_to_make.log"
    benchmark:
        f'{benchmarks_dir}/2_homology_detection/evaluate_hmms_to_make.txt'
    shell:
        """
        rm -f {params.rusage}
        mkdir -p {params.hmm_evaluation_folder}
        {timed} {params.rusage} python {create_chunks} --input {params.plm_clusters} --proteomes {params.proteomes} --mmseqs2 {params.mmseqs2_clusters} --output {params.hmm_evaluation_folder} --max-chunks {max_chunks} --type {params.chunk_type} &> {log}
        """

# evaluate_hmms_to_make always emits exactly max_chunks chunk files (chunk_0 .. chunk_{max_chunks-1}),
# so the chunk set is statically known (no checkpoint/glob_wildcards required).
def hmm_group_def(wildcards):
    return expand(f'{done_dir}/2_shared_genes_detection/hmms/extract_align_and_hmmbuild/chunk_{{n}}.done', n=range(max_chunks))

rule extract_align_and_hmmbuild:
    input:
        chunk_list = f"{output_directory}/2_shared_genes_detection/hmms/"+"chunks/{hmm_chunk}.txt",
    output:
        done = touch(f'{done_dir}/2_shared_genes_detection/hmms/'+'extract_align_and_hmmbuild/{hmm_chunk}.done'),
    conda:
        f"{snakemake_envs}/pythonhmmer.yml"
    threads: 1
    resources:
        mem_mb = min(64000, max_mem * 1024),
        runtime = 960,
    params:
        hmmbuild_dir = f"{output_directory}/2_shared_genes_detection/hmms/"+"hmms/",
        proteomes = f"{output_directory}/1_proteomes.fasta",
        mmseqs2_clusters = f"{output_directory}/2_shared_genes_detection/mmseqs2/homolog_cluster.tsv",
        #tr_code = 'tr -d "'" ',
        rusage = f'{benchmarks_dir}/2_homology_detection/hmms/'+'extract_align_and_hmmbuild_'+'{hmm_chunk}.rusage',
    benchmark:
        f'{benchmarks_dir}/2_homology_detection/hmms/'+'extract_align_and_hmmbuild_'+'{hmm_chunk}.txt'
    shell:
        """
        rm -f {params.rusage}
        # Empty (padded) chunk: nothing to do, mark done and exit.
        if [[ ! -s {input.chunk_list} ]]; then
            exit 0
        fi

        cat {input.chunk_list} | {timed} {params.rusage} parallel -j1 '

        # file is in a comma-delimitted format (plm_group,mmseqs2_cluster)
        plm_group=$(basename {{}} | cut -d',' -f1)
        mmseqs2_cluster=$(basename {{}} | cut -d',' -f2)

        output_file="{params.hmmbuild_dir}${{plm_group}}/hmmbuilds/${{mmseqs2_cluster}}.hmm"
        output_folder="{params.hmmbuild_dir}${{plm_group}}/hmmbuilds"
        mkdir -p $output_folder

        # Skip if output file already exists
        if [[ -s "$output_file" ]]; then
            exit 0
        fi

        famsa -t {threads} \
        <(python {extract_mmseqs2_cluster} --all-clusters {params.mmseqs2_clusters} --mmseqs2-cluster $mmseqs2_cluster --proteomes {params.proteomes}) \
        /dev/stdout | hmmbuild --cpu {threads} --informat afa -n $mmseqs2_cluster $output_file -
        '
        """

rule finish_hmmbuild:
    input:
        hmm_group_def,
    output:
        done = touch(f"{done_dir}/2_shared_genes_detection/hmms/"+"hmmbuild.done"),

rule assess_new_hmm_chunks:
    input:
        done = f"{done_dir}/2_shared_genes_detection/hmms/"+"hmmbuild.done",
    output:
        new_hmm_chunks = expand(f"{output_directory}/2_shared_genes_detection/hmms/new_hmm_chunks/chunk_{{n}}.txt", n=range(max_chunks)),
        new_chunks_done = touch(f"{done_dir}/2_shared_genes_detection/hmms/"+"new_hmm_chunks.done"),
    conda:
        f"{snakemake_envs}/pythonhmmer.yml"
    threads: 1
    resources:
        mem_mb = min(4000, max_mem * 1024),
        runtime = 120,
    params:
        hmm_folder = f"{output_directory}/2_shared_genes_detection/hmms/hmms",
        new_hmm_chunks_folder = f"{output_directory}/2_shared_genes_detection/hmms/new_hmm_chunks",
        chunk_type = "hmms2",
        rusage = f'{benchmarks_dir}/2_homology_detection/assess_new_hmm_chunks.rusage',
    log:
        f"{log_dir}/2_shared_genes_detection/hmms/assess_new_hmm_chunks.log"
    benchmark:
        f'{benchmarks_dir}/2_homology_detection/assess_new_hmm_chunks.txt'
    shell:
        """
        rm -f {params.rusage}
        {timed} {params.rusage} python {create_chunks} --input {params.hmm_folder} --output {params.new_hmm_chunks_folder} --max-chunks {max_chunks} --type {params.chunk_type} &> {log}
        """

# assess_new_hmm_chunks always emits exactly max_chunks chunk files (empty-padded when there are
# no new HMMs), so the chunk set is statically known (no checkpoint/glob_wildcards required).
def new_hmm_chunks_def(wildcards):
    return expand(f'{done_dir}/2_shared_genes_detection/hmms/new_hmm_chunks/chunk_{{n}}/hmmsearch.done', n=range(max_chunks))

rule concatenate_and_emit_hmms:
    input:
        f"{output_directory}/2_shared_genes_detection/hmms/"+"new_hmm_chunks/{new_hmm_chunk}.txt",
    output:
        done = touch(f"{done_dir}/2_shared_genes_detection/hmms/new_hmm_chunks/"+"{new_hmm_chunk}/concatenated.done"),
    conda:
        f"{snakemake_envs}/pythonhmmer.yml"
    resources:
        runtime = 960,
    params:
        rusage = f'{benchmarks_dir}/2_homology_detection/hmms/'+'concatenate_and_emit_hmms_'+'{new_hmm_chunk}.rusage',
    benchmark:
        f'{benchmarks_dir}/2_homology_detection/hmms/'+'concatenate_and_emit_hmms_'+'{new_hmm_chunk}.txt'
    shell:
        """
        rm -f {params.rusage}
        # Empty (padded) chunk: nothing to do, mark done and exit.
        if [[ ! -s {input} ]]; then
            exit 0
        fi

        cat {input} | {timed} {params.rusage} parallel -j1 '
        hmm_folder="{{}}/hmmbuilds"
        concatenated_hmm_file="{{}}/concatenated.txt"
        emitted_seqs="{{}}/emitted.txt"

        if [[ -s "$emitted_seqs" ]]; then
            exit 0
        fi

        find $hmm_folder -name "*.hmm" -type f -print0 | xargs -0 cat >> $concatenated_hmm_file
        hmmemit -C $concatenated_hmm_file > $emitted_seqs
        '
        """

rule hmmsearch:
    input:
        done = f"{done_dir}/2_shared_genes_detection/hmms/new_hmm_chunks/"+"{new_hmm_chunk}/concatenated.done",
        chunk_file = f"{output_directory}/2_shared_genes_detection/hmms/"+"new_hmm_chunks/{new_hmm_chunk}.txt",
    output:
        done = touch(f'{done_dir}/2_shared_genes_detection/hmms/'+'new_hmm_chunks/{new_hmm_chunk}/hmmsearch.done'),
    conda:
        f"{snakemake_envs}/pythonhmmer.yml"
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_chunk_not_direct(wildcards, input, 32, 16000, "chunk_file", "/concatenated.txt"),
        #get_mem_mb_chunk(wildcards, input, multiplier, default, input_name):
        runtime = 960,
    threads: min(4, max_cpus),
    params:
        rusage = f'{benchmarks_dir}/2_homology_detection/hmms/'+'hmmsearch_'+'{new_hmm_chunk}.rusage',
    benchmark:
        f'{benchmarks_dir}/2_homology_detection/hmms/'+'hmmsearch_'+'{new_hmm_chunk}.txt'
    shell:
        """
        rm -f {params.rusage}
        # Empty (padded) chunk: nothing to do, mark done and exit.
        if [[ ! -s {input.chunk_file} ]]; then
            exit 0
        fi

        cat {input.chunk_file} | {timed} {params.rusage} parallel -j1 '

        concatenated_hmm_file="{{}}/concatenated.txt"
        emitted_seqs="{{}}/emitted.txt"
        hmmsearch_file="{{}}/hmmsearch.txt"

        if [[ -s "$hmmsearch_file" ]]; then
            exit 0
        fi

        hmmsearch --cpu {threads} --domtblout $hmmsearch_file $concatenated_hmm_file $emitted_seqs
        '
        """

rule reformat_clusters:
    input:
        new_hmm_chunks_def
    output:
        output_clusters = f'{output_directory}/2_shared_genes_detection/full_homolog_clusters.tsv',
        done=touch(f'{done_dir}/2_shared_genes_detection/full_clustering.done'),
    conda:
        f"{snakemake_envs}/plover_scripts.yml"
    params:
        starting_clusters = f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_cluster.tsv',
        hmms_dir = f"{output_directory}/2_shared_genes_detection/hmms/",
        output_csv = f'{output_directory}/2_shared_genes_detection/hmms/total_hmmsearch.csv',
        analysis_type = "evaluate_hmms",
        rusage = f'{benchmarks_dir}/2_homology_detection/cluster_reformat.rusage',
    threads: 1,
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/2_shared_genes_detection/plm/plm_clusters_unformatted.tsv', 32, 4000),
        runtime = 120,
    log:
        f'{log_dir}/2_shared_genes_detection/cluster_reformat.log'
    benchmark:
        f'{benchmarks_dir}/2_homology_detection/cluster_reformat.txt'
    shell:
        """
        rm -f {params.rusage}
        {timed} {params.rusage} python {reformat_clusters} --starting-clusters {params.starting_clusters} --output-clusters {output.output_clusters} --output-dir {params.hmms_dir} --output-csv {params.output_csv} --analysis-type {params.analysis_type} &> {log}
        """

rule symlink_full:
    input:
        f'{done_dir}/2_shared_genes_detection/full_clustering.done'
    output:
        done=touch(f'{done_dir}/3_final_homolog_clusters_symlink_plm.done'),
        orthology_target = f'{output_directory}/3_final_homolog_clusters.tsv',
    params:
        orthology_source = f'{output_directory}/2_shared_genes_detection/full_homolog_clusters.tsv',
        orthology_target = f'{output_directory}/3_final_homolog_clusters.tsv',
    resources:
        runtime = 60,
    shell:
        """
        ln -nsf {params.orthology_source} {params.orthology_target}
        """

rule homology_detection_finished:
    input:
        determine_homology_detection_target
    output:
        touch(f'{done_dir}/3_final_homolog_clusters.done')
