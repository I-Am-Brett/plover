reformat_clusters = f'{snakemake_dir}/homology_detection/reformat_plm_clusters.py'
extract_mmseqs2_cluster = f'{snakemake_dir}/homology_detection/extract_mmseqs2_cluster.py'
prepare_empathi_inputs = f'{snakemake_dir}/homology_detection/prepare_empathi_inputs.py'
filter_clusters_by_empathi = f'{snakemake_dir}/homology_detection/filter_clusters_by_empathi.py'
empathi_categories_reference = f'{snakemake_dir}/homology_detection/empathi_categories.csv'
empathi_models_folder = '/home/n10461116/git/empathi/models'

checkpoint mmseqs2_orthology_cluster:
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
    resources:
        mem_mb =  lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/1_proteomes.fasta', 20, 8000),
        runtime = "8h",
    conda:
        f"{snakemake_envs}/mmseqs2-v14.7e284.yml"
    log:
        f'{log_dir}/2_shared_genes_detection/mmseqs2.log'
    benchmark:
        f'{benchmarks_dir}/2_homology_detection/mmseqs2_orthology_cluster.txt'
    shell:
        """
        mkdir -p {params.mmseqs2_dir} 
        mmseqs easy-cluster --cluster-mode 1 -c 0.8 {input} {params.output_prefix} /tmp --threads {threads} &> {log}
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
    if exclude_empathi:
        return f'{done_dir}/3_final_homolog_clusters_empathi.done'
    elif f"{homology_search}" == "fast":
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
    resources:
        runtime = "1h"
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
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_rep_seq.fasta', 100, 16000),
        gpus = lambda wildcards, input: get_gpu_count(wildcards, input, use_gpus),
        runtime = "48h",
    threads: min(2, max_cpus),
    log:
        f'{log_dir}/2_shared_genes_detection/plm_cluster_createdb.log'
    benchmark: 
        f'{benchmarks_dir}/2_homology_detection/plm_cluster_create_db.txt'
    shell:
        """
        # Make folders
        rm -rf {params.plm_dir}
        mkdir -p {params.seq_db}

        # Create sequence database
        if [[ {use_gpus} == "True" ]]; then
            foldseek createdb {input.rep_clusters} {params.seq_db}/db --prostt5-model {params.prostt5_path} --gpu 1 --threads {threads} >> {log}
        else
            foldseek createdb {input.rep_clusters} {params.seq_db}/db --prostt5-model {params.prostt5_path} --threads {threads} >> {log}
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
        gpus = 1 if use_gpus else 0,
    threads: 1,
    log:
        f'{log_dir}/2_shared_genes_detection/plm_cluster_padded_db.log'
    benchmark:
        f'{benchmarks_dir}/2_homology_detection/plm_cluster_create_padded_db.txt'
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
        runtime = "48h",
    threads: 1,
    log:
        f'{log_dir}/2_shared_genes_detection/plm_cluster_search.log'
    benchmark:
        f'{benchmarks_dir}/2_homology_detection/plm_cluster_search.txt'
    shell:
        """
        # Make folders
        mkdir -p {params.results_db}

        # Run foldseek search
        if [[ {use_gpus} == "True" ]]; then
            foldseek search {params.seq_db}/db {params.padded_seq_db}/db_pad {params.results_db}/result_db /tmp/prostt5_foldseek --gpu {resources.gpus} >> {log}
        else
            foldseek search {params.seq_db}/db {params.padded_seq_db}/db_pad {params.results_db}/result_db /tmp/prostt5_foldseek >> {log}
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
        runtime = "3h",
        gpus = 1 if use_gpus else 0,
    threads: 1,
    log:
        f'{log_dir}/2_shared_genes_detection/plm_cluster_convertalis.log'
    benchmark:
        f'{benchmarks_dir}/2_homology_detection/plm_cluster_conversion.txt'
    shell:
        """
        # Run foldseek convertalis
        foldseek convertalis {params.seq_db}/db {params.padded_seq_db}/db_pad {params.results_db}/result_db {params.output_tsv} >> {log}
        """

rule prepare_plm_clusters:
    input:
        plm_cluster_done_conversion = f"{done_dir}/2_shared_genes_detection/plm_cluster_conversion.done",
    output:
        done = touch(f"{done_dir}/2_shared_genes_detection/plm_clusters.done"),
    conda:
        "pypy"
    params:
        starting_clusters = f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_cluster.tsv',
        plm_clusters = f'{output_directory}/2_shared_genes_detection/plm/plm_clusters_unformatted.tsv',
        output_csv = f'{output_directory}/2_shared_genes_detection/plm/filtered_plm_search.csv',
        species = f'{output_directory}/nucleotide_list.txt',
        analysis_type = "evaluate_plm",
        proteome = f'{output_directory}/1_proteomes.fasta',
        output_dir = f'{output_directory}/2_shared_genes_detection/hmms',
    threads: 1,
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/2_shared_genes_detection/plm/plm_clusters_unformatted.tsv', 32, 4000),
        runtime = "4h",
    log:
        f'{log_dir}/2_shared_genes_detection/hmms/prepare_hmm_folders.log'
    benchmark:
        f'{benchmarks_dir}/2_homology_detection/prepare_plm_clusters.txt'
    shell:
        """
        python {reformat_clusters} --input {params.plm_clusters} --species {params.species} --starting-clusters {params.starting_clusters} --output-dir {params.output_dir} --output-csv {params.output_csv} --analysis-type {params.analysis_type} --proteome {params.proteome} &> {log}
        """

rule evaluate_hmms_to_make:
    input:
        done1 = f"{done_dir}/2_shared_genes_detection/mmseqs2.done",
        done2 = f"{done_dir}/2_shared_genes_detection/plm_clusters.done"
    output:
        hmm_chunks = expand(f"{output_directory}/2_shared_genes_detection/hmms/chunks/chunk_{{n}}.txt", n=range(max_chunks)),
    conda:
        "pypy"
    threads: 1
    resources:
        mem_mb = min(4000, max_mem * 1024),
        runtime = "2h",
    params:
        proteomes = f"{output_directory}/1_proteomes.fasta",
        mmseqs2_clusters = f"{output_directory}/2_shared_genes_detection/mmseqs2/homolog_cluster.tsv",
        plm_clusters = f"{output_directory}/2_shared_genes_detection/hmms/supercluster_map.csv",
        hmm_evaluation_folder = f"{output_directory}/2_shared_genes_detection/hmms/chunks/",
        chunk_type = "hmms1",
    log:
        f"{log_dir}/2_shared_genes_detection/hmms/evaluate_hmms_to_make.log"
    benchmark:
        f'{benchmarks_dir}/2_homology_detection/evaluate_hmms_to_make.txt'
    shell:
        """
        mkdir -p {params.hmm_evaluation_folder}
        python {create_chunks} --input {params.plm_clusters} --proteomes {params.proteomes} --mmseqs2 {params.mmseqs2_clusters} --output {params.hmm_evaluation_folder} --max-chunks {max_chunks} --type {params.chunk_type} &> {log}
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
        "pythonhmmer"
    threads: 1
    resources:
        mem_mb = min(64000, max_mem * 1024),
        runtime = "16h",
    params:
        hmmbuild_dir = f"{output_directory}/2_shared_genes_detection/hmms/"+"hmms/",
        proteomes = f"{output_directory}/1_proteomes.fasta",
        mmseqs2_clusters = f"{output_directory}/2_shared_genes_detection/mmseqs2/homolog_cluster.tsv",
        #tr_code = 'tr -d "'" ',
    benchmark:
        f'{benchmarks_dir}/2_homology_detection/hmms/'+'extract_align_and_hmmbuild_'+'{hmm_chunk}.txt'
    shell:
        """
        # Empty (padded) chunk: nothing to do, mark done and exit.
        if [[ ! -s {input.chunk_list} ]]; then
            exit 0
        fi

        cat {input.chunk_list} | parallel -j1 '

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
        "pythonhmmer"
    threads: 1
    resources:
        mem_mb = min(4000, max_mem * 1024),
        runtime = "2h",
    params:
        hmm_folder = f"{output_directory}/2_shared_genes_detection/hmms/hmms",
        new_hmm_chunks_folder = f"{output_directory}/2_shared_genes_detection/hmms/new_hmm_chunks",
        chunk_type = "hmms2",
    log:
        f"{log_dir}/2_shared_genes_detection/hmms/assess_new_hmm_chunks.log"
    benchmark:
        f'{benchmarks_dir}/2_homology_detection/assess_new_hmm_chunks.txt'
    shell:
        """
        python {create_chunks} --input {params.hmm_folder} --output {params.new_hmm_chunks_folder} --max-chunks {max_chunks} --type {params.chunk_type} &> {log}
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
        "pythonhmmer"
    resources:
        runtime = "16h",
    benchmark:
        f'{benchmarks_dir}/2_homology_detection/hmms/'+'concatenate_and_emit_hmms_'+'{new_hmm_chunk}.txt'
    shell:
        """
        # Empty (padded) chunk: nothing to do, mark done and exit.
        if [[ ! -s {input} ]]; then
            exit 0
        fi

        cat {input} | parallel -j1 '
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
        "pythonhmmer"
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_chunk_not_direct(wildcards, input, 32, 16000, "chunk_file", "/concatenated.txt"),
        #get_mem_mb_chunk(wildcards, input, multiplier, default, input_name):
        runtime = "16h",
    threads: min(4, max_cpus),
    benchmark:
        f'{benchmarks_dir}/2_homology_detection/hmms/'+'hmmsearch_'+'{new_hmm_chunk}.txt'
    shell:
        """
        # Empty (padded) chunk: nothing to do, mark done and exit.
        if [[ ! -s {input.chunk_file} ]]; then
            exit 0
        fi

        cat {input.chunk_file} | parallel -j1 '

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
        "pypy"
    params:
        starting_clusters = f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_cluster.tsv',
        hmms_dir = f"{output_directory}/2_shared_genes_detection/hmms/",
        output_csv = f'{output_directory}/2_shared_genes_detection/hmms/total_hmmsearch.csv',
        analysis_type = "evaluate_hmms",
    threads: 1,
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/2_shared_genes_detection/plm/plm_clusters_unformatted.tsv', 32, 4000),
        runtime = "2h",
    log:
        f'{log_dir}/2_shared_genes_detection/cluster_reformat.log'
    benchmark:
        f'{benchmarks_dir}/2_homology_detection/cluster_reformat.txt'
    shell:
        """
        python {reformat_clusters} --starting-clusters {params.starting_clusters} --output-clusters {output.output_clusters} --output-dir {params.hmms_dir} --output-csv {params.output_csv} --analysis-type {params.analysis_type} &> {log}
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
        runtime = "1h",
    shell:
        """
        ln -nsf {params.orthology_source} {params.orthology_target}
        """

rule prepare_empathi_exclusion_inputs:
    input:
        source_done = determine_source_cluster_done,
        source_clusters = determine_source_cluster_path,
        mmseqs2_clusters = f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_cluster.tsv',
        rep_fasta = f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_rep_seq.fasta',
        categories_source = empathi_categories_reference,
    output:
        filtered_reps_fasta = f'{output_directory}/2_shared_genes_detection/empathi/cluster_reps.fasta',
        eligible_reps = f'{output_directory}/2_shared_genes_detection/empathi/eligible_reps.tsv',
        categories_csv = f'{output_directory}/2_shared_genes_detection/empathi/empathi_categories.csv',
        done = touch(f'{done_dir}/2_shared_genes_detection/empathi/prepare_inputs.done'),
    conda:
        "pypy"
    params:
        mode = f"{homology_search}",
    threads: 1
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_rep_seq.fasta', 16, 4000),
        runtime = "2h",
    log:
        f'{log_dir}/2_shared_genes_detection/empathi/prepare_inputs.log'
    benchmark:
        f'{benchmarks_dir}/2_homology_detection/prepare_empathi_exclusion_inputs.txt'
    shell:
        """
        mkdir -p $(dirname {output.filtered_reps_fasta})
        cp {input.categories_source} {output.categories_csv}
        python {prepare_empathi_inputs} --mode {params.mode} --rep-fasta {input.rep_fasta} --mmseqs2-clusters {input.mmseqs2_clusters} --source-clusters {input.source_clusters} --output-fasta {output.filtered_reps_fasta} --output-eligible {output.eligible_reps} --max-cluster-size-to-exclude 3 &> {log}
        """

rule run_empathi:
    input:
        done = f'{done_dir}/2_shared_genes_detection/empathi/prepare_inputs.done',
        filtered_reps_fasta = f'{output_directory}/2_shared_genes_detection/empathi/cluster_reps.fasta',
    output:
        predictions = f'{output_directory}/2_shared_genes_detection/empathi/predictions_empathi.csv',
        done = touch(f'{done_dir}/2_shared_genes_detection/empathi/empathi.done'),
    conda:
        "empathi_env"
    params:
        output_folder = f'{output_directory}/2_shared_genes_detection/empathi',
        models_folder = empathi_models_folder,
    threads: 5
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/2_shared_genes_detection/empathi/cluster_reps.fasta', 50000, 16000),
        runtime = "24h",
        gpus = 1 if use_gpus else 0,
    log:
        f'{log_dir}/2_shared_genes_detection/empathi/empathi.log'
    benchmark:
        f'{benchmarks_dir}/2_homology_detection/run_empathi.txt'
    shell:
        """
        {{
            mkdir -p {params.output_folder}

            if [[ -s {input.filtered_reps_fasta} ]]; then
                empathi {input.filtered_reps_fasta} empathi --models_folder {params.models_folder} --output_folder {params.output_folder} --threads {threads}
            else
                echo "No eligible representatives found for EMPATHI. Skipping EMPATHI inference."
            fi

            if [[ -f {params.output_folder}/empathi/predictions_empathi.csv ]]; then
                cp {params.output_folder}/empathi/predictions_empathi.csv {output.predictions}
            elif [[ -f {params.output_folder}/predictions_empathi.csv ]]; then
                cp {params.output_folder}/predictions_empathi.csv {output.predictions}
            elif [[ -s {input.filtered_reps_fasta} ]]; then
                echo "EMPATHI did not produce predictions_empathi.csv" >&2
                exit 1
            else
                printf "sequence_id,Annotation\\n" > {output.predictions}
            fi
        }} &> {log}
        """

rule apply_empathi_exclusion:
    input:
        source_done = determine_source_cluster_done,
        source_clusters = determine_source_cluster_path,
        mmseqs2_clusters = f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_cluster.tsv',
        predictions = f'{output_directory}/2_shared_genes_detection/empathi/predictions_empathi.csv',
        eligible_reps = f'{output_directory}/2_shared_genes_detection/empathi/eligible_reps.tsv',
        categories_csv = f'{output_directory}/2_shared_genes_detection/empathi/empathi_categories.csv',
        empathi_done = f'{done_dir}/2_shared_genes_detection/empathi/empathi.done',
    output:
        orthology_target = f'{output_directory}/3_final_homolog_clusters.tsv',
        exclusion_report = f'{output_directory}/2_shared_genes_detection/empathi/excluded_reps_report.csv',
        done = touch(f'{done_dir}/3_final_homolog_clusters_empathi.done'),
    conda:
        "pypy"
    threads: 1
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_single_file(wildcards, input, f'{output_directory}/2_shared_genes_detection/mmseqs2/homolog_cluster.tsv', 16, 4000),
        runtime = "2h",
    log:
        f'{log_dir}/2_shared_genes_detection/empathi/apply_exclusion.log'
    benchmark:
        f'{benchmarks_dir}/2_homology_detection/apply_empathi_exclusion.txt'
    shell:
        """
        #rm -f {output.orthology_target}
        python {filter_clusters_by_empathi} --source-clusters {input.source_clusters} --mmseqs2-clusters {input.mmseqs2_clusters} --predictions {input.predictions} --categories-csv {input.categories_csv} --eligible-reps {input.eligible_reps} --output-clusters {output.orthology_target} --output-report {output.exclusion_report} --exclude-classifications unknown,lysis,defense_systems,transcriptional_regulator,transferase,tail_fibres,tail_appendage &> {log}
        """

rule homology_detection_finished:
    input:
        determine_homology_detection_target
    output:
        touch(f'{done_dir}/3_final_homolog_clusters.done')
