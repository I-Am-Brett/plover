evaluate_hmmsearch_chunking_requirement_py = f'{snakemake_dir}/homology_detection/evaluate_hmmsearch_chunking_requirement.py'
explode_clusters = f'{snakemake_dir}/homology_detection/explode_clusters.py'
explode_new_clusters = f'{snakemake_dir}/homology_detection/explode_new_clusters.py'

rule orthology_cluster:
    input:
        f'{output_directory}/1_proteomes.fasta'
    output:
        clusters=f'{output_directory}/2_shared_genes_detection/orthology_cluster.tsv',
        done=touch(f'{output_directory}/done/2_shared_genes_detection.done'),
    threads:
        32
    params:
        output_prefix = lambda wildcards, input, output, threads: output.clusters.replace('_cluster.tsv','')
    resources:
        mem_mb = 256000, #Bacilli used ~4GB so this is overkill but at least it won't crash
        runtime = "5d",
    conda:
        f"{snakemake_envs}/mmseqs2-v14.7e284.yml"
    log:
        f'{output_directory}/'+'logs/2_shared_genes_detection.log'
    shell:
        'mmseqs easy-cluster --cluster-mode 1 -c 0.8 {input} {params.output_prefix} tmp --threads {threads} &> {log}'

checkpoint explode_cluster_seqs:
    input:
        proteomes=f'{output_directory}/1_proteomes.fasta',
        clusters=f'{output_directory}/2_shared_genes_detection/orthology_cluster.tsv'
    output:
        done = directory(f'{output_directory}/3_all_shared_genes_seqs/3.1_original_clusters/chunks'),
    log:
        f'{output_directory}/'+'logs/3_all_shared_genes_seqs.log'
    resources:
        mem_mb = 10000, 
    conda:
        f"pypy" 
    shell:
        'python {explode_clusters} --clusters {input.clusters} --proteome {input.proteomes} --output-directory {output_directory}/3_all_shared_genes_seqs --multi-copy {multi_copy_option} --step initial &> {log}'

def detect_initial_clusters(wildcards):
    checkpoint_output = checkpoints.explode_cluster_seqs.get(**wildcards).output[0]
    cluster_chunks = expand(f"{output_directory}/done/3_all_shared_genes_seqs/3.1_original_clusters/hmms/" + "{cluster_chunk}.done", cluster_chunk = glob_wildcards(os.path.join(checkpoint_output, "{cluster_chunk}.txt")).cluster_chunk)
    return [cluster_chunk for cluster_chunk in cluster_chunks]

####################################
##### DETOUR HOMOLOG DETECTION #####
####################################

rule initial_clusters:
    input:
        input_chunk = f"{output_directory}/3_all_shared_genes_seqs/3.1_original_clusters/chunks/"+"{cluster_chunk}.txt"
    output:
        aln_done = touch(f"{output_directory}/done/3_all_shared_genes_seqs/3.1_original_clusters/alignments/"+"{cluster_chunk}.done")
    threads: 20
    resources:
        mem_mb = 64000, # Very overkill... maybe ?
        runtime = "2d",
    params:
        output_directory = output_directory,
    conda:
        f"{snakemake_envs}/famsa.yml" 
    shell:
        'mkdir -p {output_directory}/3_all_shared_genes_seqs/3.1_original_clusters/alignments && cat {input.input_chunk} | parallel -j1 famsa {params.output_directory}/3_all_shared_genes_seqs/3.1_original_clusters/clusters/{{}}.faa {params.output_directory}/3_all_shared_genes_seqs/3.1_original_clusters/alignments/{{}}.aln'

rule hmmbuild:
    input:
        aln_done = f"{output_directory}/done/3_all_shared_genes_seqs/3.1_original_clusters/alignments/"+"{cluster_chunk}.done",
        input_chunk = f"{output_directory}/3_all_shared_genes_seqs/3.1_original_clusters/chunks/"+"{cluster_chunk}.txt",
    output:
        done = touch(f"{output_directory}/done/3_all_shared_genes_seqs/3.1_original_clusters/hmms/"+"{cluster_chunk}.done")
    conda:
        "bretthmmer"
    params:
        output_directory = output_directory
    resources:
        mem_mb = 20000,
    threads: 1,
    shell:
        """
        mkdir -p {params.output_directory}/3_all_shared_genes_seqs/3.1_original_clusters/hmms && cat {input.input_chunk} | parallel -j1 'hmmbuild --amino {params.output_directory}/3_all_shared_genes_seqs/3.1_original_clusters/hmms/{{}}.hmm {params.output_directory}/3_all_shared_genes_seqs/3.1_original_clusters/alignments/{{}}.aln'
        """

rule intermediary_check:
    input:
        detect_initial_clusters
    output:
        touch(f"{output_directory}/done/3_all_shared_genes_seqs/3.1_original_clusters/hmms.done")

rule concatenate_hmms:
    input:
        f"{output_directory}/done/3_all_shared_genes_seqs/3.1_original_clusters/hmms.done"
    output:
        concat_done = touch(f"{output_directory}/done/3_all_shared_genes_seqs/3.1_original_clusters/concatenated_hmms.done")
    params:
        output_directory = output_directory
    resources:
        mem_mb = 50000,
    shell:
        """
        find {params.output_directory}/3_all_shared_genes_seqs/3.1_original_clusters/hmms/ -name "*.hmm" -print0 | xargs -0 cat >> {params.output_directory}/3_all_shared_genes_seqs/3.1_original_clusters/concatenated_hmms.txt
        """

rule consensus:
    input:
        f"{output_directory}/done/3_all_shared_genes_seqs/3.1_original_clusters/concatenated_hmms.done"
    output:
        done = touch(f"{output_directory}/done/3_all_shared_genes_seqs/3.1_original_clusters/consensus.done")
    conda:
        "bretthmmer"
    params:
        output_directory = output_directory
    resources:
        mem_mb = 50000,
    shell:
        """
        hmmemit -c {params.output_directory}/3_all_shared_genes_seqs/3.1_original_clusters/concatenated_hmms.txt > {params.output_directory}/3_all_shared_genes_seqs/3.1_original_clusters/consensus.txt
        """

checkpoint evaluate_whether_hmmsearch_chunking_required:
    input:
       f"{output_directory}/done/3_all_shared_genes_seqs/3.1_original_clusters/consensus.done"
    output:
        done = touch(f"{output_directory}/done/3_all_shared_genes_seqs/3.1_original_clusters/consensus_evaluation.done"),
        output_folder = directory(f"{output_directory}/3_all_shared_genes_seqs/3.1_original_clusters/hmmsearch_chunks"),
    conda:
        "pypy"
    resources:
        mem_mb = 500000,
    params:
        output_directory = output_directory
    shell:
        """
        mkdir -p {output.output_folder} && pypy {evaluate_hmmsearch_chunking_requirement_py} --consensus {params.output_directory}/3_all_shared_genes_seqs/3.1_original_clusters/consensus.txt --output {output.output_folder}
        """

def detect_hmmsearch_chunking(wildcards):
    checkpoint_output = checkpoints.evaluate_whether_hmmsearch_chunking_required.get(**wildcards).output[1]
    hmmsearch_chunks = expand(f"{output_directory}/done/3_all_shared_genes_seqs/3.1_original_clusters/hmmsearch/" + "{hmmsearch_chunk}.done", hmmsearch_chunk = glob_wildcards(os.path.join(checkpoint_output, "{hmmsearch_chunk}.fasta")).hmmsearch_chunk)
    return [hmmsearch_chunk for hmmsearch_chunk in hmmsearch_chunks]

# Raise the threshold to 1e-40 to ensure we aren't overclustering
rule hmmsearch:
    input:
        f"{output_directory}/done/3_all_shared_genes_seqs/3.1_original_clusters/consensus_evaluation.done"
    output:
        done = touch(f'{output_directory}/done/3_all_shared_genes_seqs/3.1_original_clusters/hmmsearch/'+'{hmmsearch_chunk}.done'),
        tbl_output = f'{output_directory}/3_all_shared_genes_seqs/3.1_original_clusters/hmmsearch/'+'{hmmsearch_chunk}.txt',
    conda:
        "bretthmmer"
    params:
        output_directory = output_directory,
        consensus_chunk = f"{output_directory}/3_all_shared_genes_seqs/3.1_original_clusters/hmmsearch_chunks/"+"{hmmsearch_chunk}.fasta",
        threshold = 1e-80
    threads: 10
    resources:
        mem_mb = 50000,
        runtime = "2d",
    shell:
        """
        mkdir {params.output_directory}/3_all_shared_genes_seqs/3.1_original_clusters/hmmsearch -p && hmmsearch --cpu {threads} --tblout {output.tbl_output} -E {params.threshold} {params.output_directory}/3_all_shared_genes_seqs/3.1_original_clusters/concatenated_hmms.txt {params.consensus_chunk}
        """

rule finish_hmmsearch:
    input:
        detect_hmmsearch_chunking
    output:
        touch(f"{output_directory}/done/3_all_shared_genes_seqs/3.1_original_clusters/hmmsearch.done")

rule combine_hmmsearch:
    input:
        f"{output_directory}/done/3_all_shared_genes_seqs/3.1_original_clusters/hmmsearch.done"
    output:
        done = touch(f"{output_directory}/done/3_all_shared_genes_seqs/3.1_original_clusters/hmmsearch_combined.done"),
        combined_file = f"{output_directory}/3_all_shared_genes_seqs/3.1_original_clusters/hmmsearch_combined.txt",
    conda:
        "pypy"
    params:
        output_directory = output_directory,
        hmmsearch_folder = f"{output_directory}/3_all_shared_genes_seqs/3.1_original_clusters/hmmsearch",
    resources:
        mem_mb = 50000,
    shell:
        """
        #Combine and add line breaks between files linux code
        find {params.hmmsearch_folder} -type f -print0 -name "*.txt" | xargs -0 cat >> {output.combined_file}
        #Code to remove lines that start with #, and remove empty lines
        sed -i '/^#/d' {output.combined_file}
        sed -i '/^$/d' {output.combined_file}
        """

rule reformat_hmmsearch:
    input:
        combined_done = f"{output_directory}/done/3_all_shared_genes_seqs/3.1_original_clusters/hmmsearch_combined.done",
        combined_file = f"{output_directory}/3_all_shared_genes_seqs/3.1_original_clusters/hmmsearch_combined.txt",
    output:
        done = touch(f"{output_directory}/done/3_all_shared_genes_seqs/3.1_original_clusters/hmmsearch_reformatted.done"),
    conda:
        "pypy"
    params:
        output_directory = output_directory
    resources:
        mem_mb = 50000,
    shell:
        """
        pypy /home/n10461116/git/plover/testing/test_conversion.py --input {input.combined_file} --output {params.output_directory}/3_all_shared_genes_seqs/3.1_original_clusters/hmmsearch_reformatted.csv --orthology {params.output_directory}/2_shared_genes_detection/orthology_cluster.tsv
        """

checkpoint explode_new_clusters:
    input:
        f"{output_directory}/done/3_all_shared_genes_seqs/3.1_original_clusters/hmmsearch_reformatted.done"
    output:
        refined_clusters_chunks_folder = directory(f"{output_directory}/3_all_shared_genes_seqs/3.2_refined_clusters/chunks"),
    conda:
        "pypy"
    resources:
        mem_mb = 350000
    params:
        output_directory = output_directory,
        consensus_input = f"{output_directory}/3_all_shared_genes_seqs/3.1_original_clusters/consensus.txt",
        consensus_output = f"{output_directory}/3_all_shared_genes_seqs/3.2_refined_clusters/consensus.txt",
    log: 
        f"{output_directory}/" + "logs/3_all_shared_genes_seqs/explode_new_clusters.log"
    shell:
        "pypy {explode_clusters} --clusters {params.output_directory}/3_all_shared_genes_seqs/3.1_original_clusters/hmmsearch_reformatted.csv --proteome {params.output_directory}/1_proteomes.fasta --output-directory {params.output_directory}/3_all_shared_genes_seqs --multi-copy {multi_copy_option} --step hmm --map {params.output_directory}/2_shared_genes_detection/orthology_cluster.tsv --consensus-input {params.consensus_input} --consensus-output {params.consensus_output} &> {log}"

def prepare_for_plms(wildcards):
    checkpoint_output = checkpoints.explode_new_clusters.get(**wildcards).output[0]
    refined_cluster_chunks = expand(f"{output_directory}/done/3_all_shared_genes_seqs/3.2_refined_clusters/consensuses/"+"{refined_cluster_chunk}.done", refined_cluster_chunk = glob_wildcards(os.path.join(checkpoint_output, "{refined_cluster_chunk}.txt")).refined_cluster_chunk)
    return [refined_cluster_chunk for refined_cluster_chunk in refined_cluster_chunks]

rule refined_famsa:
    input:
        refined_cluster_chunk = f"{output_directory}/3_all_shared_genes_seqs/3.2_refined_clusters/chunks/"+"{refined_cluster_chunk}.txt"
    output:
        refined_aln_done = touch(f"{output_directory}/done/3_all_shared_genes_seqs/3.2_refined_clusters/alignments/"+"{refined_cluster_chunk}.done")
    threads: 2
    resources:
        mem_mb = 64000, # Very overkill... maybe ?
        runtime = "2d",
    params:
        output_directory = output_directory,
    conda:
        f"{snakemake_envs}/famsa.yml"
    shell:
        'mkdir -p {output_directory}/3_all_shared_genes_seqs/3.2_refined_clusters/alignments && cat {input.refined_cluster_chunk} | parallel -j1 famsa {params.output_directory}/3_all_shared_genes_seqs/3.2_refined_clusters/clusters/{{}}.faa {params.output_directory}/3_all_shared_genes_seqs/3.2_refined_clusters/alignments/{{}}.aln'

rule refined_hmmbuild:
    input:
        refined_aln_done = f"{output_directory}/done/3_all_shared_genes_seqs/3.2_refined_clusters/alignments/"+"{refined_cluster_chunk}.done",
        refined_cluster_chunk = f"{output_directory}/3_all_shared_genes_seqs/3.2_refined_clusters/chunks/"+"{refined_cluster_chunk}.txt",
    output:
        refined_done = touch(f"{output_directory}/done/3_all_shared_genes_seqs/3.2_refined_clusters/hmms/"+"{refined_cluster_chunk}.done")
    conda:
        "bretthmmer"
    params:
        output_directory = output_directory
    resources:
        mem_mb = 20000,
    shell:
        """
        mkdir -p {params.output_directory}/3_all_shared_genes_seqs/3.2_refined_clusters/hmms && cat {input.refined_cluster_chunk} | parallel -j1 'hmmbuild --amino {params.output_directory}/3_all_shared_genes_seqs/3.2_refined_clusters/hmms/{{}}.hmm {params.output_directory}/3_all_shared_genes_seqs/3.2_refined_clusters/alignments/{{}}.aln'
        """

rule run_many_consensus_refined:
    input:
        refined_done = f"{output_directory}/done/3_all_shared_genes_seqs/3.2_refined_clusters/hmms/"+"{refined_cluster_chunk}.done",
        refined_cluster_chunk = f"{output_directory}/3_all_shared_genes_seqs/3.2_refined_clusters/chunks/"+"{refined_cluster_chunk}.txt",
    output:
        done = touch(f"{output_directory}/done/3_all_shared_genes_seqs/3.2_refined_clusters/consensuses/"+"{refined_cluster_chunk}.done")
    conda:
        "bretthmmer"
    params:
        output_directory = output_directory
    resources:
        mem_mb = 50000,
    shell:
        """
        mkdir -p {params.output_directory}/3_all_shared_genes_seqs/3.2_refined_clusters/consensuses && cat {input.refined_cluster_chunk} | parallel -j1 'hmmemit -c /home/n10461116/work/Brett/4_PositiveControls/Viruses/varidnaviria/output3/3_all_shared_genes_seqs/3.2_refined_clusters/hmms/{{}}.hmm >> {params.output_directory}/3_all_shared_genes_seqs/3.2_refined_clusters/consensuses/{{}}.consensus.txt'
        """

rule intermediary_check_refined:
    input:
        prepare_for_plms
    output:
        touch(f"{output_directory}/done/3_all_shared_genes_seqs/3.2_refined_clusters/mini_consensus.done")

rule combine_consensus_refined:
    input:
        ancient(f"{output_directory}/done/3_all_shared_genes_seqs/3.2_refined_clusters/mini_consensus.done")
    output:
        done = touch(f"{output_directory}/done/3_all_shared_genes_seqs/3.2_refined_clusters/consensus.done")
    conda:
        "bretthmmer"
    params:
        output_directory = output_directory,
        consensus_folder = f"{output_directory}/3_all_shared_genes_seqs/3.2_refined_clusters/consensuses",
        true_consensus = f"{output_directory}/3_all_shared_genes_seqs/3.2_refined_clusters/consensus.txt",
    shell:
        """
        find {params.consensus_folder} -type f -print0 -name "*.consensus.txt" | xargs -0 cat >> {params.true_consensus}
        """

rule plm_cluster:
    input:
        foldseek_done = f"{output_directory}/done/3_all_shared_genes_seqs/3.2_refined_clusters/consensus.done",
    output:
        plm_cluster_done = touch(f"{output_directory}/done/3_all_shared_genes_seqs/3.2_refined_clusters/plm_cluster.done"),
    conda:
        "foldseek"
    params:
        plm_dir = f"{output_directory}/3_all_shared_genes_seqs/3.2_refined_clusters/plm_cluster",
        prostt5_dir = f"{output_directory}/3_all_shared_genes_seqs/3.2_refined_clusters/plm_cluster/prostt5",
        seq_db = f"{output_directory}/3_all_shared_genes_seqs/3.2_refined_clusters/plm_cluster/db",
        padded_seq_db = f"{output_directory}/3_all_shared_genes_seqs/3.2_refined_clusters/plm_cluster/db_pad",
        results_db = f"{output_directory}/3_all_shared_genes_seqs/3.2_refined_clusters/plm_cluster/results_db",
        output_tsv = f"{output_directory}/3_all_shared_genes_seqs/3.2_refined_clusters/plm_cluster/plm_clusters.tsv",
        consensus_file = f"{output_directory}/3_all_shared_genes_seqs/3.2_refined_clusters/consensus.txt",
    resources:
        mem_mb = 500000,
        gpus = 1,
    threads: 1,
    shell:
        """
        # For simplicity, we are doing every plm clustering step in the same rule... using a gpu there is negligible impact on reliability.
        # Make folders
        rm -rf {params.plm_dir}
        mkdir -p {params.plm_dir}
        mkdir -p {params.prostt5_dir}
        mkdir -p {params.seq_db}
        mkdir -p {params.padded_seq_db}
        mkdir -p {params.results_db}

        # Download ProstT5
        foldseek databases ProstT5 weights {params.prostt5_dir}
        echo 'ProstT5 downloaded'

        # Create sequence database
        foldseek createdb {params.consensus_file} {params.seq_db}/db --prostt5-model weights --gpu {resources.gpus} 
        echo 'Database created'

        # Create padded sequence database
        foldseek makepaddedseqdb {params.seq_db}/db {params.padded_seq_db}/db_pad 
        echo 'Padded database created'

        # Run foldseek search
        foldseek search {params.seq_db}/db {params.padded_seq_db}/db_pad {params.results_db}/result_db tmp --gpu {resources.gpus}
        echo 'Search done'

        # Run foldseek convertalis
        foldseek convertalis {params.seq_db}/db {params.padded_seq_db}/db_pad {params.results_db}/result_db {params.output_tsv} 
        """

rule explode_final_clusters:
    input:
        f"{output_directory}/done/3_all_shared_genes_seqs/3.2_refined_clusters/plm_cluster.done"
    output:
        done = touch(f"{output_directory}/done/3_all_shared_genes_seqs/explode_plm_clusters.done"),
    conda:
        "pypy"
    resources:
        mem_mb = 350000
    params:
        output_directory = output_directory
    log:
        f"{output_directory}/" + "logs/3_all_shared_genes_seqs/explode_final_clusters.log"
    shell:
        "pypy {explode_clusters} --clusters {params.output_directory}/3_all_shared_genes_seqs/3.2_refined_clusters/plm_cluster/plm_clusters.tsv --proteome {params.output_directory}/1_proteomes.fasta --output-directory {params.output_directory}/3_all_shared_genes_seqs --multi-copy {multi_copy_option} --step plm --map {params.output_directory}/3_all_shared_genes_seqs/3.2_refined_clusters/hmm_to_genes.tsv --plm-map2 {params.output_directory}/3_all_shared_genes_seqs/3.2_refined_clusters/plm_cluster/plm_clusters.tsv --plm-map1 {params.output_directory}/2_shared_genes_detection/orthology_cluster.tsv &> {log}" 