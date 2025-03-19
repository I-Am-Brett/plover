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
        done = directory(f'{output_directory}/3_all_shared_genes_seqs/3.0_chunks'),
    log:
        f'{output_directory}/'+'logs/3_all_shared_genes_seqs.log'
    resources:
        mem_mb = 10000, 
    conda:
        f"{snakemake_envs}/general.yml" 
    shell:
        'python {explode_clusters} --mmseqs-clusters {input.clusters} --proteome {input.proteomes} --output-directory {output_directory}/3_all_shared_genes_seqs --multi-copy {multi_copy_option}  --organism {organism_group} &> {log}'

def detect_initial_clusters(wildcards):
    checkpoint_output = checkpoints.explode_cluster_seqs.get(**wildcards).output[0]
    cluster_chunks = expand(f"{output_directory}/done/3_all_shared_genes_seqs/3.3_hmmbuild/" + "{cluster_chunk}.done", cluster_chunk = glob_wildcards(os.path.join(checkpoint_output, "{cluster_chunk}")).cluster_chunk)
    return [cluster_chunk for cluster_chunk in cluster_chunks]

####################################
##### DETOUR HOMOLOG DETECTION #####
####################################

rule initial_clusters:
    input:
        input_chunk = f"{output_directory}/3_all_shared_genes_seqs/3.0_chunks/"+"{cluster_chunk}"
    output:
        aln_done = touch(f"{output_directory}/done/3_all_shared_genes_seqs/3.2_aligned_clusters/"+"{cluster_chunk}.done")
    threads: 2
    resources:
        mem_mb = 6000, # Very overkill... maybe ?
        runtime = "2d",
    params:
        output_directory = output_directory,
    conda:
        f"{snakemake_envs}/famsa.yml" 
    shell:
        'mkdir -p {output_directory}/3_all_shared_genes_seqs/3.2_aligned_clusters && cat {input.input_chunk} | parallel -j1 famsa {params.output_directory}/3_all_shared_genes_seqs/3.1_original_clusters/{{}}.faa {params.output_directory}/3_all_shared_genes_seqs/3.2_aligned_clusters/{{}}.aln'

rule hmmbuild:
    input:
        aln_done = f"{output_directory}/done/3_all_shared_genes_seqs/3.2_aligned_clusters/"+"{cluster_chunk}.done",
        input_chunk = f"{output_directory}/3_all_shared_genes_seqs/3.0_chunks/"+"{cluster_chunk}",
    output:
        done = touch(f"{output_directory}/done/3_all_shared_genes_seqs/3.3_hmmbuild/"+"{cluster_chunk}.done")
    conda:
        "bretthmmer"
    params:
        output_directory = output_directory
    shell:
        """
        mkdir -p {params.output_directory}/3_all_shared_genes_seqs/3.3_hmmbuild && cat {input.input_chunk} | parallel -j1 'hmmbuild --amino {params.output_directory}/3_all_shared_genes_seqs/3.3_hmmbuild/{{}}.hmm {params.output_directory}/3_all_shared_genes_seqs/3.2_aligned_clusters/{{}}.aln'
        """

rule intermediary_check:
    input:
        detect_initial_clusters
    output:
        touch(f"{output_directory}/done/3_all_shared_genes_seqs/3.3_hmmbuild.done")

rule concatenate_hmms:
    input:
        f"{output_directory}/done/3_all_shared_genes_seqs/3.3_hmmbuild.done"
    output:
        concat_done = touch(f"{output_directory}/done/3_all_shared_genes_seqs/3.4_concatenated_hmms.done")
    params:
        output_directory = output_directory
    shell:
        """
        find {params.output_directory}/3_all_shared_genes_seqs/3.3_hmmbuild/ -name "*.hmm" -print0 | xargs -0 cat >> {params.output_directory}/3_all_shared_genes_seqs/3.4_concatenated_hmms.txt
        """

rule consensus:
    input:
        f"{output_directory}/done/3_all_shared_genes_seqs/3.4_concatenated_hmms.done"
    output:
        done = touch(f"{output_directory}/done/3_all_shared_genes_seqs/3.5_consensus.done")
    conda:
        "bretthmmer"
    params:
        output_directory = output_directory
    shell:
        """
        hmmemit -c {params.output_directory}/3_all_shared_genes_seqs/3.4_concatenated_hmms.txt > {params.output_directory}/3_all_shared_genes_seqs/3.5_consensus.txt
        """

checkpoint evaluate_whether_hmmsearch_chunking_required:
    input:
        f"{output_directory}/done/3_all_shared_genes_seqs/3.5_consensus.done"
    output:
        done = touch(f"{output_directory}/done/3_all_shared_genes_seqs/3.5b_hmmsearch_chunking.done"),
        output_folder = directory(f"{output_directory}/3_all_shared_genes_seqs/3.5b_hmmsearch_chunks/"),
    conda:
        "pypy"
    resources:
        mem_mb = 500000,
    params:
        output_directory = output_directory
    shell:
        """
        mkdir -p {output.output_folder} && pypy {evaluate_hmmsearch_chunking_requirement_py} --consensus {params.output_directory}/3_all_shared_genes_seqs/3.5_consensus.txt --output {output.output_folder}
        """

def detect_hmmsearch_chunking(wildcards):
    checkpoint_output = checkpoints.evaluate_whether_hmmsearch_chunking_required.get(**wildcards).output[1]
    hmmsearch_chunks = expand(f"{output_directory}/done/3_all_shared_genes_seqs/3.5_hhsearch/" + "{hmmsearch_chunk}.done", hmmsearch_chunk = glob_wildcards(os.path.join(checkpoint_output, "{hmmsearch_chunk}.fasta")).hmmsearch_chunk)
    return [hmmsearch_chunk for hmmsearch_chunk in hmmsearch_chunks]

rule hmmsearch:
    input:
        f"{output_directory}/done/3_all_shared_genes_seqs/3.5b_hmmsearch_chunking.done"
    output:
        done = touch(f'{output_directory}/done/3_all_shared_genes_seqs/3.5_hhsearch/'+'{hmmsearch_chunk}.done'),
        tbl_output = f'{output_directory}/3_all_shared_genes_seqs/3.5_hhsearch/'+'{hmmsearch_chunk}.txt',
    conda:
        "bretthmmer"
    params:
        output_directory = output_directory,
        consensus_chunk = f"{output_directory}/3_all_shared_genes_seqs/3.5b_hmmsearch_chunks/"+"{hmmsearch_chunk}.fasta",
    shell:
        """
        mkdir {params.output_directory}/3_all_shared_genes_seqs/3.5_hhsearch -p && hmmsearch --tblout {output.tbl_output} -E 0.0000000001 {params.output_directory}/3_all_shared_genes_seqs/3.4_concatenated_hmms.txt {params.consensus_chunk}
        """

rule finish_hmmsearch:
    input:
        detect_hmmsearch_chunking
    output:
        touch(f"{output_directory}/done/3_all_shared_genes_seqs/3.5_hhsearch.done")

rule combine_hmmsearch:
    input:
        f"{output_directory}/done/3_all_shared_genes_seqs/3.5_hhsearch.done"
    output:
        done = touch(f"{output_directory}/done/3_all_shared_genes_seqs/3.6_all_hhsearch.done"),
        combined_file = f"{output_directory}/3_all_shared_genes_seqs/3.6_all_hhsearch.txt",
    conda:
        "pypy"
    params:
        output_directory = output_directory,
        hmmsearch_folder = f"{output_directory}/3_all_shared_genes_seqs/3.5_hhsearch",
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
        combined_done = f"{output_directory}/done/3_all_shared_genes_seqs/3.6_all_hhsearch.done",
        combined_file = f"{output_directory}/3_all_shared_genes_seqs/3.6_all_hhsearch.txt",
    output:
        done = touch(f"{output_directory}/done/3_all_shared_genes_seqs/3.7_reformatted_hhsearch.done")
    conda:
        "pypy"
    params:
        output_directory = output_directory
    shell:
        """
        pypy /home/n10461116/git/plover/testing/test_conversion.py --input {input.combined_file} --output {params.output_directory}/3_all_shared_genes_seqs/3.7_search_file.csv --orthology {params.output_directory}/2_shared_genes_detection/orthology_cluster.tsv
        """

rule explode_new_clusters:
    input:
        f"{output_directory}/done/3_all_shared_genes_seqs/3.7_reformatted_hhsearch.done"
    output:
        concat_done = touch(f"{output_directory}/done/3_all_shared_genes_seqs/3.7_explode_new_clusters.done"),
    conda:
        "pypy"
    resources:
        mem_mb = 350000
    params:
        output_directory = output_directory
    shell:
        "pypy /home/n10461116/git/plover/testing/explode_new_clusters_hmmer.py --working-directory {params.output_directory} --multi-copy {multi_copy_option} --cleanup True"