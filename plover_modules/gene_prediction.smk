rename_proteomes = f'{snakemake_dir}/predict_genes/rename_proteomes.py'

rule make_gene_prediction_chunks:
    output:
        gene_prediction_chunks = expand(f'{output_directory}/0_gene_prediction/chunks/chunk_{{n}}.txt', n=range(max_chunks)),
        gene_prediction_chunks_done = touch(f'{done_dir}/0_gene_prediction/chunks.done'),
    conda:
        f"{snakemake_envs}/plover_scripts.yml"
    threads: 1
    resources:
        mem_mb = min(4000, max_mem * 1024),
        runtime = "1h",
    params:
        gene_prediction_folder = f'{output_directory}/0_gene_prediction',
        gene_prediction_chunks_folder = f'{output_directory}/0_gene_prediction/chunks',
        nucleotides_list = f'{output_directory}/nucleotide_list.txt'
    log:
        f'{log_dir}/0_gene_prediction/make_chunks.log'
    benchmark:
        f'{benchmarks_dir}/0_make_gene_prediction_chunks.txt'
    shell:
        """
        mkdir -p {params.gene_prediction_folder}
        python {create_chunks} --input {params.nucleotides_list} --output {params.gene_prediction_chunks_folder} --max-chunks {max_chunks} --type gene_prediction &> {log}
        """

# make_chunks.py always emits exactly max_chunks chunk files, so the chunk set is statically
# known and no checkpoint/glob_wildcards is required.
def detect_gene_prediction_chunks(wildcards):
    return expand(f"{done_dir}/0_gene_prediction/gene_predictions/gene_prediction_{{n}}.done", n=range(max_chunks))

rule gene_prediction:
    input:
        gene_prediction_chunk = f"{output_directory}/0_gene_prediction/chunks/" + "chunk_{gene_prediction_chunk}.txt",
        orf_finder_present = f'{external_tools}/done/orf_finder.done',
    output:
        done=touch(f"{done_dir}/0_gene_prediction/gene_predictions/gene_prediction_"+"{gene_prediction_chunk}.done"),
    conda:
        f"{snakemake_envs}/prokka.yml"
    threads: 1
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_chunk(wildcards, input, 16, 4000, "gene_prediction_chunk"),
        runtime = "6h",
    log:
        directory(f'{log_dir}/0_gene_prediction/gene_prediction_'+'{gene_prediction_chunk}')
    params:
        gene_prediction_folder = f'{output_directory}/0_gene_prediction',
        orf_finder_location = f'{external_tools}/ORFfinder',
    benchmark:
        f'{benchmarks_dir}/0_gene_prediction/'+'{gene_prediction_chunk}.txt'
    shell:
        """
        # Prepare ORF-Finder variables if there's a chance of using ORF-Finder
        if [[ "{gene_prediction_tool}" == "orf-finder" || "{gene_prediction_tool}" == "auto" ]]; then
            export LD_LIBRARY_PATH=$HOME/local/lib:${{LD_LIBRARY_PATH:-}}
            export PATH=$HOME/local/bin:${{PATH:-}}
        fi

        mkdir -p {log}

        # Empty (padded) chunk: nothing to do, mark done and exit.
        if [[ ! -s {input.gene_prediction_chunk} ]]; then
            exit 0
        fi

        cat {input.gene_prediction_chunk} | parallel -j1 '
            input_file={{}}

            # Strip extension and path
            basename_file_without_extension=$(basename "$input_file" | sed "s/\.[^.]*$//")

            # Get first few characters for subfolder structure
            folder1=${{basename_file_without_extension:0:2}}
            folder2=${{basename_file_without_extension:2:2}}

            # Determine output directories / subdirectories based on filenames.
            if [[ ${{#basename_file_without_extension}} -lt 2 ]]; then
                proteome_output_dir="{params.gene_prediction_folder}/proteomes"
                prokka_output_dir="{params.gene_prediction_folder}/prokka"
            elif [[ ${{#basename_file_without_extension}} -lt 4 ]]; then
                proteome_output_dir="{params.gene_prediction_folder}/proteomes/$folder1"
                prokka_output_dir="{params.gene_prediction_folder}/prokka/$folder1"
            else
                proteome_output_dir="{params.gene_prediction_folder}/proteomes/$folder1/$folder2"
                prokka_output_dir="{params.gene_prediction_folder}/prokka/$folder1/$folder2"
            fi

            # Make the subdirectories if necessary
            mkdir -p "$proteome_output_dir"

            output_file="$proteome_output_dir/${{basename_file_without_extension}}.faa"
            log_file="{log}/${{basename_file_without_extension}}.log"

            # Skip if already exists
            if [[ -s "$output_file" ]]; then
                echo "Output exists for $basename_file_without_extension, skipping." >> "$log_file"
                exit 0
            fi

            # Tool selection
            if [[ "{gene_prediction_tool}" == "auto" ]]; then
                file_size=$(stat -c %s "$input_file")
                if [[ "$file_size" -gt 10000 ]]; then
                    active_tool="prokka"
                else
                    active_tool="orf-finder"
                fi
            else
                active_tool="{gene_prediction_tool}"
            fi

            # Run selected tool
            if [[ "$active_tool" == "prokka" ]]; then
                if [[ "{organism_group}" == "Viruses" ]]; then
                    prodigal-gv -i "$input_file" -p meta -a "$output_file" &> "$log_file"
                else
                    mkdir -p "$prokka_output_dir"

                    prokka "$input_file" \
                        --outdir "$prokka_output_dir/${{basename_file_without_extension}}" \
                        --force \
                        --prefix "${{basename_file_without_extension}}" \
                        --kingdom "{organism_group}" \
                        &> "$log_file"

                    cp "$prokka_output_dir/${{basename_file_without_extension}}/${{basename_file_without_extension}}.faa" "$output_file"
                fi

            elif [[ "$active_tool" == "orf-finder" ]]; then
                {params.orf_finder_location} -in "$input_file" -out "$output_file" -outfmt 0 &> "$log_file"
            else
                echo "Unknown tool $active_tool" >> "$log_file"
                exit 1
            fi
        '
        """

rule gene_predictions_done:
    input:
        detect_gene_prediction_chunks
    output:
        touch(f'{done_dir}/0_gene_prediction/all_gene_prediction.done')

rule rename_and_concatenate_proteomes:
    input:
        f'{done_dir}/0_gene_prediction/all_gene_prediction.done'
    output:
        fasta=f'{output_directory}/1_proteomes.fasta',
        done=touch(f'{done_dir}/1_proteomes.fasta.done'),
    params:
        proteome_path = f'{output_directory}/0_gene_prediction/proteomes',
    resources:
        mem_mb =  lambda wildcards, input: get_mem_mb_crawler(wildcards, input, f"{output_directory}/0_gene_prediction/proteomes", ".faa", 50, 4000),
        runtime = "5h",
    log:
        f'{log_dir}/1_rename_and_concatenate_proteomes.log'
    conda:
        f"{snakemake_envs}/general.yml"
    benchmark:
        f'{benchmarks_dir}/1_rename_and_concatenate_proteomes.txt' 
    shell:
        """
        {rename_proteomes} --proteome-files {params.proteome_path} {hosts_argument} {markers_argument} > {output.fasta} 2> {log}
        """
