orfFinder = f'{snakemake_dir}/predict_genes/ORFfinder'
rename_proteomes = f'{snakemake_dir}/predict_genes/rename_proteomes.py'

checkpoint make_gene_prediction_chunks:
    input:
        nucleotides
    output:
        gene_prediction_chunks_folder = directory(f'{output_directory}/0_gene_prediction/chunks'),
        gene_prediction_chunks_done = touch(f'{done_dir}/0_gene_prediction/chunks.done'),
    conda:
        "pypy"
    threads: 1
    resources:
        mem_mb = 10000
    params:
        gene_prediction_folder = f'{output_directory}/0_gene_prediction',
        nucleotides_list = f'{output_directory}/nucleotide_list.txt'
    log:
        f'{log_dir}/0_gene_prediction/make_chunks.log'
    shell:
        """
        mkdir -p {params.gene_prediction_folder}
        python {create_chunks} --input {params.nucleotides_list} --output {output.gene_prediction_chunks_folder} --max-chunks {max_chunks} --type gene_prediction &> {log}
        """

def detect_gene_prediction_chunks(wildcards):
    checkpoint_output_dir = checkpoints.make_gene_prediction_chunks.get(**wildcards).output[0]
    gene_prediction_chunks = expand(f"{done_dir}/0_gene_prediction/gene_predictions/gene_prediction_" + "{gene_prediction_chunk}.done", gene_prediction_chunk = glob_wildcards(os.path.join(checkpoint_output_dir, f"chunk_"+"{gene_prediction_chunk}.txt")).gene_prediction_chunk)
    return [gene_prediction_chunk for gene_prediction_chunk in gene_prediction_chunks]

def get_mem_mb_chunk(wildcards, input, multiplier, default):
    # This function is used to get the memory required for the gene prediction step
    # Loop through every filepath in the input, and identify the largest file
    largest_size = 0
    for filepath in input:
        # Get the size of the file
        current_size = os.path.getsize(filepath)
        # If the size is larger than the current largest size, update it
        if current_size > largest_size:
            largest_size = current_size
    # Return the (largest_size * 16) rounded up to the next GB (in MB), or 4GB, whichever is larger
    return max(int(math.ceil((largest_size * multiplier) / (1024 * 1024))), default)

rule gene_prediction:
    input:
        gene_prediction_chunk = f"{output_directory}/0_gene_prediction/chunks/" + "chunk_{gene_prediction_chunk}.txt"
    output:
        done=touch(f"{done_dir}/0_gene_prediction/gene_predictions/gene_prediction_"+"{gene_prediction_chunk}.done"),
    conda:
        "prokka"
    threads: 1
    resources:
        mem_mb = lambda wildcards, input: get_mem_mb_chunk(wildcards, input, 16, 4000),
        #mem_mb = 4000, #lambda wildcards, input: get_mem_mb_chunk(wildcards, input),
        runtime = "2d",
    log:
        directory(f'{log_dir}/0_gene_prediction/gene_prediction_'+'{gene_prediction_chunk}')
    params:
        gene_prediction_folder = f'{output_directory}/0_gene_prediction',
    shell:
        """
        # Prepare ORF-Finder variables if there's a chance of using ORF-Finder
        if [[ "{gene_prediction_tool}" == "orf-finder" || "{gene_prediction_tool}" == "auto" ]]; then
            export LD_LIBRARY_PATH=$HOME/local/lib:${{LD_LIBRARY_PATH:-}}
            export PATH=$HOME/local/bin:${{PATH:-}}
        fi

        mkdir -p {log}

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
                mkdir -p "$prokka_output_dir"

                prokka "$input_file" \
                    --outdir "$prokka_output_dir/${{basename_file_without_extension}}" \
                    --force \
                    --prefix "${{basename_file_without_extension}}" \
                    --kingdom "{organism_group}" \
                    &> "$log_file"

                cp "$prokka_output_dir/${{basename_file_without_extension}}/${{basename_file_without_extension}}.faa" "$output_file"

            elif [[ "$active_tool" == "orf-finder" ]]; then
                {orfFinder} -in "$input_file" -out "$output_file" -outfmt 0 &> "$log_file"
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
        mem_mb = 12000, 
    log:
        f'{log_dir}/1_rename_and_concatenate_proteomes.log'
    conda:
        f"{snakemake_envs}/general.yml" 
    shell:
        """
        {rename_proteomes} --proteome-files {params.proteome_path} > {output.fasta} 2> {log}
        """