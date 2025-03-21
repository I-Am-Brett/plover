create_orf_chunks = f'{snakemake_dir}/predict_genes/create_orf_chunks.py'
orfFinder = f'{snakemake_dir}/predict_genes/ORFfinder'
rename_proteomes = f'{snakemake_dir}/predict_genes/rename_proteomes.py'
filter_orfs_py = f'{snakemake_dir}/predict_genes/overlapping_orfs.py'


checkpoint make_orf_chunks:
    input:
        nucleotides
    output:
        orf_chunks_folder = directory(f'{output_directory}/0_orfs/chunks'),
    conda:
        f"{snakemake_envs}/general.yml"
    threads: 1
    resources:
        mem_mb = 10000
    params:
        orfs_folder = f'{output_directory}/0_orfs',
        nucleotides_list = f'{output_directory}/nucleotide_list.txt'
    log:
        f'{output_directory}/'+'logs/0_orfs/make_chunks.log'
    shell:
        "python {create_orf_chunks} --input {params.nucleotides_list} --output {params.orfs_folder} &> {log}"

def detect_orf_chunks(wildcards):
    checkpoint_output = checkpoints.make_orf_chunks.get(**wildcards).output[0]
    if organism_group == 'virus':
        orf_chunks = expand(f"{output_directory}/done/0_orfs/orf_finder_" + "{orf_chunk}.done", orf_chunk = glob_wildcards(os.path.join(checkpoint_output, "{orf_chunk}")).orf_chunk)
    else:
        orf_chunks = expand(f"{output_directory}/done/0_orfs/prokka_" + "{orf_chunk}.done", orf_chunk = glob_wildcards(os.path.join(checkpoint_output, "{orf_chunk}")).orf_chunk)
    return [orf_chunk for orf_chunk in orf_chunks if orf_chunk != '.snakemake_timestamp']


##### ORF FINDER #####
rule make_orfs_orffinder:
    input:
        orf_chunks_files = f"{output_directory}/0_orfs/chunks/" + "{orf_chunk}"
    output:
        done=touch(f'{output_directory}/done/0_orfs/orf_finder_'+'{orf_chunk}.done'),
    conda:
        "prokka"
    threads: 1
    resources:
        mem_mb = 8000
    params:
        orfs_folder = directory(f'{output_directory}/0_orfs'),
    shell:
        """
        export LD_LIBRARY_PATH=$HOME/local/lib:${{LD_LIBRARY_PATH:-}}
        export PATH=$HOME/local/bin:${{PATH:-}}

        cat {input.orf_chunks_files} | parallel -j1 '
        input_file={{}}
        basename_file_without_extension=$(basename "{{}}" .fna) 
        output_file_p="{params.orfs_folder}/proteins/${{basename_file_without_extension}}.faa"
        {orfFinder} -in "$input_file" -out "$output_file_p" -outfmt 0
        '
        """

rule make_orfs_prokka:
    input:
        orf_chunks_files = f"{output_directory}/0_orfs/chunks/" + "{orf_chunk}"
    output:
        done=touch(f'{output_directory}/done/0_orfs/prokka_'+'{orf_chunk}.done'),
    conda:
        "prokka"
    threads: 1
    resources:
        mem_mb = 8000
    params:
        orfs_folder = directory(f'{output_directory}/0_orfs'),
    shell:
        """
        mkdir -p {params.orfs_folder}/proteins
        mkdir -p {params.orfs_folder}/prokka

        cat {input.orf_chunks_files} | parallel -j1 '
        input_file={{}}
        basename_file_without_extension=$(basename "{{}}" .fna)  # Or change extension based on your file format
        cp_output_file="{params.orfs_folder}/proteins/${{basename_file_without_extension}}.faa"
        prokka "$input_file" --outdir {params.orfs_folder}/prokka/${{basename_file_without_extension}} --force --prefix ${{basename_file_without_extension}} --kingdom Viruses
        cp {params.orfs_folder}/prokka/${{basename_file_without_extension}}/${{basename_file_without_extension}}.faa $cp_output_file
        '
        """

rule orfs_done:
    input:
        detect_orf_chunks
    output:
        touch(f'{output_directory}/done/0_orfs.done')

rule rename_and_concatenate_proteomes:
    input:
        f'{output_directory}/done/0_orfs.done'
    output:
        fasta=f'{output_directory}/1_proteomes.fasta',
        done=touch(f'{output_directory}/done/1_proteomes.fasta.done'),
    params:
        proteome_path = f'{output_directory}/0_orfs/proteins',
    resources:
        mem_mb = 12000, #Bacilli used ~4GB so this is overkill but at least it won't crash
    log:
        f'{output_directory}/'+'logs/1_rename_and_concatenate_proteomes.log'
    conda:
        f"{snakemake_envs}/general.yml" 
    shell:
        """
        {rename_proteomes} --proteome-files {params.proteome_path} > {output.fasta} 2> {log}
        """