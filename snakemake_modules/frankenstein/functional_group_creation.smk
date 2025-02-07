rule group_species:
    input:
        matrix = config_input_matrix
    output:
        groups_csv = os.path.join(config_output_dir, "species_groups.csv")
    conda:
        "pypy"
    threads: 1
    resources:
        mem_mb = 4000
    benchmark:
        f'{Plover_dir}/'+'benchmarks/Raven/1_group_species.txt'
    shell:
        "pypy {group_species_py} --input {input.matrix} --output {config_output_dir}"

rule make_aai_db:
    input:
        proteomes = os.path.join(os.path.dirname(os.path.dirname(config_input_matrix)), "1_proteomes.fasta")
    output:
        aai_db = os.path.join(config_output_dir, "aai", "aai_db.dmnd")
    conda: 
        "BrettDiamond"
    threads: 1
    resources:
        mem_mb = 4000
    params:
        output_aai_folder =  os.path.join(config_output_dir, "aai")
    benchmark:
        f'{Plover_dir}/benchmarks/Raven/2_make_aai_db.txt'
    shell:
        "mkdir -p {params.output_aai_folder} && diamond makedb --in {input.proteomes} -d {output.aai_db}"

rule blastp:
    input:
        aai_db = os.path.join(config_output_dir, "aai", "aai_db.dmnd"),
        proteomes = os.path.join(os.path.dirname(os.path.dirname(config_input_matrix)), "1_proteomes.fasta")
    output:
        blastp_output = os.path.join(config_output_dir, "aai", "blastp_output.tsv")
    threads: 3
    resources:
        mem_mb = 64000
    conda:
        "BrettDiamond"
    benchmark:
        f'{Plover_dir}/'+'benchmarks/Raven/3_blastp.txt'
    shell:
        "diamond blastp -d {input.aai_db} -q {input.proteomes} --outfmt 6 -o {output.blastp_output} --threads {threads}"

rule identify_disjoints:
    input:
        blastp_output = os.path.join(config_output_dir, "aai", "blastp_output.tsv"),
        groups_csv = os.path.join(config_output_dir, "species_groups.csv"),
    output:
        disjoint_csv = os.path.join(config_output_dir, "aai", "disjoint.tsv")
    threads: 1
    resources:
        mem_mb = 12000
    conda:
        "pypy"
    benchmark:
        f'{Plover_dir}/'+'benchmarks/Raven/4_identify_disjoints.txt'
    shell:
        "pypy {identify_disjoints_py} --aai {input.blastp_output} --output {output.disjoint_csv} --groups {input.groups_csv}"