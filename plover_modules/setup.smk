from snakemake.workflow import workflow
import os

# Get the locations of Plover's' internal workflow directories

standalone = config.get('standalone', False)
if standalone:
    snakemake_dir = os.path.dirname(workflow.basedir)
    snakemake_envs = os.path.join(snakemake_dir, "envs")
    external_tools = os.path.join(snakemake_dir, "external_tools")
# Otherwise snakemake_envs and external_tools come from snakemake_backend.smk,
# which defines them before including this file.

rule all_setup:
    input:
        f'{external_tools}/done/orf_finder.done',
        f'{external_tools}/done/prostt5.done',
    output:
        touch(f'{external_tools}/done/setup.done'),

rule setup_orffinder:
    output:
        touch(f'{external_tools}/done/orf_finder.done'),
        f"{external_tools}/ORFfinder",
    shell:
        """
        mkdir -p {external_tools}
        wget -O {external_tools}/ORFfinder.gz https://ftp.ncbi.nlm.nih.gov/genomes/TOOLS/ORFfinder/linux-i64/ORFfinder.gz
        gunzip {external_tools}/ORFfinder.gz
        chmod +x {external_tools}/ORFfinder
        """

rule prostt5_download:
    output:
        touch(f'{external_tools}/done/prostt5.done'),
    conda:
        f"{snakemake_envs}/foldseek.yml"
    params:
        prostt5_folder = f"{external_tools}/prostt5",
    shell:
        """
        mkdir -p {params.prostt5_folder}
        foldseek databases ProstT5 {params.prostt5_folder}/weights {params.prostt5_folder}/download
        """