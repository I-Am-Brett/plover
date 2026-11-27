# PloverPlacer — place new phage genomes on the Duplodnaviria backbone and read off their taxonomy.
#
#   snakemake -s placer/placement.smk --use-conda --cores 16 \
#       --config genome_list=my_genomes.txt output_directory=out
#
# config:
#   genome_list       file listing genome FASTA paths (one per line)        [required]
#   output_directory  where results go                                      [required]
#   max_chunks        number of chunks per stage (default 100, as Plover)
#   ani_screen        true/false — run skani against the backbone (default true)
#   placer_data       reference data directory (default <placer>/data)
#
# Chunking follows Plover: exactly max_chunks files per stage, padded with empty ones, so the DAG
# is static. The unit changes with the stage — by genome for prediction and the HMM search, by gene
# family (large families split into query ranges) for placement, then back to whole genomes for the
# placement step itself, which needs every gene of a genome at once.
import os

placer_dir = os.path.abspath(os.path.dirname(workflow.snakefile))
scripts = f"{placer_dir}/placer"
envs = f"{placer_dir}/envs"

genome_list = os.path.abspath(config["genome_list"])
output_directory = os.path.abspath(config["output_directory"])
placer_data = os.path.abspath(config.get("placer_data", f"{placer_dir}/data"))
max_chunks = int(config.get("max_chunks", 100))
ani_screen = str(config.get("ani_screen", "true")).lower() in ("true", "1", "yes")

done_dir = f"{output_directory}/placer_metadata/done"
log_dir = f"{output_directory}/placer_metadata/logs"
benchmarks_dir = f"{output_directory}/placer_metadata/benchmarks"
os.environ.setdefault("PLACER_DATA", placer_data)


def mem_from_input(wildcards, input, per_mb, floor):
    """scale memory with the chunk's input size, like Plover's get_mem_mb_chunk"""
    size_mb = sum(os.path.getsize(f) for f in input if os.path.exists(f)) / 1e6
    return int(max(floor, size_mb * per_mb))


rule all:
    input:
        f"{output_directory}/placements.tsv" if not ani_screen else f"{output_directory}/placements_ani.tsv",
        f"{output_directory}/provenance.json",


# ---------------------------------------------------------------- 0. chunk the genomes
rule placer_genome_chunks:
    input:
        genome_list = genome_list,
    output:
        chunks = expand(f"{output_directory}/0_gene_prediction/chunks/chunk_{{n}}.txt", n=range(max_chunks)),
        done = touch(f"{done_dir}/0_gene_prediction/chunks.done"),
    conda: f"{envs}/placer_python.yml"
    threads: 1
    resources: mem_mb = 2000, runtime = 30,
    params: out = f"{output_directory}/0_gene_prediction/chunks",
    log: f"{log_dir}/0_gene_prediction/make_chunks.log"
    benchmark: f"{benchmarks_dir}/0_make_genome_chunks.txt"
    shell:
        "python {scripts}/chunking.py genomes --input {input.genome_list} --output {params.out} "
        "--max-chunks {max_chunks} &> {log}"


# ---------------------------------------------------------------- 1. gene prediction (prodigal-gv)
rule placer_gene_prediction:
    input:
        chunk = f"{output_directory}/0_gene_prediction/chunks/chunk_{{chunk}}.txt",
    output:
        faa = f"{output_directory}/0_gene_prediction/proteins/chunk_{{chunk}}.faa",
        done = touch(f"{done_dir}/0_gene_prediction/prediction_{{chunk}}.done"),
    conda: f"{envs}/placer_prodigal.yml"
    threads: 1
    resources:
        mem_mb = lambda wildcards, input: mem_from_input(wildcards, input, 20, 2000),
        runtime = 720,
    log: f"{log_dir}/0_gene_prediction/prediction_{{chunk}}.log"
    benchmark: f"{benchmarks_dir}/1_gene_prediction/{{chunk}}.txt"
    shell:
        r"""
        mkdir -p $(dirname {output.faa}) $(dirname {log})
        : > {output.faa}
        # empty (padded) chunk: nothing to do
        if [[ ! -s {input.chunk} ]]; then exit 0; fi
        while read -r f; do
            g=$(basename "$f"); g=${{g%.*}}
            tmp=$(mktemp)
            prodigal-gv -i "$f" -p meta -a "$tmp" -o /dev/null -q 2>> {log}
            awk -v g="$g" '/^>/{{n++; print ">" g "_" n; next}} {{print}}' "$tmp" >> {output.faa}
            rm -f "$tmp"
        done < {input.chunk}
        """


# ---------------------------------------------------------------- 2. assign genes to families
rule placer_hmmsearch:
    input:
        faa = f"{output_directory}/0_gene_prediction/proteins/chunk_{{chunk}}.faa",
    output:
        assignments = f"{output_directory}/1_family_assignment/chunk_{{chunk}}.tsv",
    conda: f"{envs}/placer_placement.yml"
    threads: 4
    resources: mem_mb = 8000, runtime = 1440,
    params: hmm = f"{placer_data}/family_hmms/all_families.hmm",
    log: f"{log_dir}/1_family_assignment/chunk_{{chunk}}.log"
    benchmark: f"{benchmarks_dir}/2_family_assignment/{{chunk}}.txt"
    shell:
        r"""
        mkdir -p $(dirname {output.assignments}) $(dirname {log})
        if [[ ! -s {input.faa} ]]; then
            printf 'protein\tgenome\tfamily\tbitscore\tevalue\tprotein_coverage\n' > {output.assignments}
            exit 0
        fi
        hmmsearch --cpu {threads} --noali -E 1e-3 --domE 1e-3 -Z 7000000 --domZ 7000000 \
            --domtblout {output.assignments}.domtbl -o /dev/null {params.hmm} {input.faa} 2>> {log}
        python {scripts}/assign_families.py {output.assignments}.domtbl - {output.assignments} &>> {log}
        gzip -f {output.assignments}.domtbl
        """


rule placer_merge_assignments:
    input:
        expand(f"{output_directory}/1_family_assignment/chunk_{{n}}.tsv", n=range(max_chunks)),
    output:
        assignments = f"{output_directory}/assignments.tsv",
        ids = f"{output_directory}/genome_ids.txt",
        proteins = f"{output_directory}/proteins.faa",
    conda: f"{envs}/placer_python.yml"
    threads: 1
    resources: mem_mb = 4000, runtime = 120,
    params: prot_dir = f"{output_directory}/0_gene_prediction/proteins",
    shell:
        r"""
        awk 'FNR==1 && NR!=1 {{next}} {{print}}' {input} > {output.assignments}
        awk -F'\t' 'NR>1 {{print $2}}' {output.assignments} | sort -u > {output.ids}
        cat {params.prot_dir}/chunk_*.faa > {output.proteins}
        """


# ---------------------------------------------------------------- 3. place genes (chunked by family)
rule placer_family_chunks:
    input:
        assignments = f"{output_directory}/assignments.tsv",
    output:
        chunks = expand(f"{output_directory}/2_placement/chunks/chunk_{{n}}.txt", n=range(max_chunks)),
        done = touch(f"{done_dir}/2_placement/chunks.done"),
    conda: f"{envs}/placer_python.yml"
    threads: 1
    resources: mem_mb = 4000, runtime = 60,
    params: out = f"{output_directory}/2_placement/chunks",
    log: f"{log_dir}/2_placement/make_chunks.log"
    benchmark: f"{benchmarks_dir}/3_make_family_chunks.txt"
    shell:
        "python {scripts}/chunking.py families --input {input.assignments} --output {params.out} "
        "--max-chunks {max_chunks} &> {log}"


rule placer_place:
    input:
        chunk = f"{output_directory}/2_placement/chunks/chunk_{{chunk}}.txt",
        assignments = f"{output_directory}/assignments.tsv",
        proteins = f"{output_directory}/proteins.faa",
    output:
        done = touch(f"{done_dir}/2_placement/place_{{chunk}}.done"),
    conda: f"{envs}/placer_placement.yml"
    threads: 1
    resources: mem_mb = 6000, runtime = 2880,     # one EPA-ng job; the largest family needs ~4.5 GB
    params: run_dir = f"{output_directory}/2_placement/run",
    log: f"{log_dir}/2_placement/place_{{chunk}}.log"
    benchmark: f"{benchmarks_dir}/3_placement/{{chunk}}.txt"
    shell:
        r"""
        mkdir -p $(dirname {log})
        if [[ ! -s {input.chunk} ]]; then exit 0; fi
        CHUNK_FILE={input.chunk} python {scripts}/place_families.py \
            {input.assignments} {input.proteins} {params.run_dir} 0 1 &> {log}
        """


# ---------------------------------------------------------------- 4. combine (back to genomes)
rule placer_combine:
    input:
        placed = expand(f"{done_dir}/2_placement/place_{{n}}.done", n=range(max_chunks)),
        assignments = f"{output_directory}/assignments.tsv",
        ids = f"{output_directory}/genome_ids.txt",
    output:
        placements = f"{output_directory}/placements.tsv",
    conda: f"{envs}/placer_python.yml"
    threads: 1
    resources: mem_mb = 8000, runtime = 240,      # ~126 MB fixed + ~36 kB per genome
    params: run_dir = f"{output_directory}/2_placement/run",
    log: f"{log_dir}/3_combine.log"
    benchmark: f"{benchmarks_dir}/4_combine.txt"
    shell:
        "python {scripts}/combine.py {input.assignments} {params.run_dir} {input.ids} {output.placements} &> {log}"


# ---------------------------------------------------------------- 5. ANI screen (optional)
rule placer_ani_screen:
    input:
        placements = f"{output_directory}/placements.tsv",
        genome_list = genome_list,
    output:
        placements = f"{output_directory}/placements_ani.tsv",
    conda: f"{envs}/placer_placement.yml"
    threads: 8
    resources: mem_mb = 16000, runtime = 240,
    params:
        backbone = f"{placer_data}/backbone_genomes.txt",
        skani = f"{output_directory}/4_ani/skani.tsv",
    log: f"{log_dir}/4_ani_screen.log"
    benchmark: f"{benchmarks_dir}/5_ani_screen.txt"
    shell:
        r"""
        mkdir -p $(dirname {params.skani}) $(dirname {log})
        skani dist --ql {input.genome_list} --rl {params.backbone} -m 200 -t {threads} --min-af 30 \
            -o {params.skani} &> {log}
        python {scripts}/ani_screen.py {params.skani} {input.placements} {output.placements} &>> {log}
        """


# ---------------------------------------------------------------- provenance
rule placer_provenance:
    output:
        f"{output_directory}/provenance.json",
    conda: f"{envs}/placer_python.yml"
    threads: 1
    resources: mem_mb = 2000, runtime = 30,
    shell:
        "python {scripts}/provenance.py {output} --data {placer_data} --code {placer_dir}"
