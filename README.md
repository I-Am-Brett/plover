# Plover

**Scalable inference of viral species trees using the coalescent method of phylogeny.**

Plover takes a set of genomes, works out which genes they share, builds a tree for each
of those gene families, and coalesces those gene trees into a single species tree.

![Plover pipeline: nucleotide genomes are passed through gene prediction, three-step gene
clustering, alignment, gene tree inference, and species tree inference](bin/Plover_Diagram.png)

Plover is free software under the [GNU General Public License v3.0](LICENSE).

---

## Contents

1. [How Plover works](#how-plover-works)
2. [Installation](#installation)
3. [Quick start](#quick-start)
4. [Writing a config file](#writing-a-config-file)
5. [Choosing the important options](#choosing-the-important-options)
6. [Outputs](#outputs)
7. [Running on a cluster](#running-on-a-cluster)
8. [Troubleshooting](#troubleshooting)
9. [How the wrapper works](#how-the-wrapper-works)

---

## How Plover works

| Step | Stage | Tools |
| ---- | ----- | ----- |
| 1 | **Input** — nucleotide genome files | `.fna` |
| 2 | **Gene prediction** — find protein-coding genes in each genome | Prodigal-gv (viruses) / Prokka (bacteria, plasmids) |
| 3 | **Gene clustering** — group genes into families, in three passes: amino acid sequence similarity, then tertiary protein structure similarity, then HMM profile similarity | MMseqs2 → Foldseek + ProstT5 → HMMER3 |
| 4 | **Gene alignment** — align each gene family and trim poorly aligned regions | FAMSA2 + BMGE |
| 5 | **Gene tree inference** — build a phylogeny for each gene family | IQ-TREE / FastTree |
| 6 | **Species tree inference** — reconcile the gene trees into one species tree | SpeciesRax |

Steps 3B and 3C (Foldseek and HMMER3) only run when `homology_search: full`, which is the
default. Setting `homology_search: fast` uses MMseqs2 alone — much quicker, less sensitive.

---

## Installation

**Prerequisites**

- Linux (x86-64)
- conda or mamba

**1. Clone the repository**

```bash
git clone https://github.com/I-Am-Brett/plover.git
cd plover
```

**2. Create the Plover environment**

```bash
conda env create -f plover_env.yml
conda activate plover
```

**3. Run setup**

```bash
./plover --setup
```

This downloads the **ProstT5 weights** via Foldseek (several GB — check you have the disk
space) into `external_tools/`. You only need to do this once per clone.

Setup also builds the conda environments into `conda_envs/` inside the Plover directory.
The first run takes a while; after that they are reused.

### What you need to submit to a cluster

Plover submits each step as a separate scheduler job. Three separate things have to be in
place. We've tried to make Plover as widely-accessible as possible, but we do use a specific HPC infrastructure. We outline below what is required. If you have any questions or concerns, please reach out and ask!

**1. The `plover` conda environment — on the submit node *and* inside every job.**

`conda activate plover` gives you Snakemake on the submit node. But each submitted job
*also* runs Snakemake, so Snakemake has to be on `PATH` inside the job too. The bundled
profiles handle this by exporting your environment to the job:

- **PBS** — `qsub -V` in `profiles/pbs/`. Without `-V` the job starts with a clean
  environment, cannot find Snakemake, and fails immediately.
- **SLURM** — `sbatch` exports your environment by default, so nothing extra is needed.

If your site forbids exporting the environment, activate it inside the job instead by
adding `conda activate plover` to your profile's jobscript.

**2. Your scheduler's own commands.** `qsub`/`qdel` for PBS, `sbatch`/`scancel` for SLURM.
These come from the cluster, not from conda.

**3. `mamba`, for building the per-rule environments.** All the profiles set
`conda-frontend: mamba` because the solves are much faster. `mamba` is included in
`plover_env.yml`, so activating the environment is enough. Change it to
`conda-frontend: conda` in your profile if you would rather not use mamba.

**Only for `profiles/mqsub/`:** that profile additionally needs `snakemake_mqsub`,
`snakemake_mqstat` and `mqsub` on your `PATH`. These are lab-internal tools — **not** a conda package and not installed by anything above. If `which snakemake_mqsub` comes back empty, use `profiles/pbs/` instead, which needs only plain `qsub`.

---

## Quick start

Plover needs a **config file** — a small YAML file describing your input genomes and where
to put the results. The smallest usable one:

```yaml
output_directory: /path/to/results
organism_group: viral
min_genes: 3
nucleotides:
  - /path/to/genome_one.fna
  - /path/to/genome_two.fna
  - /path/to/genome_three.fna
  - /path/to/genome_four.fna
```

Then run:

```bash
conda activate plover        # required — see Installation
/path/to/plover/plover --config my_config.yaml --cores 8
```

> **Note:** Plover takes **nucleotide** genomes and predicts genes from them itself.

### Try it on the bundled test case

A small worked example ships with the repository — 19 RNA phage genomes (Riboviria, class
Leviviricetes), about 14 KB in total:

```bash
conda activate plover
cd /path/to/plover
./plover --config tests/riboviria_test.yaml --cores 8
```

It writes to `plover_riboviria_test/`, and the tree lands in
`plover_riboviria_test/11_final_species_trees/`.

This is a **positive control** — the right answer is known in advance:

| Group | Genomes | Expectation |
| ----- | ------- | ----------- |
| Atkinsviridae | 13 | Monophyletic |
| Fiersviridae | 5 | Monophyletic |
| Steitzviridae (`BK014065`) | 1 | Should sit apart from both — the only order Timlovirales member, the rest are Norzivirales |

Full lineages for all 19 are in
[`tests/data/riboviria_taxonomy.tsv`](tests/data/riboviria_taxonomy.tsv), one row per
genome down to species, keyed by the same IDs that appear in Plover's trees. Use it to
check the result, or as a template for building a taxonomy file for your own data.

---

## Writing a config file

A config file is plain YAML. Every option goes on its own line as `key: value`, and the
genome list is one file per line, each prefixed with `- `.

### Required

| Option | Values | Description |
| ------ | ------ | ----------- |
| `output_directory` | path | Where all Plover results are written. Created if it doesn't exist. |
| `nucleotides` | list of paths | Your input genomes, one `.fna` per line. |
| `organism_group` | `bacteria`, `viral`, `plasmid` | What kind of organisms these are. `bacteria` and `plasmid` are treated the same internally. |
| `min_genes` | positive integer, or `all` | Minimum number of shared genes to keep for each pair of species. See [below](#min_genes) — this is the option worth thinking hardest about. |

### Optional

| Option | Values | Default | Description |
| ------ | ------ | ------- | ----------- |
| `gene_tree_tool` | `iqtree`, `fasttree`, `auto` | `iqtree` | Which tool builds gene trees. `auto` picks FastTree for alignments over ~0.5 MB and IQ-TREE for the rest. |
| `aligner` | `famsa`, `bratt` | `famsa` | How each gene family is aligned. `famsa` aligns whole proteins with FAMSA, then trims with BMGE. `bratt` aligns only the domain the family's genes share ([BRATT](https://github.com/I-Am-Brett/BRATT)). Needs `homology_search: full`. See [below](#aligner). |
| `bratt_max_short_residues` | integer ≥ 0 | `5` | With `aligner: bratt`, genes left with this many residues or fewer after trimming are removed (`0` keeps every gene). |
| `homology_search` | `full`, `fast` | `full` | `full` runs all three clustering passes. `fast` runs MMseqs2 only. **Cannot be changed between runs on the same output directory.** |
| `multi_copy_genes` | `true`, `false` | `true` | Whether to keep gene families where a species has more than one copy. Families with excessive multi-copy rates are filtered out either way. |
| `use_gpus` | `true`, `false` | `false` | Run the Foldseek structure search on GPUs. No effect under `homology_search: fast`. Only set this if GPUs are actually available. |
| `max_chunks` | positive integer | `100` | How many parallel jobs to split each chunked step into. Values above 4000 will warn — very high values slow the DAG build and can bottleneck cluster submission. I find 800 chunks works very well for large sets. |
| `max_cpus` | positive integer | `32` | Ceiling on threads any single rule will request. |
| `max_mem` | positive integer (GB) | `1000` | Ceiling on memory any single rule will request. |
| `mpi_launcher` | string | `mpiexec -np` | How to launch the SpeciesRax MPI job. The thread count is appended, giving `mpiexec -np 32 generax ...`. Set to `srun -n` on SLURM sites with tight MPI integration, or `""` to run with no launcher. |

---

## Choosing the important options

### `min_genes`

Plover deliberately does *not* build a tree for every gene family. Closely related species
share far more genes than distant ones, and most of those extra genes tell the same story
about how the species are related. At this point, building all of them costs runtime for very little extra signal.

Instead, Plover picks the gene families that cover the most pairs of species. `min_genes`
is the floor: the minimum number of shared gene families to retain for each pair.

It is **not** a total count of gene trees. If species A and C share 10 genes and species A
and B share 50, then `min_genes: 10` uses all 10 of the A–C genes *and* 10 of the A–B
genes — 20 gene trees, not 10.

Rules of thumb:

- **More genes is more signal, at the cost of runtime.**
- **To use every available gene**, set `min_genes: 999999` or a similar extremely large number. Plover keeps whatever is available when it can't reach the threshold, so this simply never stops early.

There is no universally right answer — it depends on your organisms.

### `gene_tree_tool`

IQ-TREE is more accurate and is the default. FastTree is much faster and is the better
choice for large datasets (>2000 species with well-conserved genes).

### `aligner`

Whole-protein alignments of distantly related genes are mostly gaps. Genes that share only
one domain end up side by side with long unaligned stretches, and trimming throws most of
those columns away. BRATT instead aligns every gene to the domain its family shares, with
`hmmalign` and the subfamily HMMs Plover already built during homology detection. It then
trims with BMGE (`-h 0.8 -g 0.8`, or `0.95` if `0.8` keeps nothing) and removes genes left
with almost no sequence.

What changes in the trees:

- **Some genes are left out.** A gene outside the family's main domain, or one left with
  `bratt_max_short_residues` residues or fewer after trimming, is not in the alignment or
  the tree. With `famsa`, every gene stays in.
- **Families BRATT cannot align** fall back to FAMSA → BMGE. They are listed in
  `6_alignments/bratt_fallback/`.

### `multi_copy_genes`

Excluding multi-copy genes rarely improves the final species tree, and for viruses it
severely limits how many genes are left to work with. The default (`true`, keep them) is
usually right.

We already remove gene families that have over (6 * the total number of species), anything less than that is fair game to Plover.

---

## Outputs

Everything lands under your `output_directory`, numbered in pipeline order:

| Path | Contents |
| ---- | -------- |
| `0_gene_prediction/` | Predicted genes per genome |
| `1_proteomes.fasta` | All predicted proteins, combined and renamed |
| `2_shared_genes_detection/` | MMseqs2, Foldseek/ProstT5 and HMMER3 clustering intermediates |
| `3_final_homolog_clusters.tsv` | Final gene family assignments |
| `4_reduce_gene_families/` | The gene presence/absence matrix and the pair-coverage selection |
| `5_chosen_shared_genes/` | The gene families actually taken forward |
| `6_alignments/` | FAMSA2 alignments. With `aligner: bratt`: BRATT's inputs (`bratt_inputs/`), untrimmed domain alignments and working files (`bratt/`), and the families that fell back to FAMSA (`bratt_fallback/`) |
| `7_alignment_trimming/` | Trimmed alignments, one `.bmge` per family (from either aligner) |
| `8_gene_trees/` | One tree per gene family |
| `9_gene_trees_clean/` | Validated and compressed gene trees |
| `10_species_tree_generation/` | SpeciesRax working files, per disjoint set |
| **`11_final_species_trees/`** | **The species trees** |
| `plover_metadata/` | Logs, benchmarks, run config, and completion markers |

Plover splits input into **disjoint sets** — groups of genomes with no shared genes
between them. Each set gets its own tree in `11_final_species_trees/`, because there is no
gene evidence to join them. A set with fewer than 4 species is skipped, and a note is left
in `10_species_tree_generation/<set>/not_enough_species_for_tree.txt`.

---

## Running on a cluster

Plover passes `--profile` straight through to Snakemake. Four worked examples ship with
the repository, and `--profile` accepts a directory path, so you can point at them
directly without installing anything under `~/.config/snakemake/`.

| Profile | For | Extra tooling needed | Status |
| ------- | --- | -------------------- | ------ |
| `profiles/local` | One machine or an interactive session | none | Fine |
| `profiles/mqsub` | PBS via the mqsub wrapper | `snakemake_mqsub`, `snakemake_mqstat`, `mqsub` | **For internal use only** |
| `profiles/pbs` | PBS / PBS Pro / OpenPBS with plain `qsub` | none | Untested |
| `profiles/slurm` | SLURM | none | Untested |

```bash
conda activate plover

# Single machine / interactive session
./plover --config my_config.yaml --profile profiles/local --cores 16

# PBS via mqsub (edit the queue name in the profile first)
./plover --config my_config.yaml --profile profiles/mqsub

# Plain PBS
mkdir -p plover_pbs_logs
./plover --config my_config.yaml --profile profiles/pbs

# SLURM
mkdir -p plover_slurm_logs
./plover --config my_config.yaml --profile profiles/slurm
```

> ⚠ **The `pbs` and `slurm` profiles are untested.** Plover is developed against
> `profiles/mqsub`. The other two are written from the resource contract below and
> standard `qsub`/`sbatch` syntax, but have not been run against a live scheduler. Submit
> one small job and inspect it before trusting a long run — a `--dry-run` does not
> exercise the scheduler at all.
>
> The `pbs` and `slurm` profiles also write scheduler logs into `plover_pbs_logs/` and
> `plover_slurm_logs/`; both `qsub` and `sbatch` fail if those directories do not already
> exist.

### The resource contract

If you are writing your own profile, these are the resources every Plover rule declares.
Map these four and your scheduler will work:

| Resource | Units | Notes |
| -------- | ----- | ----- |
| `threads` | count | Capped by the `max_cpus` config option (default 32). |
| `mem_mb` | **megabytes** | Mostly computed from input size, capped by `max_mem`. |
| `runtime` | **whole minutes** | Integers, e.g. `2880` for the 48-hour SpeciesRax step. `sbatch --time` accepts a bare integer as minutes. |
| `gpu` | count, `0` or `1` | Only ever `1` on the Foldseek structure-search rules, and only when `use_gpus: true`. |

### GPUs

Only the Foldseek rules request a GPU. To route them, add `--gres=gpu:{resources.gpu}` to
your submit command. Beware that some SLURM builds reject `--gres=gpu:0`, which every
other rule would send — if yours does, use a separate GPU profile or leave
`use_gpus: false` and run Foldseek on CPU.

### MPI

SpeciesRax is the only MPI step, and OpenMPI ships inside its conda environment, so
`mpiexec` works out of the box on a single node. If your site requires tight scheduler
integration, set `mpi_launcher: "srun -n"` in your Plover config.

### Resource expectations

Plover sizes most jobs from the input, so the numbers below are the ceilings it will ask
for rather than what it will typically use:

| Step | Time limit requested | Memory |
| ---- | -------------------- | ------ |
| Gene prediction | 6 h per chunk | 4 GB floor, scaled by chunk size |
| MMseqs2 clustering | 8 h | 8 GB floor, ~20× the proteome file |
| Foldseek search | 48 h | 16 GB floor |
| Gene alignment and trimming | 8-16 h per chunk | 4 GB floor |
| Gene tree inference | 16 h per chunk | 4 GB floor |
| SpeciesRax | 48 h | 32 GB floor, ~500× the gene matrix |

The two that dominate wall clock on a large dataset are the Foldseek structure search
(skip it with `homology_search: fast`) and SpeciesRax. `max_chunks` controls how finely
the chunked steps are split — raise it to get more parallelism out of a big cluster, but
see the note in the option table before going above a few thousand.

### Capping resources on mqsub sites

`--max-resources` caps what individual jobs may request. It is passed to the submission
wrapper via the `SNAKEMAKE_MQSUB_MAX_RESOURCES` environment variable and **only applies if
your profile uses `mqsub`**:

```bash
/path/to/plover/plover --config my_config.yaml --profile my_profile \
  --max-resources mem_mb=500000 runtime=2880
```

On other schedulers, cap resources with `max_cpus` and `max_mem` in the Plover config, or
with your profile's own limits.

Any argument Plover doesn't recognise is forwarded to Snakemake unchanged, so
`--rerun-incomplete`, `--keep-going` and friends all work.

---

## Troubleshooting

### LockException

```
Building DAG of jobs...
LockException:
Error: Directory cannot be locked. ...
```

Snakemake locks the output directory while it works. If Plover was killed while a job was
still running, the lock can be left behind. Clear it with:

```bash
/path/to/plover/plover --config my_config.yaml --unlock
```

Then run normally again.

### "`homology_search` has changed"

`homology_search` cannot change between runs against the same output directory — the
clustering results are not compatible. Either revert the setting or start in a fresh
`output_directory`.

Changing `aligner`, `gene_tree_tool`, `multi_copy_genes` or `organism_group` mid-run produces a warning rather than an error, but the results will be a mixture of both
settings. Starting fresh is safer.

---

## How the wrapper works

`plover` is a small bash wrapper around Snakemake. It exists so you don't have to remember
two arguments on every run.

Snakemake builds conda environments into the **current working directory** by default,
which means re-downloading and rebuilding them every time you run from somewhere new, and
cluttering your `conda info --envs` output. The wrapper always passes:

```
--use-conda --conda-prefix <plover directory>/conda_envs
```

so the environments are built once, inside the Plover directory, and reused.

To put them somewhere else, edit this line near the top of the `plover` script:

```bash
CONDA_PREFIX="$SCRIPT_DIR/conda_envs" ## EDIT ME IF HARD_CODED PATH IS WANTED
```

Or skip the wrapper and drive Snakemake yourself:

```bash
snakemake --snakefile /path/to/plover/snakemake_backend.smk \
  --configfile my_config.yaml \
  --use-conda --conda-prefix /path/to/conda/envs \
  --cores 8
```

---

## Licence

Copyright (C) 2024-2026 Brett Babec and contributors.

Plover is free software: you can redistribute it and/or modify it under the terms of the
GNU General Public License as published by the Free Software Foundation, either version 3
of the License, or (at your option) any later version.

Plover is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
See the [GNU General Public License](LICENSE) for more details.


---

## AI Declaration

ChatGPT was used during Plover's development to assist with coding (2024-early 2026).

Since ~May 2026, Claude has been used to help with Plover's coding and general maintenance.
