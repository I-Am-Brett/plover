# Changelog

All notable changes to Plover are recorded here.

This project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- `aligner: bratt`: aligns each gene family to the domain its genes share with BRATT,
  reusing the subfamily HMMs and HMMER hits from homology detection, instead of aligning
  whole proteins with FAMSA. Needs `homology_search: full`. Families BRATT cannot align fall
  back to FAMSA → BMGE. `famsa` stays the default.
- `bratt_max_short_residues` (default 5).

## [0.1.0]

First release intended for use outside its original machine. The bulk of this work was
making Plover installable and runnable by someone other than its author.

### Added

- GPL-3.0 licence.
- Pipeline diagram and a rewritten README: installation, a worked minimal config, full
  required/optional option tables with defaults, an outputs map, cluster guidance and
  troubleshooting.
- `plover_env.yml`, pinning Snakemake to `>=7.30,<8` and Python to `>=3.9,<3.12`. The
  `plover` wrapper checks both at startup and refuses to run outside those ranges. The
  Python pin matters: 3.12 changed f-string tokenisation (PEP 701) and Snakemake 7 rebuilds
  each workflow file from its token stream, so on 3.12+ every `{expression}` in an f-string
  comes back space-padded, corrupting every path the workflow builds.
- Four example Snakemake profiles: `profiles/local/`, `profiles/mqsub/` (PBS via the
  mqsub wrapper, what Plover is developed against), `profiles/pbs/` (plain `qsub`) and
  `profiles/slurm/`. The `pbs` and `slurm` profiles are written from Plover's resource
  contract but have not been validated against a live scheduler.
- A README section spelling out what cluster submission needs: the `plover` environment on
  the submit node *and* inside every job (hence `qsub -V`), the scheduler's own commands,
  `mamba` for the per-rule solves, and the `hpc_scripts` tools that only `profiles/mqsub/`
  requires.
- `mpi_launcher` config option (default `mpiexec -np`) so the SpeciesRax MPI launcher can
  be changed to `srun -n` or removed entirely.
- Bundled test case: 19 Riboviria genomes in `tests/data/riboviria/`, full ICTV lineages in
  `tests/data/riboviria_taxonomy.tsv`, and a runnable `tests/riboviria_test.yaml`. It is a
  positive control — Atkinsviridae and Fiersviridae should each be monophyletic, with
  `BK014065` sitting apart from both.
- Environment files for every workflow step. Previously most rules named a conda
  environment that existed only on the author's machine.
- `plover --version`, `CITATION.cff` and this changelog.

### Changed

- Gene prediction is now driven by `organism_group` alone: `prodigal-gv` for viruses,
  `prokka` otherwise.
- Plover's own Python scripts run under CPython 3.11 rather than PyPy 3.9. The PyPy
  environment carried its scientific stack as pip installs, which could not be reproduced
  portably.
- Gene trees are made binary by `bin/gene_tree_prediction/make_trees_binary.py` (ete3)
  instead of an R script using ape's `multi2di`. R is no longer a dependency at all. A
  trifurcating root is still left alone, matching ape's `is.binary()`, so unrooted trees
  are not silently rooted, and internal node labels are treated as opaque strings so
  IQ-TREE's combined `SH-aLRT/UFboot` labels (e.g. `78.1/78`) survive.
- `runtime` resources are whole minutes rather than strings like `"8h"`, which only
  converted on some Snakemake versions.
- The `gpus` resource is now `gpu`, matching Snakemake's naming.
- All environment files use version-level pins instead of exact build strings, and no
  longer reference the Anaconda `defaults` channel.

### Fixed

- A relative `output_directory` produced a dangling `3_final_homolog_clusters.tsv`
  symlink. The link is written inside the output directory but pointed at a path relative
  to it, so it resolved to `<output_dir>/<output_dir>/...`. `output_directory` is now
  resolved to an absolute path. `symlink_mmseqs2` also now declares the symlink as an
  output, as `symlink_full` already did, so Snakemake notices if it goes missing.

- `--dry-run` aborted before listing any jobs. The memory- and thread-sizing helpers called
  `os.path.getsize` on files that do not exist during a dry run; they now fall back to
  their defaults.
- `min_genes: all` was accepted by the config validator and then rejected by argparse.
  It now works, and non-positive values are rejected rather than silently accepted.

### Removed

- The divide-and-conquer species tree path, which was unreachable — nothing included it.
  Plover does default SpeciesRax only.
- The rooting step, which shelled out to a file that was never committed.
- EMPATHI integration, DISCO and LRM tooling, `simulations/`, and the `hosts`, `markers`
  and `gene_prediction_tool` config options.
- ORFfinder, including its setup download.
- The `--output-summary` progress dashboard and `snakemake_summary_output.py`. Plover now
  always shows Snakemake's own output.
- The `outgroup` config option. It was only ever recorded and warned about — nothing in
  the workflow consumed it, and the command it built was never used.
- 18 `bin/` scripts no rule invoked, 10 unused environment files, and the `configs/`
  directory of run configs pointing at the author's filesystem.
