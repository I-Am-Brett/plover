# Plover release-readiness checklist

Goal: a stranger can `git clone`, follow the README, and run Plover to completion on the
bundled test data without touching anything under `/home/n10461116`.

Phases 1–4 are the difference between *unrunnable* and *runnable*.
Phases 5–7 are the difference between *runnable* and *someone succeeds without emailing you*.

---

## Phase 1 — Legal and repo weight — **DONE**

- [x] Licence: GPL-3.0 chosen; canonical 674-line `LICENSE` added
- [x] Licence notice added to the top and bottom of `README.md`
- [x] `taxonomies` (21 KB) and `taxonomies2` (74 MB) deleted, along with the
      `taxonomies` variable in `snakemake_backend.smk`
- [x] The 7 modified tracked files committed as one commit (`34bdd2d`,
      checkpoints → static chunk rules)
- [ ] **Still open:** decide the fate of the `Alternative_matrix_subset_clusters` branch
      (merge or delete) — your call, not something to guess at
- [ ] **Optional:** `.git` is still 48 MB because the `taxonomies2` blob remains in
      history. `git filter-repo` would drop it to a few MB but rewrites every SHA, so Ben
      and any other clone must re-clone. Not done — coordinate first.

---

## Phase 2 — Conda environments (the main blocker)

31 `conda:` directives name an environment that exists only in your own conda install.
Each needs an `envs/*.yml` in the repo and the directive changed to
`f"{snakemake_envs}/<name>.yml"`.

(The 32nd, `empathi_env`, is gone — EMPATHI has been removed entirely, see below.)

### Author the missing env files

- [x] `envs/plover_scripts.yml` — replaces both `pypy` (13 rules) and `pandas` (1 rule).
      **PyPy has been dropped in favour of CPython 3.11.** `~/e/pypy` was PyPy 3.9 with the
      whole scientific stack pip-installed on top (invisible to `conda env export`), which
      would have meant shipping a `pip:` block that builds wheels against PyPy on the
      user's machine. All `pypy` shell invocations are now `python`.
      Packages pinned from what the scripts actually import: biopython, ete3, networkx,
      numpy, pandas, polars, scipy, tqdm.
      **Watch for:** the 13 rules lose the PyPy JIT. If any of the big cluster-processing
      scripts turn out to be materially slower, that's why.
- [x] `envs/foldseek.yml` — 5 rules — `foldseek=10.941cd33`
- [x] `envs/pythonhmmer.yml` — 4 rules — `hmmer=3.4`, `famsa=2.4.1`, `parallel`
      (no Python in this env despite the name; its rules only call binaries)
- [x] `envs/prokka.yml` — 1 rule — `prokka=1.14.6`, `prodigal-gv=2.11.0`, `parallel`
- [x] `envs/generax-v2.0.4.yml` already existed; its 4 directives now point at it
- [x] `plover_modules/setup.smk` now derives `snakemake_envs` in standalone mode so
      `plover --setup` and the included path both resolve env files the same way
- [x] `envs/pandas.yml` — folded into `plover_scripts.yml`
- [x] `envs/plover.yml` — not needed; both `"Plover"` rules were the rooting rules and
      have been deleted (Phase 3). One `"Plover"` directive survives in
      `simulations/simulations.smk`, which is unsupported and slated for removal

Author these by hand with **version-level pins, not build strings**. Do not paste
`conda env export` output: the existing ymls are pinned to exact builds
(`iqtree=2.2.6=h21ec9f0_0`), which is linux-64-only and breaks as builds age out of
conda-forge.

### Repoint the directives

- [x] All 31 directives in the workflow proper now point at an env file in `envs/`
- [x] Verified: no bare-name `conda:` directive remains outside `simulations/`
- [x] All four env files solve-tested against conda-forge + bioconda from a clean index
- [x] Verified: no bare-name `conda:` directive remains anywhere

```bash
grep -rn -A1 '^\s*conda:' plover_modules/ snakemake_backend.smk \
  | grep -E '"[^/{]+"$'
```

### Clean up `envs/`

- [x] Stripped the trailing `prefix: /home/n10461116/e/...` line from all 13 existing ymls
- [x] `envs/prostt5.yml` untracked (accidental wildcard add) and gitignored
- [x] Removed the 10 ymls no rule referenced. `envs/` is now exactly the 11 environments
      the workflow uses
- [x] Moved the 18 unreferenced `bin/` scripts to
      `/home/n10461116/git/A-better-place/plover_bin/`

---

## Phase 3 — Untracked files and hardcoded paths

### Missing file — **DONE**

- [x] Rooting removed outright rather than recovered. `speciesrax_backbone_root` and
      `speciesrax_subclades_root` deleted; the DAG now runs on SpeciesRax's own
      `inferred_species_tree.newick`. `testing/rooting.smk` is no longer referenced
- [x] Deleted `plover_modules/speciesrax.smk` (dead, and pointed at a non-existent
      `bin/speciesrax/`)
- [x] Deleted the divide-and-conquer path entirely: `progressive_subtrees.smk` plus its
      four subclade scripts and `constraint_solver.py`. Plover is default SpeciesRax only
- [x] Deleted DISCO (`disco_lrm_vs_species.py`), LRM (`lrm_category_stats.py`,
      `plot_lrm_boxplot_significance.R`), `fast_jaccard.py` and `simulations/`
- [x] Renamed the last divide-and-conquer residue: `--frankenstein-folder` is now
      `--sets-folder`

### Absolute paths in tracked code

- [x] `plover_modules/homology_detection.smk:6` — went with the EMPATHI removal
- [x] `progressive_subtrees.smk` — the hardcoded `--profile aqua` lines went with the
      rooting rules
- [x] `disco_lrm_vs_species.py`, `fast_jaccard.py` and `simulations/` all deleted
- [x] **Only `configs/` still holds site paths.** Everything under `bin/`,
      `plover_modules/` and `snakemake_backend.smk` is clean — see Phase 5
- [x] **Final sweep returns nothing.** No tracked file outside this checklist contains a
      site path:

```bash
git ls-files | xargs grep -nIE '/home/n10461116|/work/microbiome|/mnt/hpccs01|/pkg/cmr'
```

---

## Phase 4 — EMPATHI removal — **DONE**

EMPATHI has been removed entirely rather than made optional.

- [x] Deleted `bin/homology_detection/prepare_empathi_inputs.py`,
      `bin/homology_detection/filter_clusters_by_empathi.py`,
      `bin/homology_detection/empathi_categories.csv`
- [x] Deleted `bin/species_tree_generation/consolidate_gene_tree_lrm.py` (its two required
      arguments were both EMPATHI outputs; not referenced by any rule)
- [x] Removed rules `prepare_empathi_exclusion_inputs`, `run_empathi`,
      `apply_empathi_exclusion` from `homology_detection.smk` (105 lines)
- [x] Removed the 4 EMPATHI path variables at the top of `homology_detection.smk`,
      including the hardcoded `/home/n10461116/git/empathi/models`
- [x] Removed the `exclude_empathi` branch from `determine_homology_detection_target`
- [x] Removed all `exclude_empathi` config handling from `snakemake_backend.smk`
      (validation, change-detection warning, config.txt write, startup print)
- [x] Verified: `git grep -i empathi` returns nothing

Note this also cleared the `empathi_env` conda directive and one of the two GPU-consuming
rules, so `use_gpus` now only affects the foldseek PLM search.

---

## Phase 5 — Example configs and test data — **DONE**

- [x] Removed `configs/` and `draft.yaml`
- [x] Removed the unusable `.faa` claudivirus proteomes
- [x] Added `tests/data/riboviria/` — 19 RNA phage genomes (14 KB), recovered from the
      Oct 2024 positive-control run
- [x] Added `tests/data/riboviria_taxonomy.tsv` — full ICTV lineages for all 19
- [x] Added `tests/riboviria_test.yaml`, a runnable config with relative paths
- [x] Fixed outgroup validation, which compared the outgroup against file paths and so
      could never match the documented organism-name form

---

## Phase 6 — Documentation — **MOSTLY DONE**

- [x] Installation section written: prerequisites, clone, `./plover --setup`, and what
      setup downloads (ORFfinder ~25 MB, ProstT5 weights several GB)
- [x] Pipeline diagram embedded (`bin/Plover_Diagram.png`); the placeholder is gone
- [x] Usage example replaced with a working minimal config
- [x] All 15 config options documented, split into required and optional tables with
      defaults — `max_cpus`, `max_mem`, `hosts` and `markers` were previously undocumented
- [x] Outputs section added, mapping every numbered folder and explaining disjoint sets
- [x] Cluster guidance added (`--profile` is bring-your-own, `--max-resources` is mqsub)
- [x] Troubleshooting added (LockException, `homology_search` change)
- [x] `old_README.md` deleted, its min_genes / tool-choice / wrapper prose folded in
- [x] Updated for the hosts/markers, ORFfinder and `gene_prediction_tool` removals
- [ ] `CITATION.cff` and a version string (`plover --version`)

---

## Phase 7 — The acceptance gate

Everything above is predicted from reading the code. This is what confirms it.

Test data now exists, so this is unblocked. `./plover --config tests/riboviria_test.yaml`
is the run to make, and it is a positive control: Atkinsviridae and Fiersviridae should
each come out monophyletic with `BK014065` as the outgroup.

- [ ] Clone fresh from GitHub into an empty directory, as a new user would
- [ ] Run `./plover --setup` with a **fresh** `--conda-prefix` (not the existing
      `conda_envs/`, which is 15 pre-built envs that would mask missing yml files)
- [ ] Run `./plover --config tests/riboviria_test.yaml` end-to-end and check the result
      against `tests/data/riboviria_taxonomy.tsv`
- [ ] Confirm nothing under `/home/n10461116` was read or written during the run —
      e.g. run it with a bind-mount/`PATH` that excludes your homedir, or audit the
      resolved conda env paths afterwards
- [ ] Ideally: have someone else in the lab do the above on their own account, cold, with
      only the README

---

## Phase 8 — After it works

- [ ] **`min_genes: all` is broken.** `snakemake_backend.smk` explicitly accepts the
      string `"all"`, but it is passed straight to `subset_clusters.py --min-covers`,
      which declares `type=int` — so argparse rejects it. Either implement it or drop the
      branch. The README documents the working workaround (a very large integer) instead
- [ ] **Fix `--dry-run`, which currently crashes.** After the DAG builds successfully,
      Snakemake dies in `dag.stats()` with
      `TypeError: '>' not supported between instances of 'TBDString' and 'int'`.
      Pre-existing (reproduced on `34bdd2d`), and it blocks using `--dry-run` as a CI
      check. Suspect the trailing commas on `threads: 1,` / `threads: min(2, max_cpus),`
      in `homology_detection.smk`, which make those values tuples
- [ ] `.github/workflows/` with at least a Snakemake `--lint` and a `--dry-run` on the
      example config
- [ ] A real test runner under `tests/` (currently data only, no tests)
- [ ] `CHANGELOG.md`
- [ ] Tag `v0.1.0` and cut a GitHub release
- [ ] Fill in the repo description/topics on GitHub


---

## Phase 9 — Portability to other clusters — **DONE**

- [x] `runtime` converted from strings (`"8h"`) to whole minutes (`480`) across all 30
      rules. The strings only became minutes on new enough Snakemake; on 7.3.7 they stayed
      strings and Aqua's `snakemake_mqsub` would fail on `math.ceil(runtime / 60)`
- [x] `gpus` resource renamed to `gpu`
- [x] `mpi_launcher` config option added (default `mpiexec -np`, use `srun -n` on SLURM)
- [x] `profiles/local/` and `profiles/slurm/` shipped as worked examples
- [x] `plover_env.yml` added, pinning `snakemake >=7.30,<8`
- [x] The 7 legacy env files rewritten with version-level pins, `defaults` channel dropped
- [x] All 11 env files + `plover_env.yml` solve-tested from a clean index
- [x] README documents the four-resource contract, GPU/MPI notes and per-step expectations
- [ ] **Validate `profiles/slurm/config.yaml` on a real SLURM cluster.** Written from the
      resource contract and standard sbatch syntax, never executed against a scheduler
- [ ] Port to Snakemake 8/9 (executor plugins replaced `--cluster`) — the pin is a
      stopgap, not a fix

---

## Orphans — resolved

The 18 `bin/` scripts no rule invoked were moved to
`/home/n10461116/git/A-better-place/plover_bin/`, with a README recording where each came
from. `make_gene_matrix.py` was **copied** rather than moved — it is still live in Plover
(imported by `annotate_tree.py` and `identify_disjoint_species.py`) and was duplicated only
so `disjoint_checker.py` still runs in its new home.

Every tracked file under `bin/` and `envs/` is now referenced by the workflow.
