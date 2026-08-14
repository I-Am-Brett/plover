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
- [ ] Verify none are left: the command below should return nothing

```bash
grep -rn -A1 '^\s*conda:' plover_modules/ snakemake_backend.smk \
  | grep -E '"[^/{]+"$'
```

### Clean up `envs/`

- [x] Stripped the trailing `prefix: /home/n10461116/e/...` line from all 13 existing ymls
- [x] `envs/prostt5.yml` untracked (accidental wildcard add) and gitignored
- [ ] Remove or justify the 10 ymls no rule references: `alerax-v1.0.yml`,
      `assess_clusters.yml`, `iqtree-v2.2.2.9.yml`, `mafft-v7.520.yml`,
      `monophyletic_tester.yml`, `nuc_id_to_taxonomy.yml`, `old_generax-v2.0.4.yml`,
      `plot_species_tree.yml`, `subset_clusters.yml`, `tax2tree.yml`
- [ ] Decide on the 18 `bin/` scripts no rule invokes (see "Orphans" at the bottom)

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
- [ ] Final sweep returns nothing (currently returns only `configs/`):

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

## Phase 5 — Example configs and test data

- [ ] `git rm` the run configs that point at colleagues' paths: `configs/big1.yaml`,
      `configs/big2_prodigal.yaml`, `configs/6_3species_per_genus.yaml`,
      `configs/7_plasmids_galah1.yml`, `configs/8_plasmids_galah1_not_top1000.yml`,
      `configs/family_derep.yaml`, `configs/salasmaviridae.yaml`
      (~2.4 MB of `/work/microbiome/msingle/rossenzhao/...`)
- [ ] Add `configs/example_claudivirus.yaml` using the 7 tracked `tests/data/claudivirus/`
      files with **relative** paths and a `./plover_output` output directory
- [ ] Add a second example showing the optional keys in use (gpu, chunking, outgroup)
- [ ] Confirm `tests/data/claudivirus/` is genuinely enough for an end-to-end run

---

## Phase 6 — Documentation

`README.md` currently says **"Installation guide: TBD."** — that alone stops adoption.

- [ ] Write the Installation section: prerequisites (conda/mamba, minimum Snakemake
      version), clone, `./plover --setup`
- [ ] Document what `--setup` downloads and its disk cost: ORFfinder from NCBI (~25 MB) and
      ProstT5 weights via foldseek (several GB)
- [ ] Replace the `INSERT FIGURE IMAGE HERE` placeholder at `README.md:14` with
      `bin/Plover.png`
- [ ] Fix the usage example at `README.md:24` — it points at
      `plover/test/31_riboviria.yaml`, which does not exist
- [ ] Add the 5 undocumented config keys to the table: `max_cpus`, `max_mem`, `hosts`,
      `markers`, `exclude_empathi` (workflow reads 17 keys, table documents 11)
- [ ] Add an **Outputs** section mapping the output directory — currently a user who
      finishes a run has no idea what they're looking at
- [ ] Add cluster-execution guidance: `--profile` is bring-your-own, `--max-resources`
      targets mqsub specifically
- [ ] Add rough runtime/resource expectations for a small and a large input
- [ ] Delete or archive `old_README.md`
- [ ] Add `CITATION.cff` and a version string somewhere (`plover --version`)

---

## Phase 7 — The acceptance gate

Everything above is predicted from reading the code. This is what confirms it.

- [ ] Clone fresh from GitHub into an empty directory, as a new user would
- [ ] Run `./plover --setup` with a **fresh** `--conda-prefix` (not the existing
      `conda_envs/`, which is 15 pre-built envs that would mask missing yml files)
- [ ] Run the claudivirus example config end-to-end
- [ ] Confirm nothing under `/home/n10461116` was read or written during the run —
      e.g. run it with a bind-mount/`PATH` that excludes your homedir, or audit the
      resolved conda env paths afterwards
- [ ] Ideally: have someone else in the lab do the above on their own account, cold, with
      only the README

---

## Phase 8 — After it works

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

## Orphans — no rule invokes these

Left in place deliberately: they may be useful analysis tooling rather than dead weight,
and that's your call, not a mechanical one. `make_gene_matrix.py` is NOT in this list —
`annotate_tree.py` and `identify_disjoint_species.py` both import it.

- [ ] `bin/misc/` — `Asterpro_Setup.py`, `compare_trees.py`, `concatenate_alignments.py`,
      `concatenate_sequences.py`, `copy_orfs.py`, `decompose_into_single_copy.py`,
      `explode_clusters.py`, `extract_species_list.py`, `find_disjoint_species.py`,
      `find_ideal_concatenate_seqs.py`, `generate_speciesrax_families.py`
- [ ] `bin/species_tree_generation/` — `calculate_red.py`, `disjoint_checker.py`,
      `fix_branch_lengths.py`, `monophyletic_tester.py`, `speciesrax_branch_lengths.py`,
      `taxon_concordance_score.py`
- [ ] `bin/homology_detection/make_supercluster_rep_fastas.py`

If they stay, they need a `bin/README.md` saying they are standalone helpers rather than
part of the workflow — otherwise a new user reads them as broken pipeline code.
