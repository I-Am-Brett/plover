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

- [ ] `envs/pypy.yml` — **13 rules depend on this**, and it needs a decision first.
      `~/e/pypy` is PyPy 3.9 with the entire scientific stack **pip-installed** on top:
      pandas 2.1.4, polars 1.12.0, tqdm 4.66.4, biopython 1.84, ete3 3.1.3, numpy 1.26.4,
      scipy 1.12.0 — none of it in `conda-meta`, so `conda env export` does not capture it.
      Four rules (`reduce_cluster_count_choosing`, `explode_chosen_genes`,
      `prepare_plm_clusters`, `reformat_clusters`) run scripts importing those packages.
      Either reproduce it faithfully (conda `pypy` + a pinned `pip:` block) or consolidate
      onto CPython in one `envs/plover_scripts.yml` shared with the `pandas` rule.
- [x] `envs/foldseek.yml` — 5 rules — `foldseek=10.941cd33`
- [x] `envs/pythonhmmer.yml` — 4 rules — `hmmer=3.4`, `famsa=2.4.1`, `parallel`
      (no Python in this env despite the name; its rules only call binaries)
- [x] `envs/prokka.yml` — 1 rule — `prokka=1.14.6`, `prodigal-gv=2.11.0`, `parallel`
- [x] `envs/generax-v2.0.4.yml` already existed; its 4 directives now point at it
- [x] `plover_modules/setup.smk` now derives `snakemake_envs` in standalone mode so
      `plover --setup` and the included path both resolve env files the same way
- [ ] `envs/pandas.yml` — 1 rule — blocked on the interpreter decision below
- [ ] `envs/plover.yml` — 2 rules say `"Plover"`; both are the rooting rules that depend
      on the missing `testing/rooting.smk` (one is entirely commented out), so this is
      really a Phase 3 problem. The env itself is only `python` + `muscle`, and neither
      rule uses either — they shell out to `snakemake`, which isn't in the env

Author these by hand with **version-level pins, not build strings**. Do not paste
`conda env export` output: the existing ymls are pinned to exact builds
(`iqtree=2.2.6=h21ec9f0_0`), which is linux-64-only and breaks as builds age out of
conda-forge.

### Repoint the directives

- [ ] `plover_modules/gene_cluster_reduction.smk` — lines 41, 63
- [ ] `plover_modules/gene_prediction.smk` — lines 8, 39
- [ ] `plover_modules/homology_detection.smk` — line numbers shifted after the EMPATHI
      removal; re-derive with the grep below (12 sites remain in this file)
- [ ] `plover_modules/setup.smk` — line 35
- [ ] `plover_modules/species_tree_generation.smk` — lines 32, 126
- [ ] `plover_modules/species_tree_generation_submodules/progressive_subtrees.smk` —
      lines 7, 39, 59, 79, 98, 134, 157, 175, 202, 258
- [ ] `plover_modules/species_tree_generation_submodules/speciesrax_only.smk` — line 49
- [ ] Verify none are left: the command below should return nothing

```bash
grep -rn -A1 '^\s*conda:' plover_modules/ snakemake_backend.smk \
  | grep -E '"[^/{]+"$'
```

### Clean up `envs/`

- [ ] Strip the trailing `prefix: /home/n10461116/e/...` line from all 13 existing ymls
      (`sed -i '/^prefix:/d' envs/*.yml`) — conda ignores it, but it leaks your paths
- [ ] Remove or justify the ymls no referenced by any rule: `alerax-v1.0.yml`,
      `assess_clusters.yml`, `iqtree-v2.2.2.9.yml`, `mafft-v7.520.yml`,
      `nuc_id_to_taxonomy.yml`, `old_generax-v2.0.4.yml`, `plot_species_tree.yml`,
      `tax2tree.yml`

---

## Phase 3 — Untracked files and hardcoded paths

### Missing file

- [ ] `testing/rooting.smk` is invoked by `progressive_subtrees.smk:89` but `testing` is
      excluded by `.gitignore:163`, so it has never been committed. Move it to
      `plover_modules/rooting.smk` and track it — or delete the rule if it's dead
- [ ] Review the rest of `testing/` for anything else the workflow depends on
- [ ] **Delete `plover_modules/speciesrax.smk`** — it is dead code and already broken:
      nothing includes it (`species_tree_generation.smk:85` includes the different
      `speciesrax_only.smk`), and its two script paths point at `bin/speciesrax/`, a
      directory that does not exist. Its `test_monophyleticity` rule is the last remaining
      reference to the deleted `taxonomies` file
- [ ] Once moved, replace the absolute `-s /home/.../testing/rooting.smk` with
      `{workflow.basedir}`-relative

### Absolute paths in tracked code

- [ ] `plover_modules/homology_detection.smk:6` — `empathi_models_folder` hardcoded to
      `/home/n10461116/git/empathi/models`; make it a config key or setup-time download
- [ ] `progressive_subtrees.smk:89` — hardcoded `--profile aqua`; inherit the user's
      profile instead
- [ ] `progressive_subtrees.smk:186-187` — same, in commented-out lines; delete them
- [ ] `bin/species_tree_generation/disco_lrm_vs_species.py:164-170` — defaults point at
      your DISCO and woodpecker checkouts; make them required args or config
- [ ] `bin/species_tree_generation/fast_jaccard.py:9` — module-level call against three
      paths under `~/work/Brett/`; this **executes on import**. Wrap in
      `if __name__ == '__main__':` with argparse, or delete the file if it was scratch work
- [ ] `simulations/simulations.smk` — lines 16, 33, 56, 94, 95 reference the ALF binary and
      scripts under `~/work/Brett/`. Simplest honest fix: move `simulations/` out of the
      repo, or mark it clearly as unsupported internal tooling
- [ ] Final sweep returns nothing:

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
