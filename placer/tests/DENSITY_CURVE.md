# Backbone density curve

**Question.** How much reference does PloverPlacer actually need? Placement works by finding
where a new genome fits among the ones already in the tree, so it should do better with more of
them — but nobody has measured how much better, or where the returns stop.

**Answer shape.** A curve: placement accuracy against backbone size, with the reference tree
rebuilt at each size. Plus a second panel that is probably the real finding — accuracy against
how closely related the *nearest surviving relative* is, which we already have strong evidence
matters more than the raw count.

Everything below runs on the current 6,446-species backbone and on the ~85,000-species one
without change; only the `LEVELS` need retuning.

---

## 1. The design decision: prune, don't re-infer

Reference trees are made by **pruning the full backbone**, not by inferring a new tree at each
size. Inferring a tree over more than ~1,500 species is a very long job, so this is also the only
affordable option — but it is the defensible one on its own merits:

| | what varies | what it measures |
|---|---|---|
| Prune the full tree | which species are **present** | effect of reference **sampling** |
| Re-infer at each size | species present **and** tree accuracy | sampling **confounded with** tree-estimation error |

The question is "how much reference coverage is needed", and pruning isolates exactly that.
Re-inference would mix in a second effect — a tree built from 1,500 taxa is a worse-estimated
tree independent of any placement — and the two could not be separated afterwards.

**The caveat goes in the thesis, in one sentence.** A pruned tree keeps the topology and branch
lengths that full taxon sampling bought, so the curve is an **upper bound** on what a genuinely
small backbone would give. Write it as: *"reference trees were obtained by pruning the full
backbone, so the curve isolates the effect of taxon sampling and does not include the additional
error a smaller tree would carry in its own topology."* This is the standard framing for a
rarefaction analysis.

**The control that closes the gap (one run).** Infer one tree from scratch at a size you can
afford (~1,500) and compare placement accuracy against the pruned tree at the same size. If they
agree, pruning is not flattering the result and the whole ladder inherits that. If they differ,
you have measured the size of the optimism and can report it as a correction. Either way the
caveat stops being a hand-wave and becomes a number.

---

## 2. Replication design

### The unit of replication is the taxon, not the genome

This is the single statistical point that matters. Genomes of one family succeed or fail
together: Pantevenvirales scored 355/355 and Crassvirales 0/143 **at the same backbone density**.
Treating 2,460 genomes from 23 taxa as 2,460 independent trials would produce confidence
intervals roughly 15× too narrow.

Consequences, all implemented in `density_aggregate.py`:

- accuracy is computed **within each taxon**, then averaged across taxa (the genome-weighted
  number is reported alongside, as a secondary figure — it is what a user experiences);
- confidence intervals come from a **cluster bootstrap that resamples taxa**, not genomes. With
  ten taxa those intervals are wide; that is the truth, not a defect;
- levels are compared **pairwise** — see below.

### Spend the budget on taxa, not on redraws

Two things are random: which species are kept, and which taxa are being placed. The second
dominates by an enormous margin (the 355/143 contrast above). So **three draws with ten query
taxa beats ten draws with three taxa**. Three replicate ladders is enough to show the band.

### Nested ladder, not independent draws

For each replicate, one seeded ordering of every backbone species is fixed, and level *k* keeps
the first `--keep` of that ordering. Every species kept at 1,000 is also kept at 2,000.

- Level-to-level differences are **paired**: "the same tree plus N more species", not two
  unrelated trees. Much tighter error bars.
- The curve is **monotone by construction**. If accuracy drops when species are *added*, that is
  a bug, not noise, and it shows up immediately.

Verified on the current data: 500 ⊂ 1,000 ⊂ 2,000 ⊂ 4,000 ⊂ full, and no query genome ever leaks
into a backbone.

### Batching the query taxa

Removing all query taxa at once would make the top of the ladder a 62% backbone, not a full one.
Query taxa are therefore split into disjoint batches, each removing ≤5% of the backbone, and each
batch gets its own build at each level. Within a batch, taxa may not be each other's sisters —
`pick_density_queries.py` enforces this — or they would hide each other's relatives.

The ordering is over *all* species and so is shared across batches: at a given (level, replicate)
every batch sees essentially the same backbone, and only the queried taxon differs.

### Recommended grid

| | |
|---|---|
| Query taxa | ~10, Family and Genus, chosen to **span** how many close relatives they have |
| Batches | 3, each ≤5% of the backbone |
| Levels | 5, geometric — the effect is log-shaped, so 500→1,000 matters far more than 4,000→6,446 |
| Replicates | 3 ladders at the subsampled levels; the top level has no randomness, so 1 |
| Cells | 3 × (1 + 4×3) = **39** |

A run of `pick_density_queries.py` on the 6,446 backbone gives 10 taxa / 527 genomes in three
batches of 2.6–3.0%, with sister-clade sizes spanning 1 to 687 genomes — which is exactly the
axis that has to be spanned for the curve to be informative.

---

## 3. What to record, beyond accuracy

**Usable families per level.** A family is unusable once it drops below 4 leaves. Measured on the
6,446 backbone:

| backbone | 500 | 1,000 | 2,000 | 4,000 | full |
|---|---|---|---|---|---|
| usable families | 964 | 1,587 | 2,612 | 3,747 | 4,671 |

At a third of the backbone the tool still has 56% of its families; at 8% of the backbone, 21%. Part of any
accuracy drop at low density is simply having less evidence to vote with, and that has to be
visible as its own number rather than hidden inside the accuracy. `build_density.py` writes it to
`density.json` and it is carried through to the curve.

**Two accuracies, never conflated.**

- *right neighbourhood* — topological, cut-off free: did the genome land next to its relatives?
- *correct rank called* — depends on the RED cut-offs, which **drift** as the tree is pruned,
  because removing deep lineages changes every node's relative depth.

Report both. If only the second moves, the finding is about cut-offs, not about placement.

**Distance to the nearest surviving relative.** Computed per query genome by multi-source
breadth-first search from the retained leaves over the full tree. This is the second panel's
x-axis, and the hypothesis is that it collapses the three replicate curves onto one line. If it
does, the finding is that *coverage near the query* is what matters, not the size of the
reference — which is the practically useful statement, and it generalises past this dataset.

---

## 4. Two traps already paid for

Both were hit while building the clade-holdout benchmark; they are recorded in
`score_holdout.py` and re-implemented correctly here.

1. **References can never be reused across a prune.** A family's reference stores its routes as
   *node indices into the species tree*, and pruning renumbers every node. Symlinking a prebuilt
   reference into a pruned data directory silently corrupts every result (it crashed on
   Anamaviridae only by luck). `build_density.py` symlinks the *reconciliations* and lets the
   references rebuild.
2. **Branch-length distance is unusable on this tree.** Root-to-tip lengths span 2.4 to 13.1, so
   a query attaching at the base of a long-branched clade is "further" from its own relatives
   than from an unrelated genome in a shallower clade nearby — a placement sitting exactly inside
   the correct clade scored as far away. Scoring counts **nodes**.

One thing differs from the holdout scorer and matters at low density: a holdout keeps the rest of
the backbone, so a taxon's true sister clade always survives. Here most of the backbone is gone
and the sister clade may be gone with it, so the climb up the tree continues until it reaches an
ancestor whose non-query descendants include a **retained** genome. The target is always "the
nearest relatives that still exist", which is the only question a sparse reference can be asked.

---

## 5. How to run it

Set once:

```bash
export PLACER_RECONCILIATIONS_SOURCE=/path/to/reconciliations   # full-backbone reconciliations
export BACKBONE_GENOME_DIR=/path/to/backbone/fastas
export CORES=8 CHUNKS=20
```

Then:

```bash
cd ~/git/plover/placer

# 1. choose and batch the query taxa (fast; inspect queries/manifest.tsv before going on)
python3 tests/pick_density_queries.py --n-taxa 10 --batches 3 --out tests/density/queries

# 2. time ONE cell before launching the ladder
bash tests/run_density.sh tests/density/queries/batch_1.txt 2000 1 \
     tests/density/work tests/density/raw.tsv

# 3. the full ladder, in the background (resumable: finished cells are skipped)
LEVELS="500 1000 2000 4000 999999" SEEDS="1 2 3" \
  nohup bash tests/run_density_all.sh tests/density/queries \
        tests/density/work tests/density/raw.tsv > tests/density/ladder.log 2>&1 &

# 4. the curve, the paired tests, the second panel and the calibration input
python3 tests/density_aggregate.py tests/density/raw.tsv \
        --out-prefix tests/density/density
```

A level ≥ the backbone size means "no subsampling" and reproduces the plain clade holdout, so
`999999` is the top of the ladder whatever the backbone size. Each cell writes a `.done` marker,
so an interrupted ladder resumes where it stopped.

**On the 85,000 backbone**, change only `LEVELS` — geometric again, e.g.
`LEVELS="1000 4000 16000 64000 999999"` — and re-run `pick_density_queries.py` against the new
taxonomy, since the eligible taxa will be different. Nothing else needs touching.

---

## 6. Files

| file | what it does |
|---|---|
| `pick_density_queries.py` | chooses query taxa spanning the connectedness axis, splits them into disjoint batches |
| `build_density.py` | builds one backbone: queries removed, remainder subsampled along the nested ladder |
| `run_density.sh` | one cell — build, place, score; writes a `.done` marker |
| `run_density_all.sh` | the whole grid, resumable, with an ETA |
| `score_density.py` | appends one row **per genome** to the raw table; aggregates nothing |
| `density_aggregate.py` | the curve, paired level tests, the nearest-relative panel, per-taxon detail, and the calibration input |

`score_density.py` deliberately writes raw per-genome rows. The same table feeds both the density
curve and the confidence calibration (its `spread` and `right` columns are exactly the
calibration's inputs), so the two sections of the chapter cannot disagree with each other.
