# PloverPlacer — open goals

Things the tool needs before its numbers can be relied on by other people. Ordered by how much
they change what we can claim.

## 1. Reproducibility: placements must not depend on batching

**The problem.** Running the same 20 genomes alone and as part of a 13,596-genome run does not give
identical results. Measured on 2026-09-23: positions differ by up to 0.02 RED and 0.5 spread, and 1
of 20 genomes moved by one node (8288 -> 8287). No taxonomy call changed, but that is luck rather
than design. The cause is EPA-ng: results depend a little on which queries are placed together.

**Why it matters.** The Snakemake workflow chunks queries by cost, so chunk boundaries move when
`max_chunks` changes or when a different set of genomes is submitted. A user re-running the same
genomes with different `--cores` could get a different answer. That has to be either removed or
bounded and stated.

**What to do.**
- Reproduce it deliberately: place one family's queries in several batch sizes and compare the
  jplace output, isolating whether the difference is in EPA-ng's preplacement heuristic, its
  dynamic chunking (`--chunk-size`), or in `hmmalign` on different query sets.
- If it is EPA-ng's heuristic, test `--no-heur-preplacement` (slower, exhaustive) and see whether
  results become batch-independent and how much run time that costs.
- If it cannot be removed, fix the query chunking so it depends only on the query set, never on
  `max_chunks` or worker count, and document the tolerance (e.g. "positions reproducible to
  +/- 0.02 RED; calls identical in N/N tested genomes").

## 2. A clade-holdout benchmark for novel genomes  -- BUILT, first results in

**The problem.** Every claim about novel genomes rests on the ICTV challenge's expert set: 15
sequences with an order, 69 with a family, 6 with a genus. That is far too few to support the
MetaVR novelty numbers (about 31% of vOTUs looking like new orders or families).

**What it does.** `tests/run_holdout.sh <rank> <taxon>` removes *every* genome of a taxon from the
backbone -- species tree, taxonomy, content groups, family map, reconciliations -- re-places its
members, and scores them with `tests/score_holdout.py`. Leave-one-species-out cannot answer this,
because the species' relatives remain in the tree.

**Results (2026-09-23, 23 taxa, 2,460 genomes).** "Right neighbourhood" = the placement lands
inside the held-out taxon's true sister clade or within 3 nodes of it. Per-taxon numbers are in
`tests/holdout_results.tsv`.

| rank | taxa | genomes | right neighbourhood | called new |
|---|---|---|---|---|
| Family | 15 | 479 | 382 (80%) | 453 (95%) |
| Genus | 5 | 514 | 483 (94%) | 432 (84%) |
| Order | 3 | 1,467 | 355 (24%) | 1,467 (100%) |
| **total** | **23** | **2,460** | **1,220 (50%)** | **2,352 (96%)** |

Recognising novelty is reliable at every scale: 96% of held-out genomes are called `NEW` rather than
borrowing an existing name. Placement is good at family and genus rank and collapses at order rank,
for a reason worth stating plainly: removing a whole order removes the only relatives there were.
Pantevenvirales survives (355/355, scattered over 19 parts of the tree) because its sister lineages
remain. Crassvirales and Autographivirales do not -- and they fail in the same shape. All 143
Crassvirales genomes land on one 2-tip node, 29 nodes from the one surviving crAss-like genome; 969
Autographivirales land on 11 nodes, 542 of them on a single 2-tip node. That is not 143 or 969
independent answers, it is one arbitrary attractor hit repeatedly once the signal is gone.

**Spread predicts whether a placement can be trusted** -- pooled over all 2,460 genomes:

| spread | genomes | in the right neighbourhood |
|---|---|---|
| < 1 | 841 | 768 (91%) |
| 1-2 | 400 | 280 (70%) |
| 2-3 | 336 | 98 (29%) |
| > 3 | 883 | 74 (8%) |

This is the calibration the confidence tiers have been missing (item 3 below), and it is what a de
novo workflow should triage on: spread > 3 means "no idea", not "basal".

**Known gap: genus-rank novelty.** Tequatrovirus places perfectly (82/82) but 0/82 are called new --
every one inherits an existing genus name. The 0.905 genus RED cut-off is too permissive, and this
is the failure mode that matters most for counting novel genera in MetaVR.

**Two traps this benchmark already fell into, both fixed; do not reintroduce them.**
- *Reference sets cannot be reused across a holdout.* A family's reference stores its routes as node
  indices into the species tree, and pruning renumbers every node, so a symlinked reference silently
  contributes positions for the wrong nodes. `build_holdout.py` now symlinks the *reconciliations*
  and lets each reference be rebuilt against the pruned tree, on demand.
- *Neighbourhood must be scored topologically.* Branch-length distance is unusable here: root-to-tip
  lengths span 2.4 to 13.1, so a query attaching at the base of a long-branched clade sits further
  from every one of its own relatives than from an unrelated genome in a shallower clade. A scorer
  built on it called placements sitting *inside* the correct clade "far away". Scoring by parent
  rank is just as bad, because a phage family's parent order is usually unnamed.

**Still to do.** The clade holdouts now cover 23 taxa (8 Family, 5 Genus, 2 Order, and the rest)
and the `CG_CONSTRAIN` A/B has been re-run on the fixed references (125/151 on, 111/151 off).
What remains is to run the same machinery at a range of backbone *sizes*: how much reference does
placement actually need, and does accuracy track the size of the tree or the closeness of the
nearest surviving relative? The protocol, the replication design and the scripts are ready and
wait only on the 85,000-species backbone -- see `tests/DENSITY_CURVE.md`.

## 3. Smaller, but needed

- **Gene family coverage.** 62% of query proteins match no family. Expanding families (MetaVR
  clusters, structure search) is the largest single lever on novel genomes.
- **Calibrated confidence.** The `ok` / `low_evidence` / `scattered` tiers are uncalibrated and
  shift between versions; on MetaVR "scattered" fires for 91% of genomes. Replace with a measure
  tied to a measured accuracy.
- **A single naming rule.** Pinned taxa, RED cut-offs and the fallback vote can disagree. Replace
  all three with one rule: cut the tree at the rank's RED cut-off, name the group the genome falls
  in by its majority ICTV name.
- **Reference data distribution.** `data/` is ~1.1 GB and cannot go in git; it needs a download
  step with checksums before anyone else can run this.
