# PloverPlacer

Places new virus genomes onto a backbone tree. It predicts their genes, clusters and places them into our gene trees, and then places the species into the species tree, reading their axonomy off that position. Essentially, GTDB-Tk-classify-style tool, but built from gene trees rather than a concatenated alignment.

Currently, it is hardcoded to only work on the 6,446-species Duplodnaviria backbone tree and associated gene trees / alignments.

## How it works

1. **Assign genes to families.** Each predicted protein is searched against 4,700 gene-family HMMs (`hmmsearch`); a protein joins its best family if E <= 1e-5 over >= 50% of the protein.
2. **Place each gene in its family tree.** Every family has a *species-scaled* gene tree: branch lengths are the species-tree path the reconciliation says that branch took, times the family's rate. `epa-ng` places the query gene in that tree, and the attachment point converts directly into a position on the species tree.
3. **Combine the genes into one position.** Genes are weighted by EPA-ng's likelihood weight, by how well they attach (pendant length, relative to the genome's best gene), and by whether they fall inside the genome's content group; the genome goes to the weighted geometric median of those positions. Disagreement between genes is reported as `spread`.
4. **Name it.** RED cut-offs (class 0.05, order 0.255, family 0.40, subfamily 0.65, genus 0.905) and the backbone's ICTV labels give a name per rank, or `NEW` where the genome branches off before any named group.
5. **ANI screen (optional).** A genome within 95% ANI of a backbone genome (over >= 60% of the
   query) simply inherits that genome's lineage, down to species.

## Install and run

It is a Snakemake workflow (Snakemake 7, as pinned by Plover), and it starts from **genome FASTA files** — gene prediction is the first step.

```bash
ls my_genomes/*.fna > genomes.txt
bin/plover-placer genomes.txt out_dir 16 --use-conda        # tools built from envs/
```

or call Snakemake directly, e.g. to submit to a cluster:

```bash
snakemake -s placement.smk --use-conda --profile pbs \
    --config genome_list=genomes.txt output_directory=out_dir max_chunks=100
```

`--use-conda` builds the three environments in `envs/` (prodigal-gv; hmmer + epa-ng + skani; python). Without it, put those tools on `PATH` yourself.

Config: `genome_list`, `output_directory` (both required), `max_chunks` (default 100), `ani_screen` (default true), `placer_data`.

Results land in `out_dir/placements_ani.tsv` (or `placements.tsv`): one row per genome with its position, RED, spread, confidence and a call per rank, plus `provenance.json` recording the code commit, the backbone fingerprint and the tool versions that produced them.

Roughly 2–3 CPU-seconds per genome end to end; about 4.5 GB per placement job, set by the largest gene family.

### Chunking

Each stage is split into `max_chunks` balanced chunks (default 100), padded so the DAG is static, as in Plover's own modules. The unit changes with the stage: **by genome** for gene prediction and the HMM search, **by gene family** for placement (a family too large for one job is cut into query ranges, so no single family sets the wall-clock), then **by genome** again for the placement step, which needs all of a genome's genes at once.

## Reference data — not yet distributable

**This cannot be run by anyone but its author yet.** `data/` is ~1.1 GB and is not in git; there is no download for it. Making it public (Zenodo or similar, with checksums and a fetch step) is a prerequisite for anyone else using this, and is tracked in GOALS.md.

`data/` holds the species tree and its RED values, the ICTV taxonomy of the backbone, the 4,700 family HMMs, and a prebuilt reference set per family (`data/refs/<family>/`: scaled tree, alignment, HMM, edge map). Point elsewhere with `PLACER_DATA=/path`, or override individual paths (`PLACER_REFS`, `PLACER_TAXONOMY`, …); see `placer/config.py`. `PLACER_BIN` sets where the external tools live.

## Accuracy (ICTV Taxonomy Challenge, Duplodnaviria)

Share of sequences given a name / share of those names that are right:

| rank | known species | novel genomes |
|---|---|---|
| Class | 99.7% / 100% | 89.5% / 100% |
| Order | 99.7% / 100% | 87% / 92% (n=15) |
| Family | 97.2% / 99.8% | 75% / 90% (n=69) |
| Genus | 98.7% / 98.1% | n=6 |
| Species | 84.5% / 93.6% | no species answers |

Verified against the challenge organisers' own scorer. Caveats: 83% of the known sequences have a >= 95% ANI match in the backbone, so that column largely measures reference lookup; the novel figures rest on very few sequences.

### Novel taxa (clade-holdout benchmark)

Removing a whole taxon from the backbone and re-placing its members -- 23 taxa, 2,460 genomes
(`tests/holdout_results.tsv`, run with `tests/run_holdout.sh Family|Genus|Order <taxon>`):

| rank | taxa | genomes | placed in the right neighbourhood | called new |
|---|---|---|---|---|
| Family | 15 | 479 | 80% | 95% |
| Genus | 5 | 514 | 94% | 84% |
| Order | 3 | 1,467 | 24% | 100% |

Novelty detection holds up everywhere (96% overall). Placement holds up at family and genus rank
and fails when a whole order is removed, because nothing related is left to attach to -- those
genomes pile onto a single arbitrary node. `spread` tells you which case you are in: placements with
spread < 1 are in the right neighbourhood 91% of the time, those with spread > 3 only 8%.

## Known limitations

- 62% of query proteins match no family; a genome with few placeable genes gets a weak placement.
- Taxa absent from the backbone can never be named.
- Placement is insertion-only: a query cannot split an existing clade.
- 40% of backbone genomes have no ICTV family, so `NEW` mixes "unnamed by ICTV" with "novel".
- The confidence tiers (`ok`, `low_evidence`, `scattered`) are not calibrated across datasets.
- Results are not yet exactly reproducible across chunkings: EPA-ng depends slightly on which queries are placed together (measured: up to 0.02 RED, one node moved in 20 genomes, no call changed). See GOALS.md.
- Duplodnaviria only: the backbone is the 6,446-species Duplodnaviria tree. Which backbone and code version produced a result is recorded in `provenance.json` next to the calls.

## Tests

```bash
bash tests/run_test.sh          # places 10 genomes, compares calls with tests/fixtures/expected_calls.tsv
```
