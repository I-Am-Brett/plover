"""Where PloverPlacer finds its reference data and the external tools it calls.

Defaults are self-contained: everything lives under <package>/data. Override any of them with
environment variables, e.g. PLACER_DATA=/scratch/placer_data, PLACER_BIN=/opt/conda/envs/x/bin.
"""
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.environ.get("PLACER_DATA", os.path.join(ROOT, "data"))

SPECIES_TREE = os.environ.get("PLACER_SPECIES_TREE", os.path.join(DATA, "species_tree", "output_rooted.treefile"))
SPECIES_RED = os.environ.get("PLACER_SPECIES_RED", os.path.join(DATA, "species_tree", "output_rooted_red.tsv"))
IQTREE_REPORT = os.environ.get("PLACER_IQTREE_REPORT", os.path.join(DATA, "species_tree", "output.iqtree"))
TAXONOMY = os.environ.get("PLACER_TAXONOMY", os.path.join(DATA, "tables", "taxonomy.tsv"))
REFS = os.environ.get("PLACER_REFS", os.path.join(DATA, "refs"))                     # per-family reference sets
FAMILY_HMMS = os.environ.get("PLACER_FAMILY_HMMS", os.path.join(DATA, "family_hmms", "all_families.hmm"))
TABLES = os.path.join(DATA, "tables")
FAM_SIZES = os.path.join(TABLES, "fam_sizes.txt")
FAM_MAP = os.path.join(TABLES, "gene_families_map.csv")                              # gene -> family membership
CONTENT_GROUPS = os.path.join(TABLES, "content_groups.tsv")
CONTENT_CACHE = os.path.join(TABLES, "content_cache.pkl")
TRANSFER_PROPENSITY = os.path.join(TABLES, "family_transfer_propensity.tsv")
SPECIFICITY = os.path.join(TABLES, "family_specificity.tsv")
# reconciliations are only needed to build a family's reference set from scratch; the shipped data
# has all 4,675 families prebuilt, so this is normally unused
RECONCILIATIONS = os.environ.get("PLACER_RECONCILIATIONS", os.path.join(DATA, "reconciliations"))

BIN = os.environ.get("PLACER_BIN", "")            # directory holding hmmalign/hmmbuild/hmmsearch/epa-ng; "" = $PATH


def tool(name):
    return os.path.join(BIN, name) if BIN else name


def check(paths=("SPECIES_TREE", "TAXONOMY", "REFS", "FAMILY_HMMS")):
    missing = [(k, globals()[k]) for k in paths if not os.path.exists(globals()[k])]
    if missing:
        raise SystemExit("missing reference data (set PLACER_DATA):\n" + "\n".join(f"  {k}: {v}" for k, v in missing))
