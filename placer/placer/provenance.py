#!/usr/bin/env python3
"""Record what produced a set of calls: code version, reference data, and tool versions.

Written next to the results so a placements file can always be traced back to a backbone and a
commit. usage: provenance.py <out.json> --data <data dir> --code <placer dir>"""
import argparse, hashlib, json, os, subprocess, sys


def run(cmd):
    try:
        return subprocess.run(cmd, shell=True, capture_output=True, text=True, timeout=60).stdout.strip() or None
    except Exception:
        return None


def digest(path, n=8):
    """cheap fingerprint of a reference file: size + first and last 1 MB"""
    h = hashlib.sha256()
    size = os.path.getsize(path)
    h.update(str(size).encode())
    with open(path, "rb") as fh:
        h.update(fh.read(1 << 20))
        if size > 1 << 21:
            fh.seek(-(1 << 20), os.SEEK_END)
            h.update(fh.read())
    return h.hexdigest()[:16]


a = argparse.ArgumentParser()
a.add_argument("out"); a.add_argument("--data", required=True); a.add_argument("--code", required=True)
a = a.parse_args()
tree = os.path.join(a.data, "species_tree", "output_rooted.treefile")
refs = os.path.join(a.data, "refs")
prov = {
    "tool": "PloverPlacer",
    "code": {
        "path": a.code,
        "git_commit": run(f"git -C {a.code} rev-parse HEAD"),
        "git_describe": run(f"git -C {a.code} describe --tags --always --dirty"),
    },
    "backbone": {
        "data_dir": a.data,
        "species_tree": tree,
        "species_tree_fingerprint": digest(tree) if os.path.exists(tree) else None,
        "n_backbone_genomes": sum(1 for _ in open(os.path.join(a.data, "backbone_genomes.txt")))
                              if os.path.exists(os.path.join(a.data, "backbone_genomes.txt")) else None,
        "n_gene_families": len(os.listdir(refs)) if os.path.isdir(refs) else None,
        "taxonomy_fingerprint": digest(os.path.join(a.data, "tables", "taxonomy.tsv"))
                                if os.path.exists(os.path.join(a.data, "tables", "taxonomy.tsv")) else None,
    },
    "red_cutoffs": {"class": 0.05, "order": 0.255, "family": 0.40, "subfamily": 0.65, "genus": 0.905},
    "tools": {t: run(f"{c}") for t, c in (("prodigal-gv", "prodigal-gv -v 2>&1 | head -1"),
                                          ("hmmsearch", "hmmsearch -h | sed -n 2p"),
                                          ("epa-ng", "epa-ng --version 2>&1 | head -1"),
                                          ("skani", "skani --version 2>&1 | head -1"),
                                          ("python", "python --version"))},
}
with open(a.out, "w") as fh:
    json.dump(prov, fh, indent=2)
print("wrote", a.out)
