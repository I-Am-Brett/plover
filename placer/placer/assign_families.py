"""Assign each query protein to its best family: hmmsearch hits with E <= 1e-5 covering
>= 50% of the protein (calibrated on held-out backbone genomes); best sequence bit score wins."""
import glob, sys
from collections import defaultdict

E_MAX, COV_MIN = 1e-5, 0.5
domtbls, genome_list, out = sys.argv[1], sys.argv[2], sys.argv[3]  # genome_list: file of genome ids, or "-" for all
hits = defaultdict(dict)
for f in glob.glob(domtbls):
    for line in open(f):
        if line.startswith("#"):
            continue
        x = line.split()
        prot = x[0]
        fam = x[3].replace("family_", "")
        h = hits[prot].setdefault(fam, dict(E=float(x[6]), score=float(x[7]), tlen=int(x[2]), iv=[]))
        h["iv"].append((int(x[19]), int(x[20])))


def cov(iv, L):
    iv.sort(); tot = 0; cs = ce = None
    for s, e in iv:
        if cs is None or s > ce + 1:
            if cs is not None:
                tot += ce - cs + 1
            cs, ce = s, e
        else:
            ce = max(ce, e)
    return (tot + (ce - cs + 1 if cs is not None else 0)) / L


keep = {l.strip() for l in open(genome_list)} if genome_list != "-" else None
n = 0
with open(out, "w") as fh:
    fh.write("protein\tgenome\tfamily\tbitscore\tevalue\tprotein_coverage\n")
    for prot, fams in hits.items():
        g = prot.rsplit("_", 1)[0]
        if keep is not None and g not in keep:
            continue
        best = None
        for fam, h in fams.items():
            c = cov(h["iv"], h["tlen"])
            if h["E"] <= E_MAX and c >= COV_MIN and (best is None or h["score"] > best[1]):
                best = (fam, h["score"], h["E"], c)
        if best:
            fh.write(f"{prot}\t{g}\t{best[0]}\t{best[1]}\t{best[2]:.2e}\t{best[3]:.3f}\n")
            n += 1
print("assigned proteins:", n)
