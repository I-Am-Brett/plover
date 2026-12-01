#!/usr/bin/env python3
"""Align clusters with the domain method, one after the other (every cluster
the same way):

  1. Domain families (domain_families.py) from the clustering's local HMMER
     hits between the cluster's MMseqs2 subfamilies; a cluster of ONE
     subfamily is one family whose domain is the subfamily's whole HMM (the
     clustering's; built from its own genes only if the clustering has none).
  2. The MAIN family (most genes) is aligned with hmmalign (domain_hmm.py:
     subfamily quality check + split, domain HMM, rescue). Genes outside it
     are not in the cluster's alignment.
  3. BMGE -h 0.8 -g 0.8; -h 0.95 -g 0.95 only if 0.8 keeps nothing.
  4. Genes left with <= --max-short-residues residues are removed (0: none);
     columns that become all-gap are removed.

Writes <alignments>/<nested id>/: families.tsv, domain.aln (untrimmed),
domain.posmap.tsv, domain.bmge<h>.aln, domain.hmm, seed.aln, domain_hmm.json,
short_removed.tsv, split/ and own/ when used, and summary.json last (a
cluster with summary.json is finished and skipped); and the alignment for the
gene tree, <trimmed>/<nested id><--trimmed-ext> (.aln; Plover reads .bmge).
"""
__author__ = "Brett Babec"
__license__ = "GPL3"

import argparse, json, logging, os, shutil, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bratt_lib import load_cluster, subfamily_hmm, hmm_len, bmge, median, nested, read_fasta, write_fasta
from domain_families import families, write_families
from domain_hmm import align_family


def drop_short(src, max_res):
    """rows without the genes of <= max_res residues, minus all-gap columns"""
    rows = read_fasta(src)
    keep, gone = {}, []
    for g, r in rows.items():
        n = len(r) - r.count('-')
        if n <= max_res:
            gone.append((g, n))
        else:
            keep[g] = r
    W = len(next(iter(rows.values())))
    cols = [i for i in range(W) if any(r[i] != '-' for r in keep.values())]
    if len(cols) < W:
        keep = {g: ''.join(r[i] for i in cols) for g, r in keep.items()}
    return keep, gone, len(cols)


OWN_DIRS = ('own', 'split')


def install(tmp, od):
    """move the cluster's finished files from tmp into od.

    od may also hold OTHER clusters' folders: a two-character id 'XY' has its
    folder at <root>/XY/XY, the parent folder of every id starting 'XYXY'. So
    only this cluster's own entries (its files, own/ and split/) are replaced,
    never od as a whole."""
    os.makedirs(od, exist_ok=True)
    for e in os.listdir(od):
        p = os.path.join(od, e)
        if e in OWN_DIRS:
            shutil.rmtree(p)
        elif not os.path.isdir(p):
            os.unlink(p)
    for e in os.listdir(tmp):
        os.rename(os.path.join(tmp, e), os.path.join(od, e))
    os.rmdir(tmp)


def align_cluster(c, a):
    od = nested(a.alignments, c)
    if os.path.exists(f'{od}/summary.json'):
        return
    tmp = od + '.tmp'
    shutil.rmtree(tmp, ignore_errors=True)
    os.makedirs(tmp)
    t0 = time.time()
    seqs, by_rep, sc = load_cluster(a.inputs, c)
    edges = nested(a.inputs, c, '.edges.tsv')
    s = dict(cluster=c, kind='single' if len(by_rep) == 1 else 'multi', genes=len(seqs),
             subfamilies=len(by_rep))
    if len(by_rep) == 1:
        # no hits to place it by: its domain is its whole HMM
        r = next(iter(by_rep))
        L =hmm_len(subfamily_hmm(r, sc, [(g, seqs[g]) for g in by_rep[r]], f'{tmp}/own', a.hmm_dir))
        fams = [[(r, 0, 0, L - 1)]]
    else:
        fams = families(edges, by_rep)
    write_families(f'{tmp}/families.tsv', fams, by_rep)
    s['domain_families'] = len(fams)
    trimmed = None
    if not fams:
        s['status'] = 'no_domain_family'
    else:
        s['main_family_subfamilies'] = len(fams[0])
        s['main_family_genes'] = sum(len(by_rep[r]) for r, *_ in fams[0])
        s['genes_outside_main_family'] = s['genes'] - s['main_family_genes']
        d = align_family(c, fams[0], tmp, seqs, by_rep, sc, a.hmm_dir, edges, a.threads)
        with open(f'{tmp}/domain_hmm.json', 'w') as f:
            json.dump(d, f, indent=1)
        judged = [v for v in d['q'].values() if v is not None]
        s.update(model_len=d['model_len'], consensus_matched_frac=d['consensus_matched_frac'],
                 rescue=d.get('rescue'), subfamilies_judged=len(judged),
                 min_subfamily_q=min(judged) if judged else None,
                 split_subfamilies=len(d['split']), split_groups=sum(x['groups'] for x in d['split']))
        for h in ('0.8', '0.95'):
            b = bmge(f'{tmp}/domain.aln', f'{tmp}/domain.bmge{h}.aln', h)
            if b['cols'] and b['seqs']:
                break
            if os.path.exists(f'{tmp}/domain.bmge{h}.aln'):
                os.unlink(f'{tmp}/domain.bmge{h}.aln')
        ok = bool(b['cols'] and b['seqs'])
        res = b['residues'] if ok else []
        s.update(bmge=h if ok else None, bmge_cols=b['cols'] if ok else 0, bmge_genes=len(res),
                 bmge_dropped=s['main_family_genes'] - len(res),
                 bmge_1to20=sum(1 <= x <= 20 for x in res), bmge_le5=sum(x <= 5 for x in res),
                 bmge_median_aa=median(res), status='ok' if ok else 'bmge_empty')
        if ok:
            keep, gone, cols = drop_short(f'{tmp}/domain.bmge{h}.aln', a.max_short_residues)
            with open(f'{tmp}/short_removed.tsv', 'w') as f:
                f.write(''.join(f'{g}\t{n}\n' for g, n in gone))
            s.update(short_removed=len(gone), final_genes=len(keep), final_cols=cols)
            if keep:
                trimmed = keep
            else:
                s['status'] = 'no_genes_left'
    s['seconds'] = round(time.time() - t0)
    out = nested(a.trimmed, c, a.trimmed_ext)
    if trimmed:
        os.makedirs(os.path.dirname(out), exist_ok=True)
        write_fasta(out + '.tmp', trimmed.items())
        os.rename(out + '.tmp', out)
    elif os.path.exists(out):
        os.unlink(out)
    install(tmp, od)
    with open(f'{od}/summary.json.tmp', 'w') as f:
        json.dump(s, f, indent=1)
    os.rename(f'{od}/summary.json.tmp', f'{od}/summary.json')
    logging.info(f'{c}: {s["status"]}, {s["genes"]} genes, {s["seconds"]} s')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--clusters', nargs='+', required=True,
                    help='cluster ids, or one file of cluster ids (a chunk file)')
    ap.add_argument('--inputs', required=True, help="prepare_inputs.py's per-cluster files")
    ap.add_argument('--hmm-dir', required=True, help='clustering HMMs: <supercluster>/hmmbuilds/<rep>.hmm')
    ap.add_argument('--alignments', required=True)
    ap.add_argument('--trimmed', required=True)
    ap.add_argument('--trimmed-ext', default='.aln', help='extension of the trimmed alignment')
    ap.add_argument('--max-short-residues', type=int, default=5)
    ap.add_argument('--threads', type=int, default=2)
    a = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(levelname)s: %(message)s')
    ids = a.clusters
    if len(ids) == 1 and os.path.isfile(ids[0]):
        ids = open(ids[0]).read().split()
    for c in ids:
        align_cluster(c, a)


if __name__ == '__main__':
    main()
