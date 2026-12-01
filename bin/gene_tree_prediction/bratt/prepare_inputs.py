#!/usr/bin/env python3
"""Per-cluster inputs from the clustering (Plover's homology detection):

  <outdir>/<nested id>.faa         the cluster's proteins (clusters TSV order)
  <outdir>/<nested id>.genes.tsv   gene, MMseqs2 subfamily rep, supercluster of
                                   the rep's HMM ('-': none)
  <outdir>/<nested id>.edges.tsv   HMMER hits between subfamilies of the
                                   cluster (rep HMM vs rep consensus): cluster,
                                   hmm_rep, cons_rep, score, hmm_from, hmm_to,
                                   ali_from, ali_to, hmm_len, cons_len
                                   (only clusters with hits)
  <order>                          cluster ids, most genes first
"""
__author__ = "Brett Babec"
__license__ = "GPL3"

import argparse, collections, csv, logging, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bratt_lib import nested


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--clusters', required=True, help='TSV: cluster, gene (no header)')
    ap.add_argument('--subfamilies', required=True, help='MMseqs2 cluster TSV: rep, member (no header)')
    ap.add_argument('--supercluster-map', required=True, help='CSV: supercluster, rep (no header)')
    ap.add_argument('--hmmsearch', required=True, help='total_hmmsearch.csv (header: target, query, ...)')
    ap.add_argument('--proteins', required=True, help='FASTA with every clustered protein')
    ap.add_argument('--subset', help='optional file of cluster ids: only these clusters')
    ap.add_argument('--outdir', required=True)
    ap.add_argument('--order', required=True)
    a = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(levelname)s: %(message)s')

    keep = set(open(a.subset).read().split()) if a.subset else None
    genes = collections.defaultdict(list)                          # cluster -> genes, in TSV order
    for l in open(a.clusters):
        c, g = l.rstrip('\n').split('\t')
        if keep is None or c in keep:
            genes[c].append(g)
    cluster_of = {g: c for c, gs in genes.items() for g in gs}
    logging.info(f'{len(genes)} clusters, {len(cluster_of)} genes')

    rep = {}
    for l in open(a.subfamilies):
        r, m = l.rstrip('\n').split('\t')
        if m in cluster_of:
            rep[m] = r
    missing = [g for g in cluster_of if g not in rep]
    if missing:
        sys.exit(f'{len(missing)} clustered genes have no subfamily, e.g. {missing[:3]}')
    sc = {}
    for l in open(a.supercluster_map):
        s, r = l.rstrip('\n').split(',')
        sc[r] = s

    seqs, name = {}, None
    with open(a.proteins) as f:
        for l in f:
            if l.startswith('>'):
                name = l[1:].split()[0]
                if name in cluster_of:
                    seqs[name] = []
                else:
                    name = None
            elif name is not None:
                seqs[name].append(l.strip())
    missing = [g for g in cluster_of if g not in seqs]
    if missing:
        sys.exit(f'{len(missing)} clustered genes are not in {a.proteins}, e.g. {missing[:3]}')

    for c, gs in genes.items():
        p = nested(a.outdir, c)
        os.makedirs(os.path.dirname(p), exist_ok=True)
        with open(p + '.faa', 'w') as f:
            for g in gs:
                f.write(f'>{g}\n{"".join(seqs[g])}\n')
        with open(p + '.genes.tsv', 'w') as f:
            for g in gs:
                f.write(f'{g}\t{rep[g]}\t{sc.get(rep[g], "-")}\n')
    del seqs
    logging.info('wrote proteins and gene maps')

    rep2c = {}
    for c, gs in genes.items():
        for g in gs:
            if sc.get(rep[g], '-') != '-':
                rep2c[rep[g]] = c
    hits = collections.defaultdict(list)
    with open(a.hmmsearch) as fh:
        r = csv.reader(fh)
        i = {k: j for j, k in enumerate(next(r))}
        for row in r:
            q, t = row[i['query']], row[i['target']]
            if t.endswith('-consensus'):
                t = t[:-10]
            cq = rep2c.get(q)
            if cq is None or cq != rep2c.get(t) or q == t:
                continue
            hits[cq].append('\t'.join([cq, q, t, row[i['seq_score']], row[i['hmm_from']], row[i['hmm_to']],
                                       row[i['ali_from']], row[i['ali_to']], row[i['qlen']], row[i['tlen']]]))
    for c, rows in hits.items():
        with open(nested(a.outdir, c, '.edges.tsv'), 'w') as f:
            f.write('\n'.join(rows) + '\n')
    logging.info(f'clusters with hits between their subfamilies: {len(hits)}')

    with open(a.order, 'w') as f:
        for c in sorted(genes, key=lambda c: (-len(genes[c]), c)):
            f.write(c + '\n')


if __name__ == '__main__':
    main()
