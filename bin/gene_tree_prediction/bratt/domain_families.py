"""Domain families of a cluster from the clustering's LOCAL HMMER hits
(subfamily HMM vs subfamily consensus; the consensus has one residue per HMM
position, so both sides are in HMM coordinates), before anything is aligned:

1. A subfamily pair's colinear hits are pieces of one homology and are merged
   into one interval per side.
2. Per subfamily, count at each HMM position the partner subfamilies whose
   interval covers it; domains = runs of positions covered by >= --peak x the
   maximum (separate peaks = separate domains). Uncovered parts are dropped.
3. Pair intervals link the domains they overlap most, strongest pair first;
   a domain family may hold only one domain of any subfamily.
4. The main family (most genes) absorbs every other subfamily with a hit
   linking its domain to a main-family domain (hit and domain overlap by >=
   half of the shorter, on both sides).

The hits are held in numpy arrays and partner coverage is counted per
position (the union of each partner's intervals), so a cluster with tens of
millions of hits fits in memory (87,026 subfamilies and 28.6M hits: 10 GB, 5 min).

Writes families.tsv: family (1 = main), rep, region, hmm_start, hmm_end, genes
(0-based HMM positions).

"""
__author__ = "Brett Babec"
__license__ = "GPL3"

import array, collections, os
import numpy as np


def families(edges, by_rep, peak=0.5, attach=True):
    """[[(rep, region index, start, end), ...] per family], main family first;
    edges: the cluster's .edges.tsv (prepare_inputs.py)"""
    if not os.path.exists(edges):
        return []
    names = sorted(by_rep)                               # index order == string order
    idx = {r: i for i, r in enumerate(names)}
    X, Y, HF, HT, AF, AT, LX, LY = (array.array('q') for _ in range(8))
    S = array.array('d')
    for l in open(edges):
        f = l.rstrip('\n').split('\t')
        x, y = idx.get(f[1]), idx.get(f[2])
        if x is None or y is None or x == y:
            continue
        X.append(x); Y.append(y)
        HF.append(int(float(f[4])) - 1); HT.append(int(float(f[5])) - 1)
        AF.append(int(float(f[6])) - 1); AT.append(int(float(f[7])) - 1)
        S.append(float(f[3])); LX.append(int(float(f[8]))); LY.append(int(float(f[9])))
    if not X:
        return []
    X, Y, HF, HT, AF, AT, LX, LY = (np.frombuffer(v, np.int64).copy() for v in (X, Y, HF, HT, AF, AT, LX, LY))
    S = np.frombuffer(S, np.float64).copy()
    n = len(X)
    R = len(names)

    # L: last write wins (x then y per row); insertion order = first appearance
    who = np.empty(2 * n, np.int64); who[0::2], who[1::2] = X, Y
    val = np.empty(2 * n, np.int64); val[0::2], val[1::2] = LX, LY
    last = np.full(R, -1, np.int64)
    np.maximum.at(last, who, np.arange(2 * n))
    L = np.full(R, -1, np.int64)
    L[last >= 0] = val[last[last >= 0]]
    first = np.full(R, 2 * n, np.int64)
    np.minimum.at(first, who, np.arange(2 * n))
    has = np.flatnonzero(first < 2 * n)
    L_order = has[np.argsort(first[has], kind='stable')]

    # 1. links: pairs in first-appearance order, hits sorted within a pair
    key = X * R + Y
    uk, first_idx, inv = np.unique(key, return_index=True, return_inverse=True)
    pair_rank = np.empty(len(uk), np.int64)
    pair_rank[np.argsort(first_idx, kind='stable')] = np.arange(len(uk))
    pr = pair_rank[inv]
    o = np.lexsort((S, AT, AF, HT, HF, pr))
    X, Y, HF, HT, AF, AT, S, pr = (v[o] for v in (X, Y, HF, HT, AF, AT, S, pr))
    start = np.r_[True, pr[1:] != pr[:-1]]
    gid = np.cumsum(start) - 1
    okc = np.ones(n, bool)                               # consecutive colinearity, per row after the first
    okc[1:] = (HT[:-1] < HF[1:] + 10) & (AT[:-1] < AF[1:] + 10)
    okc[start] = True
    bad = np.zeros(gid[-1] + 1, bool)
    np.logical_or.at(bad, gid, ~okc)
    colin = ~bad[gid]
    # one link per colinear pair, one per hit otherwise (in sorted order)
    lead = np.where(colin, start, True)
    lid = np.cumsum(lead) - 1
    nl = lid[-1] + 1
    ls = np.zeros(nl)
    np.add.at(ls, lid, S)                                # sequential, in row order
    lx, ly = X[lead], Y[lead]
    lxs = np.full(nl, np.iinfo(np.int64).max); np.minimum.at(lxs, lid, HF)
    lxe = np.full(nl, np.iinfo(np.int64).min); np.maximum.at(lxe, lid, HT)
    lys = np.full(nl, np.iinfo(np.int64).max); np.minimum.at(lys, lid, AF)
    lye = np.full(nl, np.iinfo(np.int64).min); np.maximum.at(lye, lid, AT)
    del X, Y, HF, HT, AF, AT, S, pr, key, inv, o

    # 2. partner coverage per position (distinct partners), then peaks
    a = np.r_[lx, ly]; b = np.r_[ly, lx]
    s = np.r_[lxs, lys]; e = np.r_[np.minimum(lxe, L[lx] - 1), np.minimum(lye, L[ly] - 1)]
    keep = s <= e
    a, b, s, e = a[keep], b[keep], s[keep], e[keep]
    B = int(L.max()) + 2
    g = a * R + b
    o = np.lexsort((s, g))
    a, b, s, e, g = a[o], b[o], s[o], e[o], g[o]
    sk, ek = g * B + s, g * B + e
    cm = np.maximum.accumulate(ek)
    newseg = np.r_[True, sk[1:] > cm[:-1] + 1]
    seg = np.cumsum(newseg) - 1
    segs = s[newseg]
    sege = np.full(seg[-1] + 1, -1, np.int64); np.maximum.at(sege, seg, e)
    sega = a[newseg]
    off = np.zeros(R + 1, np.int64)
    off[1:] = np.cumsum(np.where(L > 0, L + 1, 0))
    diff = np.zeros(off[-1] + 1, np.int64)
    np.add.at(diff, off[sega] + segs, 1)
    np.add.at(diff, off[sega] + sege + 1, -1)
    cnt = np.cumsum(diff)
    del a, b, s, e, g, sk, ek, cm, newseg, seg, diff

    regions = {}                                         # (rep idx, k) -> (start, end, max)
    for r in L_order:
        nv = cnt[off[r]:off[r] + L[r]]
        top = int(nv.max()) if len(nv) else 0
        if not top:
            continue
        m = nv >= peak * top
        d = np.diff(np.r_[0, m.astype(np.int8), 0])
        st, en = np.flatnonzero(d == 1), np.flatnonzero(d == -1) - 1
        for k, (i, j) in enumerate(zip(st, en)):
            regions[(int(r), k)] = (int(i), int(j), int(nv[i:j + 1].max()))
    reg_of = collections.defaultdict(list)
    for key_ in regions:
        reg_of[key_[0]].append(key_)

    def region_for(r, s0, e0):
        best, bo = None, 0
        for node in reg_of[r]:
            rs, re_, _ = regions[node]
            ov = min(e0, re_) - max(s0, rs) + 1
            if ov > bo:
                best, bo = node, ov
        return best

    # 3. domain families, strongest link first
    o = np.lexsort((lye, lys, ly, lxe, lxs, lx, ls))[::-1]
    P = {nd: nd for nd in regions}
    subs = {nd: {nd[0]: nd} for nd in regions}

    def find(x):
        while P[x] != x:
            P[x] = P[P[x]]
            x = P[x]
        return x
    LX_, LXS, LXE, LY_, LYS, LYE, LS = (v.tolist() for v in (lx, lxs, lxe, ly, lys, lye, ls))
    del lx, lxs, lxe, ly, lys, lye, ls
    for i in o.tolist():
        u = region_for(LX_[i], LXS[i], LXE[i])
        if u is None:
            continue
        v = region_for(LY_[i], LYS[i], LYE[i])
        if v is None:
            continue
        ru, rv = find(u), find(v)
        if ru == rv:
            continue
        su, sv = subs[ru], subs[rv]
        small, big = (su, sv) if len(su) <= len(sv) else (sv, su)
        if any(r in big and big[r] != nd for r, nd in small.items()):
            continue
        if len(su) > len(sv):                            # union by size; the partition is what matters
            ru, rv = rv, ru
        P[ru] = rv
        subs[rv].update(subs.pop(ru))
    fam = collections.defaultdict(list)
    for nd in regions:
        fam[find(nd)].append(nd)
    gn = lambda v: -sum(len(by_rep[names[r]]) for r, _ in v)
    fams = sorted(fam.values(), key=gn)

    # 4. the main family absorbs subfamilies with a covering hit
    def covers(iv, node):
        rs, re_, _ = regions[node]
        ov = min(iv[1], re_) - max(iv[0], rs) + 1
        return ov >= 0.5 * min(iv[1] - iv[0] + 1, re_ - rs + 1)
    if attach and fams:
        main = {r: (r, k) for r, k in fams[0]}
        changed = True
        while changed:
            changed = False
            score = collections.defaultdict(collections.Counter)
            for i in range(nl):
                x, y = LX_[i], LY_[i]
                xm, ym = x in main, y in main
                if xm == ym:
                    continue
                if xm:
                    p, pi, q, qi = x, (LXS[i], LXE[i]), y, (LYS[i], LYE[i])
                else:
                    p, pi, q, qi = y, (LYS[i], LYE[i]), x, (LXS[i], LXE[i])
                if covers(pi, main[p]):
                    v = region_for(q, *qi)
                    if v is not None and covers(qi, v):
                        score[q][v] += LS[i]
            for q, c in score.items():
                main[q] = c.most_common(1)[0][0]
                changed = True
        moved = set(main.values())
        fams = [sorted(moved)] + [[nd for nd in v if nd[0] not in main] for v in fams[1:]]
        fams = [fams[0]] + sorted((v for v in fams[1:] if v), key=gn)

    return [[(names[r], k, *regions[(r, k)][:2]) for r, k in sorted(v)] for v in fams]


def write_families(path, fams, by_rep):
    with open(path, 'w') as f:
        f.write('family\trep\tregion\thmm_start\thmm_end\tgenes\n')
        for fi, v in enumerate(fams):
            for r, k, s0, e0 in v:
                f.write(f'{fi + 1}\t{r}\t{k}\t{s0}\t{e0}\t{len(by_rep[r])}\n')

