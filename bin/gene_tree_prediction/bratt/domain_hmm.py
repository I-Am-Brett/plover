"""Align one domain family with hmmalign only; every gene is at most two steps
from the shared columns:

  gene -> its subfamily's HMM (hmmalign; close relatives)
  subfamily -> the domain HMM, once, via its consensus cut to the domain
  region (hmmalign; consensus position = subfamily HMM position)

1. Subfamily quality: BMGE 0.8 on the subfamily's own genes over the
   positions of its domain region (from the domain families; a one-subfamily
   cluster: its whole HMM) that at least core_occ of its genes fill; the
   fraction kept is q (judged with >= q_min_genes genes). Sparsely filled
   positions are left out of q only, so gaps alone cannot fail a subfamily. A subfamily with q < --split-q is split: MMseqs2 on its genes'
   domain segments at rising identity (SPLIT_IDS), each group gets its own
   HMM (FAMSA + hmmbuild on the segments; core and q as above); a group
   still failing is split at the next identity. Groups then act as
   subfamilies.
2. Domain HMM: FAMSA of the subfamily consensus domains (one short clean
   sequence per subfamily); columns with a residue in >= --seed-occ of them
   (each subfamily counts once) become the match states (hmmbuild --hand).
3. Every consensus domain is hmmaligned to the domain HMM once.
4. Rescue: a subfamily whose consensus places < half its domain is placed
   through the strongest-linked (HMMER hits) well-placed subfamily instead
   (top 3 tried; the one placing the most positions wins).
5. Genes go to columns through their subfamily's position -> column map.
   Residues in insert states are left out (no homologous column by
   definition), so the alignment is as wide as the domain HMM.

Writes domain.hmm, seed.aln, domain.aln, domain.posmap.tsv (residue position
in the full-length protein, 1-based, of every aligned residue), split/,
own/ (HMMs of subfamilies the clustering has none for).
"""
__author__ = "Brett Babec"
__license__ = "GPL3"

import collections, os, subprocess
from concurrent.futures import ThreadPoolExecutor
from bratt_lib import (read_fasta, write_fasta, run, famsa, hmmbuild, hmm_len, consensus, hmmalign_match,
                       own_q, subfamily_hmm, HMMBUILD, MMSEQS)

SPLIT_IDS = (0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)


def build_hand(rows, name, hmm, sto, mask):
    """hmmbuild --hand: match states = the columns in mask"""
    with open(sto, 'w') as f:
        f.write('# STOCKHOLM 1.0\n')
        for n, r in rows.items():
            f.write(f'{n} {r}\n')
        f.write('#=GC RF ' + ''.join('x' if m else '.' for m in mask) + '\n//\n')
    run([HMMBUILD, '--amino', '--hand', '-n', name, hmm, sto])
    assert hmm_len(hmm) == sum(mask)


def mmseqs_groups(items, ident, wd):
    os.makedirs(wd, exist_ok=True)
    write_fasta(f'{wd}/in.faa', items)
    p = subprocess.run([MMSEQS, 'easy-cluster', f'{wd}/in.faa', f'{wd}/out', f'{wd}/tmp', '--min-seq-id',
                        str(ident), '-c', '0.8', '--threads', '1', '-v', '1'], capture_output=True)
    if p.returncode or not os.path.exists(f'{wd}/out_cluster.tsv'):
        run(['rm', '-rf', wd])                 # e.g. all segments shorter than a k-mer
        return [[n] for n, _ in items]
    grp = collections.defaultdict(list)
    for l in open(f'{wd}/out_cluster.tsv'):
        r, m = l.split()
        grp[r].append(m)
    run(['rm', '-rf', wd])
    return list(grp.values())


def links_of(p):
    """(x, y, bits) per HMMER hit between two subfamilies of the cluster (.edges.tsv)"""
    if not os.path.exists(p):
        return []
    out = []
    for l in open(p):
        f = l.split('\t')
        if f[1] != f[2]:
            out.append((f[1], f[2], float(f[3])))
    return out


def core(rows, s0, e0, occ):
    """positions s0..e0 at least occ of the rows fill"""
    n = len(rows)
    return [i for i in range(s0, e0 + 1) if sum(r[i] != '-' for r in rows) >= occ * n]


def align_family(c, fam, od, seqs, by_rep_all, sc, hmm_dir, edges, threads=4, seed_occ=0.5, core_occ=0.5, split_q=0.9,
                 q_min_genes=5, rescue=True):
    """fam: [(rep, region index, hmm_start, hmm_end), ...]; returns a log dict"""
    os.makedirs(od, exist_ok=True)
    region = {r: (s0, e0) for r, _, s0, e0 in fam}
    by_rep = {r: list(by_rep_all[r]) for r in region}
    hmm_of = {r: subfamily_hmm(r, sc, [(g, seqs[g]) for g in by_rep[r]], f'{od}/own', hmm_dir) for r in region}

    # gene -> subfamily HMM position; subfamily consensus
    def prep(r):
        return r, hmmalign_match(hmm_of[r], [(g, seqs[g]) for g in by_rep[r]]), consensus(hmm_of[r])
    with ThreadPoolExecutor(threads) as ex:
        res = list(ex.map(prep, region))
    galn = {r: al for r, al, _ in res}
    cons = {r: cs for r, _, cs in res}
    for r in region:
        assert len(cons[r]) == len(next(iter(galn[r].values()))[0]), r

    # 1. subfamily quality (on the filled positions of its region); split the failing ones
    filled = {}                                 # subfamily -> filled positions of its region

    def trim(r, al, genes, s0, e0):
        """region (unchanged); its positions at least core_occ of the genes fill"""
        f = core([al[g][0] for g in genes], s0, e0, core_occ)
        return (s0, e0), (f or list(range(s0, e0 + 1)))
    for r in list(region):
        region[r], filled[r] = trim(r, galn[r], by_rep[r], *region[r])

    def q_of(r):
        return own_q({g: ''.join(galn[r][g][0][i] for i in filled[r]) for g in by_rep[r]}, q_min_genes)

    def segment(r, g):
        """g's residues on r's domain region"""
        row, pos = galn[r][g]
        s0, e0 = region[r]
        res, j = [], 0
        for i, ch in enumerate(row):
            if ch != '-':
                if s0 <= i <= e0:
                    res.append(pos[j])
                j += 1
        return seqs[g][min(res):max(res) + 1] if res else ''

    def make_group(r, gs, tag):
        """own HMM from the group's domain segments; the whole HMM is the group's domain"""
        n = f'{r}~{tag}'
        base = f'{od}/split/{n}'
        famsa([(g, seg[r][g]) for g in gs], base + '.aln')
        hmmbuild(base + '.aln', n, base + '.hmm')
        al = hmmalign_match(base + '.hmm', [(g, seqs[g]) for g in gs])
        cs = consensus(base + '.hmm')
        reg, f = trim(n, al, gs, 0, len(cs) - 1)
        return dict(name=n, genes=gs, hmm=base + '.hmm', aln=al, cons=cs, region=reg, filled=f,
                    q=own_q({g: ''.join(al[g][0][i] for i in f) for g in gs}, q_min_genes))

    def refine(r, gs, level, tag):
        """groups of gs (MMseqs2 on domain segments at SPLIT_IDS[level]); a
        group still failing is split at the next level"""
        parts = mmseqs_groups([(g, seg[r][g]) for g in gs], SPLIT_IDS[level], f'{od}/split/mm_{r}_{tag}')
        if len(parts) == 1 and level + 1 < len(SPLIT_IDS):
            return refine(r, gs, level + 1, tag)
        with ThreadPoolExecutor(threads) as ex:
            built = list(ex.map(lambda kp: make_group(r, kp[1], f'{tag}{kp[0]}'), enumerate(parts)))
        out = []
        for k, (p_, g_) in enumerate(zip(parts, built)):
            if g_['q'] is not None and g_['q'] < split_q and level + 1 < len(SPLIT_IDS):
                out += refine(r, p_, level + 1, f'{tag}{k}.')
            else:
                out.append(g_)
        return out
    with ThreadPoolExecutor(threads) as ex:
        qs = dict(zip(region, ex.map(q_of, region)))
    fail = [r for r in region if qs[r] is not None and qs[r] < split_q]
    parent, split_log, seg = {}, [], {}
    if fail:
        os.makedirs(f'{od}/split', exist_ok=True)
    for r in fail:
        seg[r] = {g: x for g in by_rep[r] if (x := segment(r, g))}
        groups = refine(r, list(seg[r]), 0, '')
        gq = [g_['q'] for g_ in groups if g_['q'] is not None]
        split_log.append(dict(subfamily=r, genes=len(by_rep[r]), q=round(qs[r], 3), groups=len(groups),
                              groups_judged=len(gq), groups_failing=sum(x < split_q for x in gq),
                              genes_without_domain=len(by_rep[r]) - len(seg[r])))
        for x in (region, by_rep, galn, cons, hmm_of, filled):
            del x[r]
        for g_ in groups:
            n = g_['name']
            parent[n] = r
            region[n], by_rep[n], galn[n], cons[n], hmm_of[n], filled[n] = \
                g_['region'], g_['genes'], g_['aln'], g_['cons'], g_['hmm'], g_['filled']
    dom = {r: cons[r][region[r][0]:region[r][1] + 1] for r in region}

    # 2. domain HMM from the consensus domains
    hmm = f'{od}/domain.hmm'
    famsa(sorted(dom.items()), f'{od}/seed.aln', threads)
    sr = read_fasta(f'{od}/seed.aln')
    Ws = len(next(iter(sr.values())))
    occ = [sum(r[i] != '-' for r in sr.values()) / len(sr) for i in range(Ws)]
    build_hand(sr, f'{c}_domain', hmm, f'{od}/seed.sto', [o >= seed_occ for o in occ])
    log = dict(cluster=c, subfamilies=len(fam), genes=sum(map(len, by_rep.values())), model_len=hmm_len(hmm),
               q={r: (None if v is None else round(v, 3)) for r, v in qs.items()}, split=split_log)

    # 3. consensus domains -> domain HMM; consensus position -> column
    al = hmmalign_match(hmm, sorted(dom.items()))
    log['consensus_matched_frac'] = round(sum(len(p) for _, p in al.values()) / sum(map(len, dom.values())), 3)
    W = len(next(iter(al.values()))[0])
    ccol = {}
    for r, (row, pos) in al.items():
        m, j = {}, 0
        for i, ch in enumerate(row):
            if ch != '-':
                m[region[r][0] + pos[j]] = i      # subfamily HMM position -> column
                j += 1
        ccol[r] = m

    # 4. rescue through the strongest-linked well-placed subfamilies
    if rescue:
        good = {r for r in region if len(ccol[r]) / len(dom[r]) >= 0.5}
        kids = collections.defaultdict(list)       # split subfamily -> its groups
        for n, r in parent.items():
            kids[r].append(n)
        link = collections.defaultdict(dict)
        for x, y, b in links_of(edges):
            for x_ in kids.get(x, [x]):
                for y_ in kids.get(y, [y]):
                    if x_ in region and y_ in region and x_ != y_:
                        link[x_][y_] = max(link[x_].get(y_, 0.0), b)
                        link[y_][x_] = max(link[y_].get(x_, 0.0), b)

        def place(r):
            best = (len(ccol[r]), None, ccol[r])
            for p_ in sorted((y for y in link[r] if y in good), key=lambda y: -link[r][y])[:3]:
                row, pos = hmmalign_match(hmm_of[p_], [(r, dom[r])])[r]
                m, j = {}, 0
                for i, ch in enumerate(row):          # i = p_'s HMM position
                    if ch != '-':
                        col = ccol[p_].get(i)
                        if col is not None:
                            m[region[r][0] + pos[j]] = col
                        j += 1
                if len(m) > best[0]:
                    best = (len(m), p_, m)
            return r, best
        poor = [r for r in region if r not in good]
        with ThreadPoolExecutor(threads) as ex:
            res = list(ex.map(place, poor))
        for r, (n, p_, m) in res:
            if p_ is not None:
                ccol[r] = m
        log['rescue'] = dict(poor_subfamilies=len(poor), rescued=sum(p_ is not None for _, (_, p_, _) in res),
                             still_below_half=sum(1 for r in region if len(ccol[r]) / len(dom[r]) < 0.5))

    # 5. genes -> columns
    out, pmap = [], []
    for r in sorted(by_rep):
        for g in by_rep[r]:
            row, pos = galn[r][g]
            arr, rp, j, placed = ['-'] * W, [], 0, {}
            for i, ch in enumerate(row):
                if ch == '-':
                    continue
                col = ccol[r].get(i)
                if col is not None:
                    placed[col] = (ch, pos[j] + 1)
                j += 1
            for col in sorted(placed):
                arr[col] = placed[col][0]
                rp.append(placed[col][1])
            out.append((g, ''.join(arr)))
            pmap.append((g, rp))
    write_fasta(f'{od}/domain.aln', out)
    with open(f'{od}/domain.posmap.tsv', 'w') as f:
        for g, rp in pmap:
            f.write(f'{g}\t' + ','.join(map(str, rp)) + '\n')
    log['width'] = W
    return log
