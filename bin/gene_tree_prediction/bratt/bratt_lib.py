"""Tools, file layout and helpers shared by the BRATT scripts.

Tools are taken from PATH (the bratt conda env, envs/bratt.yml): HMMER 3.4,
FAMSA 2.4.1, MMseqs2 14, BMGE 1.12, FastTree 2.1.11, IQ-TREE 2.2.6.
"""
__author__ = "Brett Babec"
__license__ = "GPL3"

import collections, os, shutil, statistics as st, subprocess, sys, tempfile


def tool(name):
    p = shutil.which(name)
    if p is None:
        sys.exit(f'{name} not found on PATH (run with --use-conda, or activate envs/bratt.yml)')
    return p


HMMBUILD, HMMALIGN, HMMEMIT = 'hmmbuild', 'hmmalign', 'hmmemit'
FAMSA, BMGE, MMSEQS, FASTTREE, IQTREE = 'famsa', 'bmge', 'mmseqs', 'fasttree', 'iqtree'


def nested(root, c, ext=''):
    """Plover's layout: <root>/<id[:2]>/<id[2:4]>/<id><ext>; ids shorter than 4
    characters get one level, shorter than 2 none"""
    parts = ([c[:2]] if len(c) >= 2 else []) + ([c[2:4]] if len(c) >= 4 else [])
    return os.path.join(root, *parts, c + ext)


def read_fasta(path):
    seqs, name = collections.OrderedDict(), None
    for line in open(path):
        line = line.rstrip()
        if line.startswith('>'):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name is not None:
            seqs[name].append(line)
    return collections.OrderedDict((k, ''.join(v)) for k, v in seqs.items())


def write_fasta(path, items):
    with open(path, 'w') as f:
        for n, s in items:
            f.write(f'>{n}\n{s}\n')


def run(cmd, **kw):
    kw.setdefault('stdout', subprocess.PIPE)
    r = subprocess.run(cmd, stderr=subprocess.PIPE, text=True, **kw)
    if r.returncode:
        sys.exit(f'FAILED: {" ".join(cmd)}\n{r.stderr}')
    return r


def famsa(items, out, threads=1):
    with tempfile.NamedTemporaryFile('w', suffix='.faa', delete=False) as f:
        for n, s in items:
            f.write(f'>{n}\n{s}\n')
    run([FAMSA, '-t', str(threads), f.name, out])
    os.unlink(f.name)


def hmmbuild(aln, name, out, threads=1):
    """the clustering's recipe: hmmbuild defaults on a FAMSA alignment"""
    run([HMMBUILD, '--amino', '--cpu', str(threads), '--informat', 'afa', '-n', name, out, aln])


def hmm_len(hmm):
    return next(int(l.split()[1]) for l in open(hmm) if l.startswith('LENG'))


def consensus(hmm):
    """hmmemit -c: one residue per match state"""
    return ''.join(l.strip() for l in run([HMMEMIT, '-c', hmm]).stdout.splitlines()
                   if not l.startswith('>'))


def hmmalign_match(hmm, items):
    """Align to the HMM; return name -> (match-column row, residue positions of
    the row's non-gap characters, 0-based within the item). Insert-state
    residues have no homologous column by definition and are left out."""
    with tempfile.NamedTemporaryFile('w', suffix='.faa', delete=False) as f:
        for n, s in items:
            f.write(f'>{n}\n{s}\n')
    r = run([HMMALIGN, '--amino', hmm, f.name])
    os.unlink(f.name)
    rows, rf = collections.OrderedDict(), ''
    for line in r.stdout.splitlines():
        if line.startswith('#=GC RF'):
            rf += line.split()[-1]
        elif line and not line.startswith('#') and not line.startswith('//'):
            n, aln = line.split()
            rows[n] = rows.get(n, '') + aln
    out = collections.OrderedDict()
    for n, aln in rows.items():
        row, pos, p = [], [], -1
        for i, c in enumerate(aln):
            if c not in '-.':
                p += 1
            if rf[i] != 'x':
                continue
            row.append(c.upper() if c not in '-.' else '-')
            if c not in '-.':
                pos.append(p)
        out[n] = (''.join(row), pos)
    return out


def bmge(aln, out, h):
    """BMGE -h h -g h; returns stats of what it keeps"""
    subprocess.run([BMGE, '-i', aln, '-t', 'AA', '-h', str(h), '-g', str(h), '-of', out],
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    rows = read_fasta(out) if os.path.exists(out) and os.path.getsize(out) else {}
    res = [len(r) - r.count('-') for r in rows.values()]
    return dict(cols=len(next(iter(rows.values()))) if rows else 0, seqs=len(rows), residues=res)


def bmge_kept(rows, names, h):
    """indices of the input columns BMGE -h h -g h keeps"""
    with tempfile.TemporaryDirectory() as td:
        inp, out = f'{td}/in.fa', f'{td}/out.fa'
        write_fasta(inp, ((n, rows[n]) for n in names))
        subprocess.run([BMGE, '-i', inp, '-of', out, '-h', str(h), '-g', str(h), '-t', 'AA'],
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        o = read_fasta(out) if os.path.exists(out) and os.path.getsize(out) else {}
    if not o:
        return []
    surv = [n for n in names if n in o]       # BMGE also drops gappy sequences
    W, Wo = len(rows[names[0]]), len(o[surv[0]])
    incol = [''.join(rows[n][i] for n in surv) for i in range(W)]
    outcol = [''.join(o[n][i] for n in surv) for i in range(Wo)]
    kept, j = [], 0
    for i in range(W):                        # ordered subsequence match
        if j < Wo and incol[i] == outcol[j]:
            kept.append(i)
            j += 1
    assert j == Wo, 'could not recover BMGE columns'
    return kept


def own_q(rows, min_genes):
    """quality of a subfamily's own alignment: fraction of its (domain)
    positions BMGE 0.8 keeps on its genes; None if too few genes to judge"""
    names = [g for g in rows if rows[g].strip('-')]
    if len(names) < min_genes:
        return None
    return len(bmge_kept(rows, names, 0.8)) / len(rows[names[0]])


def load_cluster(inputs, c):
    """genes (name -> sequence), subfamily rep -> genes, rep -> supercluster
    ('-': no clustering HMM), from prepare_inputs.py's per-cluster files"""
    seqs = read_fasta(nested(inputs, c, '.faa'))
    rep, sc = {}, {}
    for l in open(nested(inputs, c, '.genes.tsv')):
        g, r, s = l.rstrip('\n').split('\t')
        rep[g], sc[r] = r, s
    by_rep = collections.defaultdict(list)
    for g in seqs:
        by_rep[rep[g]].append(g)
    return seqs, by_rep, sc


def subfamily_hmm(r, sc, items, own_dir, hmm_dir):
    """the subfamily's HMM: the clustering's (<hmm_dir>/<supercluster>/hmmbuilds/
    <rep>.hmm), or, for subfamilies the clustering never built one for, the
    same recipe (FAMSA + hmmbuild) on its genes here"""
    if sc.get(r, '-') != '-' and os.path.exists(f'{hmm_dir}/{sc[r]}/hmmbuilds/{r}.hmm'):
        return f'{hmm_dir}/{sc[r]}/hmmbuilds/{r}.hmm'
    hmm = f'{own_dir}/{r}.hmm'
    if not os.path.exists(hmm):
        os.makedirs(own_dir, exist_ok=True)
        famsa(items, f'{own_dir}/{r}.aln')
        hmmbuild(f'{own_dir}/{r}.aln', r, hmm + '.tmp')
        os.rename(hmm + '.tmp', hmm)
    return hmm


def median(v):
    return int(st.median(v)) if v else 0
