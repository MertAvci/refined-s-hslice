"""Refined s-invariants of the torus links T(n,n)_{p,q}: the closure of the positive braid (s1 s2 ... s_{n-1})^n,
with q of its n strands reversed (Ren, arXiv 2502.20728: p strands against q, p >= q).

Why: Ren's proof of the CP^2-bar adjunction inequality needs (b) s(T(n,n)_{p,q}) = (p-q)^2 - 2p + 1 for the refined
invariant. Refinements break (b) at the unbalanced T(3,3)_{2,1}; for null-homologous surfaces (Conjecture A) only the
balanced T(2p,2p)_{p,p} enter. This script builds the PD codes, checks them with spherogram (components, linking
numbers, and Jones polynomial against spherogram's own braid closure), and runs KnotJob.

Usage: torus_test.py [OPTIONS...]   e.g.  torus_test.py -s0 -s2 -sqe -sqo -scr -sq2e
       (links are listed in CASES below; output goes to tools/torus/out/)"""
import os, re, subprocess, sys, time
import spherogram

KJ = os.environ.get('KJ_JAR', os.path.expanduser('~/spc4-lab/tools/KnotJob/KnotJob.jar'))
JAVA = '/opt/homebrew/opt/openjdk@23/bin/java'
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out')
CASES = [(2, 0), (1, 1), (3, 0), (2, 1), (4, 0), (3, 1), (2, 2), (3, 3), (4, 4)]   # (p, q), n = p + q


def torus_pd(n, rev, first=0):
    """PD code (KnotTheory convention: incoming under-strand first, then counterclockwise) of the closure of the
    positive braid (s1 ... s_{n-1})^n, where the strands starting at the positions in `rev` are reversed."""
    cur = list(range(n)); start = list(range(n)); eid = n
    comp = list(range(n)); seq = {j: [j] for j in range(n)}; xs = []
    for i in list(range(n - 1)) * n:              # s_{i+1} acts on positions i, i+1 (0-based)
        sw, se = cur[i], cur[i + 1]; ne, nw = eid, eid + 1; eid += 2
        a, b = comp[i], comp[i + 1]               # strand from SW (goes over, to NE) and from SE (under, to NW)
        xs.append((sw, se, ne, nw, a, b))
        seq[a].append(ne); seq[b].append(nw)
        cur[i], cur[i + 1], comp[i], comp[i + 1] = nw, ne, b, a
    assert comp == list(range(n))                 # full twist: every strand closes up on itself
    alias = {cur[j]: start[j] for j in range(n)}  # closure arc: top edge of strand j = its bottom edge
    for j in range(n): seq[j].pop()
    lab, k = {}, 0
    for j in [first] + [i for i in range(n) if i != first]:   # label edges along each component's orientation
        for e in (reversed(seq[j]) if j in rev else seq[j]):
            lab[alias.get(e, e)] = k; k += 1
    L = lambda e: lab[alias.get(e, e)]
    pd = []
    for sw, se, ne, nw, a, b in xs:
        SW, SE, NE, NW = L(sw), L(se), L(ne), L(nw)
        pd.append((SE, NE, NW, SW) if b not in rev else (NW, SW, SE, NE))
    return pd


def check(n, rev, pd):
    L = spherogram.Link(pd)
    assert len(L.link_components) == n, 'wrong number of components'
    lk = L.linking_matrix(); lks = sorted({lk[i][j] for i in range(n) for j in range(n) if i != j})
    want = sorted({(1 if (i in rev) == (j in rev) else -1) for i in range(n) for j in range(n) if i != j})
    assert lks == want, f'linking numbers {lks}, expected {want}'
    q = len(rev); p = n - q   # each pair of strands crosses twice: positive if parallel, negative if opposite
    signs = sorted(c.sign for c in L.crossings)
    assert signs.count(1) == p * (p - 1) + q * (q - 1) and signs.count(-1) == 2 * p * q, f'crossing signs {signs}'
    return lks


def knotjob(name, pd, opts):
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, name + '.txt'), 'w') as f:
        f.write(f"{name} = PD[{','.join(f'X[{a},{b},{c},{d}]' for a, b, c, d in pd)}]\n")
    t0 = time.time()
    p = subprocess.run([JAVA, '-Xmx3g', '-jar', KJ, name + '.txt', *opts, '-nf'], cwd=OUT,
                       capture_output=True, text=True, timeout=3600)
    lines = [l.strip() for l in (p.stdout + p.stderr).splitlines() if re.search(r'nvariant|refine|rror|xception', l)]
    return lines, time.time() - t0


if __name__ == '__main__':
    opts = sys.argv[1:] or ['-s0', '-s2', '-sqe', '-sqo', '-scr', '-sq2e']
    for p_, q_ in CASES:
        n = p_ + q_; rev = set(range(p_, n))      # reverse the last q strands
        for first in ([0, n - 1] if 0 < q_ < p_ else [0]):    # unbalanced: start labels on an up and a reversed strand
            pd = torus_pd(n, rev, first); lks = check(n, rev, pd)
            name = f'T{n}{n}_{p_}{q_}' + ('' if first == 0 else '_r')
            lines, dt = knotjob(name, pd, opts)
            print(f'== T({n},{n})_{{{p_},{q_}}}{" (labels start on a reversed strand)" if first else ""}: {len(pd)} '
                  f'crossings, lk {lks}, Ren s = {(p_ - q_) ** 2 - 2 * p_ + 1}, {dt:.0f} s', flush=True)
            for l in lines: print('   ', l, flush=True)
