"""Upper bounds on the smooth 4-ball genus of links from crossing changes, and a test of our refined lower bounds
(30 Nov 2026, user's go).
If switching a set S of crossings of a diagram of L gives the unlink, then L bounds a surface in B^4 of genus
|S| + c(S) - mu, where c(S) is the number of connected components of the graph on the components of L with an edge for
each crossing of S between two different components. Reason: a crossing change is two oriented saddles through the
oriented smoothing (chi -2; a self-crossing piece is a genus-1 cobordism, a crossing between components i and j a
four-holed sphere joining them); the unlink bounds disjoint disks; so the surface has c(S) pieces, chi = mu - 2|S| and
genus |S| + c(S) - mu, and tubing the pieces together keeps the genus. For a knot this is g4 <= unknotting number.
The bound does not depend on the orientation.
For every prime link with 2-13 crossings in SnapPy's table where our refined bound gives genus >= 1 for some orientation
(tools/links/link_explore2_*.csv, column g_B4 = classical->refined), search all S up to size max(g_ref + mu - 1)
(enough to reach g_ref; capped at KCAP), keep those after which all linking numbers vanish, and test them with
spherogram's simplify('global'): a diagram with no crossings proves the result is the unlink.
Per oriented link: CONTRADICTION if the upper bound is below our lower bound (this would refute the link bounds),
SETTLED_REFINED if upper == g_ref > classical, SETTLED_CLASSICAL if upper == g_ref == classical, else OPEN.
Output tools/links/unlink_upper.csv. Usage: unlink_upper.py [WORKERS=6] [KCAP=5] [names...]"""
import csv, gzip, itertools, os, sys, time
import multiprocessing as mp
from collections import Counter, defaultdict
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.expanduser('~/spc4-lab/tools/scan'))
import snappy
from link_explore import to_cr

FILES = ['link_explore2_2_11.csv', 'link_explore2_12_12.csv', 'link_explore2_13_13.csv']


def switch(x):
    a, b, c, d, oi = x
    return [b, c, d, a, a] if oi == b else [d, a, b, c, a]


def is_unlink(cr2, tries=2):
    for _ in range(tries):
        W = snappy.Link([tuple(x[:4]) for x in cr2])
        W.simplify('global')
        if len(W.crossings) == 0:
            return True
    return False


def search(job):
    name, kmax = job
    L = snappy.Link(name)
    cr, comps = to_cr(L)
    mu = len(comps)
    comp = {e: i for i, cm in enumerate(comps) for e in cm}
    info = [(comp[x[0]], comp[x[1]], 1 if x[4] == x[3] else -1) for x in cr]   # (under comp, over comp, sign)
    tw = defaultdict(int)
    for i, j, sg in info:
        if i != j:
            tw[frozenset((i, j))] += sg
    lkm = L.linking_matrix()
    for i in range(mu):
        for j in range(i + 1, mu):
            assert tw[frozenset((i, j))] == 2 * lkm[i][j], (name, i, j)        # sign convention check
    best, bestS = None, None
    for k in range(kmax + 1):
        for S in itertools.combinations(range(len(cr)), k):
            acc = defaultdict(int)
            for t in S:
                i, j, sg = info[t]
                if i != j:
                    acc[frozenset((i, j))] += sg
            if any(2 * acc[p] != v for p, v in tw.items()):
                continue
            par = list(range(mu))
            def f(u):
                while par[u] != u:
                    par[u] = par[par[u]]; u = par[u]
                return u
            for t in S:
                i, j, _ = info[t]
                if i != j:
                    par[f(i)] = f(j)
            g = k + len({f(u) for u in range(mu)}) - mu
            if best is not None and g >= best:
                continue
            if is_unlink([switch(x) if t in S else x for t, x in enumerate(cr)]):
                best, bestS = g, S
    return name, mu, best, bestS


if __name__ == '__main__':
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    kcap = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    only = set(sys.argv[3:])
    rows = []
    for fn in FILES:
        for r in csv.DictReader(open(os.path.join(HERE, fn))):
            if r.get('missing') == 'True' or not r.get('g_B4'):
                continue
            cl, ref = map(int, r['g_B4'].split('->'))
            rows.append(dict(oriented=r['oriented'], link=r['link'], crossings=int(r['crossings']), mu=int(r['mu']), g_cl=cl, g_ref=ref))
    kneed = defaultdict(int)
    for r in rows:
        if r['g_ref'] >= 1 and (not only or r['link'] in only):
            kneed[r['link']] = max(kneed[r['link']], min(kcap, r['g_ref'] + r['mu'] - 1))
    jobs = sorted(kneed.items(), key=lambda kv: (len(kv[0]), kv[0]))
    print(time.strftime('%H:%M'), f'{len(jobs)} links to search', flush=True)
    with mp.Pool(workers) as pool:
        res = {n: (mu, b, S) for n, mu, b, S in pool.imap_unordered(search, jobs, chunksize=4)}
    out, summ, contra, settled = [], Counter(), [], defaultdict(set)
    for r in rows:
        if r['link'] not in res:
            continue
        mu, b, S = res[r['link']]
        st = ('OPEN' if b is None or b > r['g_ref'] else 'CONTRADICTION' if b < r['g_ref'] else
              'SETTLED_REFINED' if r['g_ref'] > r['g_cl'] else 'SETTLED_CLASSICAL')
        r.update(g_upper=b, switched=' '.join(map(str, S)) if S is not None else '', status=st)
        out.append(r); summ[(r['crossings'], st)] += 1
        if st == 'CONTRADICTION': contra.append(r)
        if st == 'SETTLED_REFINED': settled[r['crossings']].add(r['link'])
    with open(os.path.join(HERE, 'unlink_upper.csv' if not only else 'unlink_upper_test.csv'), 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
    print(time.strftime('%H:%M'), 'oriented links by crossings and status:')
    for c in sorted({k[0] for k in summ}):
        print(f'  {c:2d}:', {k[1]: v for k, v in summ.items() if k[0] == c})
    print('CONTRADICTIONS:', len(contra), [(r['oriented'], r['g_ref'], r['g_upper']) for r in contra[:10]])
    for c in sorted(settled):
        print(f'SETTLED_REFINED at {c} crossings: {len(settled[c])} links', sorted(settled[c])[:12])
