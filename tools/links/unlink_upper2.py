"""Second pass of unlink_upper.py (30 Nov 2026): crossing changes AND band moves at crossings.
At each crossing we may keep it, switch it (two oriented saddles, chi -2) or smooth it the oriented way (one oriented
saddle, chi -1; between two components it merges them, on one component it splits it). If the result is an unlink of
mu' components, L bounds a surface F in B^4 (the cobordism plus mu' disks) with chi(F) = mu' - 2|switched| - |smoothed|
and c(F) pieces, where c(F) is the number of connected components of the graph on the components of L with an edge for
every changed or smoothed crossing between two different components of L; so genus(F) = (2c - mu - chi)/2, and tubing
keeps the genus. A smoothing is an oriented saddle only for the orientation it is made
for, so this pass runs separately on each oriented link (unlike crossing changes, which work for every orientation).
Candidates are pre-filtered by the genus they would give (< the best so far) and by vanishing linking
numbers of the result; the unlink is proved by a diagram without crossings after spherogram's simplify('global').
Runs on the links that unlink_upper.py left OPEN (or the names given), with at most KMAX operations.
Output tools/links/unlink_upper2.csv. Usage: unlink_upper2.py [WORKERS=6] [KMAX=4] [refined|all|names...]"""
import csv, itertools, os, sys, time
import multiprocessing as mp
from collections import Counter, defaultdict
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.expanduser('~/spc4-lab/tools/scan'))
import snappy
from link_explore import to_cr
from unlink_upper import switch
from stage4_data import reverse, validate


def final_pd_is_unlink(cr, ops, tries=2):
    par = {}
    def f(e):
        par.setdefault(e, e)
        while par[e] != e:
            par[e] = par[par[e]]; e = par[e]
        return e
    for i, t in ops.items():
        if t == 2:
            a, b, c, d, oi = cr[i]; oo = d if oi == b else b
            par[f(a)] = f(oo); par[f(oi)] = f(c)
    rest = [switch(x) if ops.get(i) == 1 else x for i, x in enumerate(cr) if ops.get(i) != 2]
    if not rest:
        return True
    pd = [tuple(f(e) for e in x[:4]) for x in rest]
    for _ in range(tries):
        try:
            W = snappy.Link(pd)
        except Exception:
            return False
        W.simplify('global')
        if len(W.crossings) == 0:
            return True
    return False


def search_cr(cr, comps, kmax, best=None, pure=False, name=''):
    """Best genus over at most kmax switch/band operations on this oriented diagram (with pure switches if pure)."""
    mu, n = len(comps), len(cr)
    comp = {e: i for i, cm in enumerate(comps) for e in cm}
    succ = {e: cm[(t + 1) % len(cm)] for cm in comps for t, e in enumerate(cm)}
    X = []
    for x in cr:
        a, b, c, d, oi = x; oo = d if oi == b else b
        assert succ[a] == c and succ[oi] == oo, name
        X.append((a, c, oi, oo, 1 if oi == d else -1))
    bestops = None
    for k in range(1, kmax + 1):
        for idxs in itertools.combinations(range(n), k):
            for types in itertools.product((1, 2), repeat=k):
                if not pure and 2 not in types:
                    continue                                   # pure switches: done in the first pass
                ops = dict(zip(idxs, types))
                s2 = dict(succ)
                for i, t in ops.items():
                    if t == 2:
                        a, c, oi, oo, _ = X[i]; s2[a] = oo; s2[oi] = c
                cyc, m = {}, 0
                for e in s2:
                    if e not in cyc:
                        g_ = e
                        while g_ not in cyc:
                            cyc[g_] = m; g_ = s2[g_]
                        m += 1
                par = list(range(mu))
                def f(u):
                    while par[u] != u:
                        par[u] = par[par[u]]; u = par[u]
                    return u
                for i in ops:
                    a, c, oi, oo, _ = X[i]
                    if comp[a] != comp[oi]:
                        par[f(comp[a])] = f(comp[oi])
                cF = len({f(u) for u in range(mu)})
                nS = sum(1 for t in ops.values() if t == 1); nT = k - nS
                tg = 2 * cF - mu - m + 2 * nS + nT
                if tg % 2 or tg < 0 or (best is not None and tg // 2 >= best):
                    continue
                acc = defaultdict(int)
                for i, (a, c, oi, oo, sg) in enumerate(X):
                    t = ops.get(i)
                    if t == 2:
                        continue
                    p, q = cyc[a], cyc[oi]
                    if p != q:
                        acc[(min(p, q), max(p, q))] += -sg if t == 1 else sg
                if any(acc.values()):
                    continue
                if final_pd_is_unlink(cr, ops):
                    best, bestops = tg // 2, ops
    return best, bestops


def extended(job):
    oriented, kmax, best = job
    name, suf = oriented.rsplit('_o', 1); flip = [int(ch) for ch in suf]
    cr, comps = to_cr(snappy.Link(name))
    if flip:
        cr, comps = reverse(cr, comps, flip)
    validate(cr, comps)
    best, bestops = search_cr(cr, comps, kmax, best, pure=False, name=oriented)
    return oriented, best, bestops


if __name__ == '__main__':
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    kmax = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    mode = sys.argv[3] if len(sys.argv) > 3 and sys.argv[3] in ('refined', 'all') else 'all'
    only = set(a for a in sys.argv[3:] if a not in ('refined', 'all'))
    src = os.path.join(HERE, 'unlink_upper_test.csv' if only else 'unlink_upper.csv')
    rows = list(csv.DictReader(open(src)))
    if mode == 'refined':
        keep = {r['link'] for r in rows if int(r['g_ref']) > int(r['g_cl'])}
        rows = [r for r in rows if r['link'] in keep]
    up = {r['link']: (int(r['g_upper']) if r['g_upper'] not in ('', 'None') else None) for r in rows}
    links = sorted({r['oriented'] for r in rows if r['status'] == 'OPEN' and (not only or r['link'] in only)
                     and (mode == 'all' or int(r['g_ref']) > int(r['g_cl']))})
    print(time.strftime('%H:%M'), f'{len(links)} oriented links left open by crossing changes alone', flush=True)
    with mp.Pool(workers) as pool:
        res = {nm: (b, ops) for nm, b, ops in pool.imap_unordered(extended, [(o, kmax, up[o.rsplit('_o', 1)[0]]) for o in links], chunksize=2)}
    out, summ, contra, settled = [], Counter(), [], defaultdict(set)
    for r in rows:
        if r['oriented'] in res:
            b, ops = res[r['oriented']]
            if ops is not None:
                r['g_upper'] = b; r['ops'] = ' '.join(f"{i}{'s' if t == 1 else 'b'}" for i, t in sorted(ops.items()))
            gref, gcl, gu = int(r['g_ref']), int(r['g_cl']), (int(r['g_upper']) if r['g_upper'] not in ('', 'None') else None)
            r['status'] = ('OPEN' if gu is None or gu > gref else 'CONTRADICTION' if gu < gref else
                           'SETTLED_REFINED' if gref > gcl else 'SETTLED_CLASSICAL')
        out.append(r); summ[(int(r['crossings']), r['status'])] += 1
        if r['status'] == 'CONTRADICTION': contra.append(r)
        if r['status'] == 'SETTLED_REFINED': settled[int(r['crossings'])].add(r['link'])
    keys = list(dict.fromkeys(k for r in out for k in r))
    with open(os.path.join(HERE, 'unlink_upper2_test.csv' if only else f'unlink_upper2_{mode}.csv'), 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(out)
    print(time.strftime('%H:%M'), 'oriented links by crossings and status (after band moves):')
    for c in sorted({k[0] for k in summ}):
        print(f'  {c:2d}:', {k[1]: v for k, v in summ.items() if k[0] == c})
    print('CONTRADICTIONS:', len(contra), [(r['oriented'], r['g_ref'], r['g_upper']) for r in contra[:10]])
    for c in sorted(settled):
        print(f'SETTLED_REFINED at {c} crossings: {len(settled[c])} links', sorted(settled[c])[:12])
