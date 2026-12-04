"""Robertello's Arf invariant of proper links (4 Dec 2026; added after the review REVIEW_links_v1.md, issue S1).
A link is proper if each component has even total linking number with the others; then Arf(L) is the Arf invariant of
any knot obtained by fusing the components along orientation-compatible bands [Robertello 1965]. If Arf(L) = 1, L
bounds no connected planar surface in B^4 (paper, Lemma lem:arf), so its 4-ball genus is at least 1.
Fusion: oriented smoothings at the crossings of a spanning tree of the component graph (two different trees are computed
and must agree). Arf(K) = 0 iff det(K) = |Delta_K(-1)| = +-1 mod 8 [Levine]; det from the Seifert matrix by exact
integer elimination. Computed for every oriented link of link_explore2_*.csv whose classical lower bound (s-type and
signature) is 0, i.e. wherever Arf can raise the bound; validated against LinkInfo's arf_invariant on LinkInfo's PDs.
Output tools/links/arf.csv. Usage: arf.py [WORKERS=6]"""
import ast, csv, math, os, re, sys
import multiprocessing as mp
from collections import Counter
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.expanduser('~/spc4-lab/tools/scan'))
import snappy
from link_explore import to_cr
from stage4_data import reverse, validate

EXPLORE = ['link_explore2_2_11.csv', 'link_explore2_12_12.csv', 'link_explore2_13_13.csv', 'link_explore2_14_14_s5.csv']
gen = lambda B, mu: max(0, math.ceil((B - mu + 1) / 2))
iv = lambda x: int(x) if x not in ('', 'None', None) else None


def bareiss_det(M):
    M = [list(r) for r in M]; n = len(M)
    if n == 0:
        return 1
    sign, prev = 1, 1
    for k in range(n - 1):
        if M[k][k] == 0:
            for i in range(k + 1, n):
                if M[i][k] != 0:
                    M[k], M[i] = M[i], M[k]; sign = -sign; break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return sign * M[n - 1][n - 1]


def proper_and_tree_orders(cr, comps):
    comp = {e: i for i, cm in enumerate(comps) for e in cm}; mu = len(comps)
    tot = [0] * mu
    for a, b, c, d, oi in cr:
        i, j = comp[a], comp[oi]
        if i != j:
            sg = 1 if oi == d else -1; tot[i] += sg; tot[j] += sg     # twice the total linking number of i and of j
    return all((t // 2) % 2 == 0 for t in tot), comp


def fusion_arf(cr, comps, comp, order):
    mu = len(comps); par = list(range(mu))
    def f(u):
        while par[u] != u:
            par[u] = par[par[u]]; u = par[u]
        return u
    which = set()
    for x in order:
        a, b, c, d, oi = cr[x]; i, j = comp[a], comp[oi]
        if f(i) != f(j):
            par[f(i)] = f(j); which.add(x)
    rep = {}
    def r(e):
        rep.setdefault(e, e)
        while rep[e] != e:
            rep[e] = rep[rep[e]]; e = rep[e]
        return e
    for x in which:
        a, b, c, d, oi = cr[x]; oo = d if oi == b else b
        rep[r(a)] = r(oo); rep[r(oi)] = r(c)
    pd = [tuple(r(e) for e in cr[x][:4]) for x in range(len(cr)) if x not in which]
    if not pd:
        return 0
    K = snappy.Link(pd)
    assert len(K.link_components) == 1, 'fusion did not give a knot'
    if len(K.crossings) == 0:
        return 0
    V = K.seifert_matrix(); n = len(V)
    det = abs(bareiss_det([[V[i][j] + V[j][i] for j in range(n)] for i in range(n)]))
    return 0 if det % 8 in (1, 7) else 1


def arf_of(cr, comps):
    """(proper, Arf or None)."""
    proper, comp = proper_and_tree_orders(cr, comps)
    if not proper:
        return False, None
    a1 = fusion_arf(cr, comps, comp, range(len(cr)))
    a2 = fusion_arf(cr, comps, comp, reversed(range(len(cr))))
    assert a1 == a2, 'Arf depends on the bands'
    return True, a1


def job_table(o):
    name, suf = o.rsplit('_o', 1); flip = [int(ch) for ch in suf]
    cr, comps = to_cr(snappy.Link(name))
    if flip:
        cr, comps = reverse(cr, comps, flip)
    validate(cr, comps)
    return o, arf_of(cr, comps)


def job_linkinfo(args):
    name, pd = args
    cr, comps = to_cr(snappy.Link(pd)); validate(cr, comps)
    return name, arf_of(cr, comps)


if __name__ == '__main__':
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    todo = []
    for fn in EXPLORE:
        for r in csv.DictReader(open(os.path.join(HERE, fn))):
            if r.get('missing') == 'True':
                continue
            mu = int(r['mu'])
            st = [abs(v) for v in (iv(r[k]) for k in ('s', 's_m', 'sF2', 'sF3', 'sF2_m', 'sF3_m')) if v is not None]
            if max(gen(max(st), mu), gen(int(r['sig_abs']), mu)) == 0:
                todo.append(r['oriented'])
    csv.field_size_limit(10 ** 9)
    src = os.path.expanduser('~/spc4-lab/downloads/database_knotinfo_2026-11-29/unpacked/database_knotinfo/csv_data/linkinfo_data_complete.csv')
    li = []
    for r in csv.DictReader(open(src, encoding='utf-8', errors='replace'), delimiter='|'):
        if r['name'].startswith('L') and r.get('arf_invariant', '').strip() in ('0', '1'):
            li.append((r['name'], [tuple(x) for x in ast.literal_eval(r['pd_notation_vector'].replace('{', '[').replace('}', ']'))], int(r['arf_invariant'])))
    print(f'{len(todo)} oriented links with classical lower bound 0; {len(li)} LinkInfo entries with an Arf value', flush=True)
    with mp.Pool(workers) as pool:
        res = dict(pool.imap_unordered(job_table, todo, chunksize=16))
        lres = dict(pool.imap_unordered(job_linkinfo, [(n, p) for n, p, _ in li], chunksize=16))
    agree = sum(1 for n, _, a in li if lres[n] == (True, a)); bad = [(n, a, lres[n]) for n, _, a in li if lres[n] != (True, a)]
    print(f'LinkInfo validation: {agree} of {len(li)} agree; disagreements: {bad[:10]}')
    with open(os.path.join(HERE, 'arf.csv'), 'w', newline='') as fh:
        w = csv.writer(fh); w.writerow(['oriented', 'proper', 'arf'])
        for o in sorted(res):
            p, a = res[o]; w.writerow([o, p, '' if a is None else a])
    print('table rows:', dict(Counter((p, a) for p, a in res.values())))
