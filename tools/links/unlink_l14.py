"""Explicit surfaces for the 14-crossing sample (2 Dec 2026, user's go): the orientations where the refined 4-ball bound
beats every classical bound (link_explore2_14_14_s5.csv, gain_B4_vs_all). For each, unlink_upper2.search_cr (crossing
changes and band moves, at most 4 operations) on SnapPy's diagram; if the best surface stays above the lower bound, up
to TRIALS alternative diagrams of the same oriented link from random Reidemeister moves, accepted only when the linking
numbers and the one-variable Alexander polynomial agree (as in unlink_hard3.py). Same genus count as Lemma 8.2.
Output tools/links/unlink_l14.csv, and unlink_l14.json with the diagram and operations of every surface found on an
alternative diagram. Usage: unlink_l14.py [WORKERS=6] [TRIALS=40]"""
import csv, json, os, random, sys, zlib
import multiprocessing as mp
from collections import Counter
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.expanduser('~/spc4-lab/tools/scan'))
import snappy
import sympy
from link_explore import to_cr
from stage4_data import reverse, validate
from unlink_upper2 import search_cr

T = sympy.symbols('t')
TRIALS = int(sys.argv[2]) if len(sys.argv) > 2 else 40


def oriented_invariants(cr):
    L = snappy.Link([tuple(x[:4]) for x in cr])
    lk = L.linking_matrix(); n = len(lk)
    V = sympy.Matrix(L.seifert_matrix())
    cs = list(sympy.Poly(sympy.expand((V - T * V.T).det()), T).all_coeffs())
    while cs and cs[-1] == 0:
        cs.pop()
    if cs and cs[0] < 0:
        cs = [-c for c in cs]
    return sorted(lk[i][j] for i in range(n) for j in range(i + 1, n)), cs


def work(job):
    o, low = job
    name, suf = o.rsplit('_o', 1); flip = [int(ch) for ch in suf]
    cr, comps = to_cr(snappy.Link(name))
    if flip:
        cr, comps = reverse(cr, comps, flip)
    validate(cr, comps)
    best, ops = search_cr(cr, comps, 4, None, pure=True, name=o)
    alt = None
    if best is None or best > low:
        inv0 = oriented_invariants(cr)
        random.seed(zlib.crc32(o.encode()))
        for trial in range(TRIALS):
            L = snappy.Link([tuple(x[:4]) for x in cr])
            L.backtrack(steps=random.randint(4, 10)); L.simplify('basic')
            if len(L.crossings) > 17:
                continue
            cr2, comps2 = to_cr(L); validate(cr2, comps2)
            b2, ops2 = search_cr(cr2, comps2, 4, best, pure=True, name=o)
            if ops2 and oriented_invariants(cr2) == inv0:
                best, ops = b2, ops2
                alt = dict(trial=trial, pd=[list(x[:4]) for x in cr2], components=comps2)
                if best <= low:
                    break
    opstr = ' '.join(f"{i}{'s' if t == 1 else 'b'}" for i, t in sorted(ops.items())) if ops else ''
    return o, low, best, opstr, alt


if __name__ == '__main__':
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    rows = [r for r in csv.DictReader(open(os.path.join(HERE, 'link_explore2_14_14_s5.csv'))) if r.get('gain_B4_vs_all') == 'True']
    jobs = [(r['oriented'], int(r['g_B4'].split('->')[1])) for r in rows]
    cl = {r['oriented']: int(r['g_B4'].split('->')[0]) for r in rows}
    with mp.Pool(workers) as pool:
        res = list(pool.imap_unordered(work, jobs))
    out, alts, c = [], {}, Counter()
    for o, low, best, opstr, alt in res:
        st = 'OPEN' if best is None or best > low else 'CONTRADICTION' if best < low else 'SETTLED'
        c[st] += 1
        out.append(dict(oriented=o, link=o.rsplit('_o', 1)[0], g_classical=cl[o], lower=low, upper=best, status=st,
                        surface=(f'alternative diagram, ops {opstr}' if alt else f'SnapPy diagram, ops {opstr}') if opstr else ''))
        if alt and opstr:
            alts[o] = dict(alt, genus=best, ops=opstr)
    out.sort(key=lambda r: r['oriented'])
    with open(os.path.join(HERE, 'unlink_l14.csv'), 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
    json.dump(alts, open(os.path.join(HERE, 'unlink_l14.json'), 'w'), indent=1)
    print(dict(c), '| settled values:', dict(Counter(r['upper'] for r in out if r['status'] == 'SETTLED')),
          '| links fully settled:', len({r['link'] for r in out}) - len({r['link'] for r in out if r['status'] != 'SETTLED'}), 'of', len({r['link'] for r in out}))
    print('open:', [(r['oriented'], r['lower'], r['upper']) for r in out if r['status'] != 'SETTLED'])
