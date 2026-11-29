"""Theorem 9 twist hunt on the sigma-open knots of thm9_slice_hunt.csv.

Input: the 397 knots up to 15 crossings with s = 0, a non-constant pair and sigma(K) = 0 (the only ones where sigma does
not already block the -2 side; see thm9_slice_hunt_report.py).  On the table diagram of K and of its mirror mK, every
balanced ring around k strands (k = 2, 4; linking number 0) gets a right-handed full twist (twist_scan.py: arcs, twist,
Goeritz signature, fast_classify = determinant, then knot Floer homology: unknot, Fox-Milnor, tau, epsilon).
If the twisted knot J' is slice, the twisted side is H-slice in punctured CP^2 (blow-up, Nakamura Lemma 2.8): side K
needs s~c(K) >= 0 (first entry), side mK needs s~c(mK) >= 0 (second entry <= 0).  'danger' = the side with s~c = -2
((-2, 0): K; (0, 2): mK); a slice J' there is a VIOLATION of Theorem 9.  On the other side it is a passing test.
Results that fast_classify leaves 'open' are identified with SnapPy: RIBBON (RibbonLinks) and KI-slice (KnotInfo smooth
4-genus 0) are slice certificates like UNKNOT; KI-g4, T-s, T-pair (our table: s != 0 or a non-constant pair) prove
non-slice; the rest stay 'open'.
Usage: thm9_twist_hunt.py OUT.csv [WORKERS=6] [LIMIT]   (resumable per knot)"""
import csv, json, os, re, sys, time, multiprocessing as mp
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
HUNT = f'{HERE}/thm9_slice_hunt.csv'
FIELDS = ['knot', 'crossings', 'sc_K', 'minus_sc_mK', 'side', 'danger', 'strands', 'arc', 'dsigma', 'verdict', 'detail',
          'twisted_PD']
CERT = ('UNKNOT', 'RIBBON', 'KI-slice')
HT = re.compile(r'^K(\d+)([an])(\d+)$')
_G = {}


def init():
    import warnings; warnings.filterwarnings('ignore')
    sys.path.insert(0, HERE)
    from database_knotinfo import link_list
    _G['ki'] = {r['dt_name']: r['smooth_four_genus'] for r in link_list()[1:]}
    _G['pairs'] = {r['knot']: (r['s_Q'], r['sc_K'], r['minus_sc_mK']) for r in
                   csv.DictReader(open(f'{HERE}/thm9_small_pairs.csv'))}


def resolve(pd):
    """Identify a classically open knot; returns (verdict, detail)."""
    import spherogram
    U = spherogram.Link(pd); U.simplify('global')
    if len(U.crossings) == 0: return 'UNKNOT', 'simplifies to 0 crossings'
    try:
        names = [m.name() for m in U.exterior().identify()]
    except Exception:
        names = []
    base = f'cr={len(U.crossings)} id={"/".join(names) or "-"}'
    if any(n.startswith('ribbon_1_') for n in names): return 'RIBBON', base
    for n in names:
        m = HT.match(n)
        if not m: continue
        if int(m.group(1)) <= 13:
            g4 = _G['ki'].get(f'{m.group(1)}{m.group(2)}_{m.group(3)}', '')
            if g4 == '0': return 'KI-slice', base
            if g4.isdigit(): return 'KI-g4', f'g4={g4} ' + base
            return 'KI-unknown', f'g4={g4} ' + base
        s, a, b = _G['pairs'].get(n, ('', '', ''))
        if s not in ('', '0'): return 'T-s', f's={s} ' + base
        if a != '' and a != b: return 'T-pair', f'pair=({a},{b}) ' + base
        return 'open', base
    return 'open', base


def one(job):
    import snappy, spherogram
    from cc_scan import consecutive_pd
    from twist_scan import scan_side
    name, cr, a, b = job
    pd_K, _ = consecutive_pd(snappy.Link(name))
    danger_side = 'K' if a < 0 else 'mK'
    out = []
    for side in ('K', 'mK'):
        L = spherogram.Link(pd_K) if side == 'K' else spherogram.Link(pd_K).mirror()
        pd, n2 = consecutive_pd(L)
        for k in (2, 4):
            for arc, ds, v, det, pdj in scan_side(pd, n2, k):
                if v == 'open':
                    try:
                        v, d2 = resolve([tuple(x) for x in json.loads(pdj)])
                        det = det + ' | ' + d2
                    except Exception as e:
                        det = det + f' | resolve failed: {type(e).__name__}'
                keep = v in CERT + ('open', 'KI-unknown', 'BUG', 'ERROR')
                out.append([name, cr, a, b, side, side == danger_side, k, arc, ds, v, det, pdj if keep else ''])
    return name, out


def main():
    out_path = sys.argv[1]; workers = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    limit = int(sys.argv[3]) if len(sys.argv) > 3 else None
    seen, jobs = set(), []
    for r in csv.DictReader(open(HUNT)):
        if r['knot'] in seen: continue
        seen.add(r['knot'])
        a, b, sK = int(r['sc_K']), int(r['minus_sc_mK']), int(r['sigma_K'])
        if sK in ((0, 2) if a < 0 else (-2, 0)):
            jobs.append((r['knot'], int(r['crossings']), a, b))
    jobs.sort(key=lambda j: (j[1], j[0]))
    jobs = jobs[:limit] if limit else jobs
    done = {r['knot'] for r in csv.DictReader(open(out_path))} if os.path.exists(out_path) else set()
    todo = [j for j in jobs if j[0] not in done]
    print(time.strftime('%H:%M:%S'), f'{len(jobs)} sigma-open knots, {len(done)} done, {len(todo)} to run', flush=True)
    new_file = not os.path.exists(out_path)
    tally, t0 = Counter(), time.time()
    with open(out_path, 'a', newline='') as fh, mp.get_context('spawn').Pool(workers, initializer=init) as pool:
        w = csv.writer(fh)
        if new_file: w.writerow(FIELDS)
        for i, (name, rows) in enumerate(pool.imap_unordered(one, todo, chunksize=1), 1):
            w.writerows(rows); fh.flush()
            for r in rows:
                tally[('danger' if r[5] else 'safe', r[9])] += 1
                if r[5] and r[9] in CERT: print('   VIOLATION?', r[:11], flush=True)
                if r[9] == 'BUG': print('   BUG', r[:11], flush=True)
            if i % 20 == 0 or i == len(todo):
                print(time.strftime('%H:%M:%S'), f'{i}/{len(todo)} knots ({time.time() - t0:.0f} s): ' +
                      ', '.join(f'{s}:{v}={n}' for (s, v), n in sorted(tally.items())), flush=True)
    print('done', flush=True)


if __name__ == '__main__':
    sys.path.insert(0, HERE)
    main()
