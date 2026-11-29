"""Theorem 9 counterexample hunt: crossing changes into slice knots, not only into the unknot.

Input: every prime knot up to 15 crossings with s = 0 and a non-constant pair (s~c(K), -s~c(mK)) in thm9_small_pairs.csv
(7,148 knots).  Every crossing of the table diagram (SnapPy's PD code, the diagram behind the pairs table) is changed and
the result K' is classified.  If K' is slice, K is H-slice: a positive crossing (b - d = 1 mod 2n) gives punctured CP^2
and the first entry must be >= 0; a negative one gives punctured CP^2-bar and the second entry must be <= 0 (the rule of
thm9_small.py, where K' was the unknot; the proof only uses a slice disk for K').
Side of a change: 'danger' if a slice K' would violate Theorem 9 (positive crossing of a (-2, 0) knot, negative crossing
of a (0, 2) knot), 'safe' otherwise (a slice K' is then a passing sharp test, s = 0).
Verdicts, first that applies:
  ERROR                 the changed diagram is not a knot with writhe changed by 2 (should not happen)
  sig, det, FM          signature != 0, determinant not a square, Fox-Milnor fails: K' not slice
  UNKNOT                the diagram simplifies to 0 crossings, or the knot group is Z: K' slice
  HFK                   tau != 0 or epsilon != 0: K' not slice
  then SnapPy identify() on the simplified diagram:
  RIBBON                matches a ribbon knot of SnapPy's RibbonLinks table: K' slice
  KI-slice / KI-g4      KnotInfo smooth 4-genus (known for all knots <= 12 crossings and all but 19 with 13) is 0 / > 0
  KI-unknown            KnotInfo lists an interval
  T-s / T-pair          our table (<= 15 crossings): s != 0, or a non-constant pair: K' not slice
  composite             no identification, but the diagram splits as a visible connected sum (factors listed)
  open                  none of the above
Certificates of sliceness: UNKNOT, RIBBON, KI-slice.  On the danger side each one is a VIOLATION.
sigma_K: signature of K (spherogram's Seifert matrix; sigma(K3a1) = +2, the sign of s).  A crossing change moves sigma by
0 or 2 (positive -> negative lowers it), so if sigma_K already rules out a slice result on the danger side the test
cannot fail for classical reasons; only the other knots test s~c beyond sigma.
Usage: thm9_slice_hunt.py OUT.csv [WORKERS=6] [LIMIT]   (resumable: knots already in OUT.csv are skipped)"""
import csv, os, re, sys, time, multiprocessing as mp
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
PAIRS = f'{HERE}/thm9_small_pairs.csv'
FIELDS = ['knot', 'crossings', 's_Q', 'sc_K', 'minus_sc_mK', 'sigma_K', 'crossing', 'sign', 'side', 'verdict', 'detail', 'changed_PD']
CERT = ('UNKNOT', 'RIBBON', 'KI-slice')
HT = re.compile(r'^K(\d+)([an])(\d+)$')
_G = {}


def init():
    """Worker setup (spawned processes, so every worker opens its own SnapPy databases)."""
    import warnings; warnings.filterwarnings('ignore')
    from database_knotinfo import link_list
    _G['ki'] = {r['dt_name']: r['smooth_four_genus'] for r in link_list()[1:]}
    _G['pairs'] = {r['knot']: (r['s_Q'], r['sc_K'], r['minus_sc_mK']) for r in csv.DictReader(open(PAIRS))}


def identify(U):
    import snappy
    try:
        return [m.name() for m in U.exterior().identify()]
    except Exception:
        return []


def classify(pd):
    import spherogram
    from cc_scan import signature, det_int, alexander, fox_milnor_ok
    from math import isqrt
    L = spherogram.Link(pd)
    V = [list(map(int, row)) for row in L.seifert_matrix()]
    S = [[V[i][j] + V[j][i] for j in range(len(V))] for i in range(len(V))]
    sig = signature(S)
    if sig != 0: return 'sig', f'sigma={sig}'
    det = abs(det_int(S))
    if isqrt(det) ** 2 != det: return 'det', f'det={det}'
    A = alexander(V)
    if not fox_milnor_ok(A): return 'FM', str(A.as_expr())
    U = L.copy(); U.simplify('global')
    if len(U.crossings) == 0: return 'UNKNOT', 'simplifies to 0 crossings'
    G = U.exterior().fundamental_group()
    if G.num_generators() == 1 and len(G.relators()) == 0: return 'UNKNOT', 'knot group Z'
    h = L.knot_floer_homology()
    if h['tau'] != 0 or h['epsilon'] != 0: return 'HFK', f"tau={h['tau']} eps={h['epsilon']}"
    names = identify(U)
    base = f'det={det} cr={len(U.crossings)} id={"/".join(names) or "-"}'
    if any(n.startswith('ribbon_1_') for n in names): return 'RIBBON', base
    for n in names:
        m = HT.match(n)
        if not m: continue
        c = int(m.group(1))
        if c <= 13:
            g4 = _G['ki'].get(f'{c}{m.group(2)}_{m.group(3)}', '')
            if g4 == '0': return 'KI-slice', base
            if g4.isdigit(): return 'KI-g4', f'g4={g4} ' + base
            return 'KI-unknown', f'g4={g4} ' + base
        s, a, b = _G['pairs'].get(n, ('', '', ''))
        if s not in ('', '0'): return 'T-s', f's={s} ' + base
        if a != '' and a != b: return 'T-pair', f'pair=({a},{b}) ' + base
    if not names:
        try:
            parts = U.deconnect_sum(destroy_original=False)
        except Exception:
            parts = [U]
        if len(parts) > 1:
            return 'composite', base + ' factors=' + ' # '.join(
                ('/'.join(identify(P)) or f'{len(P.crossings)}cr') for P in parts)
    return 'open', base


def one(job):
    import snappy, spherogram
    from cc_scan import consecutive_pd
    name, cr, s, a, b = job
    pd, n2 = consecutive_pd(snappy.Link(name))
    pos = [(y - w) % n2 == 1 for x, y, z, w in pd]
    wr = sum(1 if q else -1 for q in pos)
    from cc_scan import signature
    V = [list(map(int, row)) for row in spherogram.Link(pd).seifert_matrix()]
    sK = signature([[V[i][j] + V[j][i] for j in range(len(V))] for i in range(len(V))])
    out = []
    for i, (x, y, z, w) in enumerate(pd):
        new = pd[:i] + [(w, x, y, z) if pos[i] else (y, z, w, x)] + pd[i + 1:]
        sign = '+' if pos[i] else '-'
        side = 'danger' if (pos[i] and a < 0) or (not pos[i] and b > 0) else 'safe'
        Lc = spherogram.Link(new)
        if sum(c.sign for c in Lc.crossings) != wr + (-2 if pos[i] else 2) or len(Lc.link_components) != 1:
            v, det = 'ERROR', 'writhe or components'
        else:
            try:
                v, det = classify(new)
            except Exception as e:
                v, det = 'ERROR', f'{type(e).__name__}: {e}'[:200]
        keep = v in CERT + ('open', 'composite', 'KI-unknown', 'ERROR')
        out.append([name, cr, s, a, b, sK, i, sign, side, v, det, str(new) if keep else ''])
    return out


def main():
    out_path = sys.argv[1]; workers = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    limit = int(sys.argv[3]) if len(sys.argv) > 3 else None
    jobs = []
    for r in csv.DictReader(open(PAIRS)):
        if r['s_Q'] != '0' or r['sc_K'] == '': continue
        a, b = int(r['sc_K']), int(r['minus_sc_mK'])
        if a < 0 or b > 0: jobs.append((r['knot'], int(r['crossings']), 0, a, b))
    jobs.sort(key=lambda j: (j[1], j[0]))
    jobs = jobs[:limit] if limit else jobs
    done = set()
    if os.path.exists(out_path):
        done = {r['knot'] for r in csv.DictReader(open(out_path))}
    todo = [j for j in jobs if j[0] not in done]
    print(time.strftime('%H:%M:%S'), f'{len(jobs)} knots, {len(done)} done, {len(todo)} to run, {workers} workers', flush=True)
    tally, t0 = Counter(), time.time()
    new_file = not os.path.exists(out_path)
    with open(out_path, 'a', newline='') as fh, mp.get_context('spawn').Pool(workers, initializer=init) as pool:
        w = csv.writer(fh)
        if new_file: w.writerow(FIELDS)
        for k, rows in enumerate(pool.imap_unordered(one, todo, chunksize=4), 1):
            w.writerows(rows); fh.flush()
            for r in rows:
                tally[(r[8], r[9])] += 1
                if r[9] in CERT and r[8] == 'danger':
                    print('   VIOLATION?', r[:11], flush=True)
            if k % 250 == 0 or k == len(todo):
                print(time.strftime('%H:%M:%S'), f'{k}/{len(todo)} knots ({time.time() - t0:.0f} s): ' +
                      ', '.join(f'{s}:{v}={n}' for (s, v), n in sorted(tally.items())), flush=True)
    print('done', flush=True)


if __name__ == '__main__':
    sys.path.insert(0, HERE)
    main()
