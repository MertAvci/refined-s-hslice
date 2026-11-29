"""Conjecture A scan: for each of Dunfield-Gong's 890 knots with s~c != 0 (and s = 0), change each positive crossing
to negative (in both chiralities) and test whether the result could be slice.
A positive->negative change giving a slice knot makes the original knot H-slice in CP^2; on the side with s~c = -2 that
would contradict Conjecture A (H-slice in #nCP^2 => s~c >= 0).
Filters (any one proves the changed knot is NOT slice): signature != 0, determinant not a square, Fox-Milnor fails,
tau != 0, epsilon != 0.  Survivors are 'open'; an unknot result is flagged 'UNKNOT' (slice).
Usage: python cc_scan.py OUT.csv [WORKERS] [LIMIT]"""
import bz2, csv, json, os, sys, multiprocessing as mp
from collections import Counter
from math import isqrt
import spherogram, sympy

DATA = os.path.expanduser('~/spc4-lab/tools/downloads/dg_data')
T = sympy.symbols('t')


def det_int(M):
    A = [row[:] for row in M]; n = len(A); sign, prev = 1, 1
    if n == 0: return 1
    for k in range(n - 1):
        if A[k][k] == 0:
            sw = next((i for i in range(k + 1, n) if A[i][k] != 0), None)
            if sw is None: return 0
            A[k], A[sw] = A[sw], A[k]; sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return sign * A[n - 1][n - 1]


def signature(S):
    """Exact signature of a symmetric integer matrix by congruence diagonalisation over Q."""
    from fractions import Fraction
    A = [[Fraction(x) for x in row] for row in S]; n = len(A); pos = neg = 0
    for k in range(n):
        if A[k][k] == 0:
            j = next((j for j in range(k + 1, n) if A[j][j] != 0), None)
            if j is not None:
                A[k], A[j] = A[j], A[k]
                for row in A: row[k], row[j] = row[j], row[k]
            else:
                j = next((j for j in range(k + 1, n) if A[k][j] != 0), None)
                if j is None: continue
                for c in range(n): A[k][c] += A[j][c]
                for r in range(n): A[r][k] += A[r][j]
        p = A[k][k]
        pos, neg = pos + (p > 0), neg + (p < 0)
        for i in range(k + 1, n):
            f = A[i][k] / p
            if f:
                for c in range(k, n): A[i][c] -= f * A[k][c]
    return pos - neg


def alexander(V):
    """Delta(t) = det(V - t V^T), normalised (no t^k factor, positive leading coefficient), as a sympy Poly."""
    m = len(V)
    pts = [(x, det_int([[V[i][j] - x * V[j][i] for j in range(m)] for i in range(m)])) for x in range(-(m // 2), m - m // 2 + 1)]
    p = sympy.Poly(sympy.interpolate(pts, T), T)
    c = p.all_coeffs()
    while c and c[-1] == 0: c.pop()
    if c[0] < 0: c = [-x for x in c]
    return sympy.Poly(c, T)


def fox_milnor_ok(p):
    _, facs = sympy.factor_list(p.as_expr())
    mult = Counter()
    for f, m in facs:
        c = sympy.Poly(f, T).all_coeffs()
        while c and c[-1] == 0: c.pop()
        if len(c) <= 1: continue
        if c[0] < 0: c = [-x for x in c]
        mult[tuple(c)] += m
    for key, m in mult.items():
        r = list(reversed(key)); r = [-x for x in r] if r[0] < 0 else r
        rk = tuple(r)
        if rk == key:
            if m % 2: return False
        elif mult.get(rk, 0) != m: return False
    return True


def classify(pd):
    """Return (verdict, details) for the knot with this PD code."""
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
    h = L.knot_floer_homology()
    if h['tau'] != 0 or h['epsilon'] != 0: return 'HFK', f"tau={h['tau']} eps={h['epsilon']}"
    return 'open', f'det={det} alex={A.as_expr()} crossings_after_simplify={len(U.crossings)}'


def consecutive_pd(L):
    pd = [tuple(x) for x in L.PD_code()]
    n2 = 2 * len(pd)
    assert all(c == (a + 1) % n2 for a, b, c, d in pd), 'PD labels are not consecutive along the knot'
    return pd, n2


def one(args):
    name, cls, pd_text = args
    K = spherogram.Link([tuple(x) for x in json.loads(pd_text)])
    sc_side = 'K' if cls == '(-2,0)' else 'mK'          # side with s~c = -2, if KnotJob and spherogram agree on chirality
    out = []
    for side, L in (('K', K), ('mK', K.mirror())):
        pd, n2 = consecutive_pd(L)
        w = sum(c.sign for c in spherogram.Link(pd).crossings)
        for i, (a, b, c, d) in enumerate(pd):
            if (b - d) % n2 != 1: continue              # positive crossing: over-strand runs d -> b
            new = pd[:i] + [(d, a, b, c)] + pd[i + 1:]   # changed to negative
            Lc = spherogram.Link(new)
            w2 = sum(x.sign for x in Lc.crossings)
            if w2 != w - 2 or len(Lc.link_components) != 1:
                out.append((name, cls, side, side == sc_side, i, 'ERROR', f'writhe {w}->{w2}', json.dumps(new))); continue
            try:
                v, det = classify(new)
            except Exception as e:
                v, det = 'ERROR', f'{type(e).__name__}: {e}'[:200]
            out.append((name, cls, side, side == sc_side, i, v, det, json.dumps(new) if v in ('open', 'UNKNOT', 'ERROR') else ''))
    return out


if __name__ == '__main__':
    out_path = sys.argv[1]; workers = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    limit = int(sys.argv[3]) if len(sys.argv) > 3 else None
    knots = {r['name']: r['CLS_red'] for r in csv.DictReader(open(os.path.join(DATA, 'sc_nonzero.csv')))}
    jobs = []
    with bz2.open(os.path.join(DATA, 'PD_codes.csv.bz2'), 'rt') as fh:
        for r in csv.DictReader(fh):
            if r['name'] in knots: jobs.append((r['name'], knots[r['name']], r['PD_code']))
    jobs = jobs[:limit] if limit else jobs
    print(f'{len(jobs)} knots (of {len(knots)} with s~c != 0)', flush=True)
    tally = Counter()
    with open(out_path, 'w', newline='') as fh, mp.get_context('fork').Pool(workers) as pool:
        w = csv.writer(fh); w.writerow(['knot', 'CLS_red', 'side', 'sc_minus2_side', 'crossing', 'verdict', 'detail', 'changed_PD'])
        for k, rows in enumerate(pool.imap_unordered(one, jobs, chunksize=1), 1):
            w.writerows(rows); fh.flush()
            for r in rows: tally[(r[5], r[3])] += 1
            if k % 100 == 0 or k == len(jobs): print(f'{k}/{len(jobs)} knots: ' + ', '.join(f'{v}{"*" if s else ""}={n}' for (v, s), n in sorted(tally.items())), flush=True)
    print('(* = on the s~c = -2 side under the default chirality convention)')
