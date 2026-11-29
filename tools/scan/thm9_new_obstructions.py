"""Theorem 9 as an obstruction on small knots (27 Nov 2026).

For every knot up to 15 crossings with s = 0 and s~c != s (thm9_small_pairs.csv: pairs (sc_K, minus_sc_mK) =
(s~c(K), -s~c(mirror K))), Theorem 9 (H-slice in punctured CP^2, MMSW convention => s~c >= 0) says:
  (-2, 0): K is not H-slice in punctured CP^2        (side CP2)
  ( 0, 2): K is not H-slice in punctured CP^2-bar    (side CP2bar; the mirror is not H-slice in CP^2)
Since s = 0, MMSW's s-bound says nothing on either side. This script asks whether the other standard obstructions
already see the same side:
  - Levine-Tristram signatures. Our reading (unchecked; derived from the eigenspaces of the cyclic branched covers of
    the 4-manifold along a null-homologous disk, as in Viro/Gilmer): H-slice in CP^2 => sigma_w(K) in [-2, 0] for
    every w on the unit circle that is not a root of the Alexander polynomial, in the standard convention
    sigma(right-handed trefoil) = -2; H-slice in CP^2-bar => [0, 2].
  - tau [Ozsvath-Szabo 2003, Thm 1.1: 2 tau + |[S]| + [S].[S] <= 2g in negative-definite W]: H-slice in CP^2-bar
    => tau <= 0, so H-slice in CP^2 => tau >= 0.
Conventions are calibrated, not assumed: K3a1 has s = 2 in our table (the right-handed trefoil, H-slice in CP^2 by
one positive-to-negative crossing change); the script checks s = 2 tau and (alternating knots) s = -sigma on all
knots up to 11 crossings before using tau and sigma.
Output: thm9_new_obstructions.csv and a summary on stdout. Usage: thm9_new_obstructions.py [workers]
"""
import csv, os, sys
import multiprocessing as mp
from collections import Counter
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PAIRS = f'{HERE}/thm9_small_pairs.csv'
OUT = f'{HERE}/thm9_new_obstructions.csv'
GRID = 2000


def lt_values(V):
    """Levine-Tristram signatures, standard convention (spherogram's Seifert matrix gives +2 on the right-handed
    trefoil, so the sign is flipped). Returns (sigma at w = -1, sorted distinct values on non-root points, flags).
    Points: midpoints of the arcs between unit-circle roots of det(V - t V^T), plus a grid of GRID points on the
    upper half circle (catches arcs that a lost root would merge)."""
    V = np.array(V, dtype=float)
    if V.size == 0:
        return 0, [0], ''
    pts = {0.5}
    try:
        from scipy.linalg import eigvals
        ev = eigvals(V, V.T)
        th = sorted({float(np.angle(t) / (2 * np.pi)) % 1.0 for t in ev if np.isfinite(t) and abs(abs(t) - 1) < 1e-4})
        th = [x for x in th if 1e-9 < x < 0.5 - 1e-9]
        prev = 0.0
        for x in th + [0.5]:
            pts.add((prev + x) / 2); prev = x
    except Exception:
        pass
    pts |= {(k + 0.5) / (2 * GRID) for k in range(GRID)}
    flags, vals, s_half = [], set(), None
    for p in sorted(pts):
        w = np.exp(2j * np.pi * p)
        M = (1 - w) * V + (1 - np.conj(w)) * V.T
        lam = np.linalg.eigvalsh(M)
        tol = 1e-9 * max(1.0, float(np.abs(lam).max()))
        if np.any(np.abs(lam) < tol):
            continue                      # at (or numerically at) a root: not used
        sig = -(int((lam > 0).sum()) - int((lam < 0).sum()))
        vals.add(sig)
        if p == 0.5:
            s_half = sig
    if s_half is None:
        flags.append('sigma(-1) degenerate')
    return s_half, sorted(vals), ';'.join(flags)


def work(name):
    import snappy
    try:
        L = snappy.Link(name)
        s_half, vals, flags = lt_values(L.seifert_matrix())
        h = L.knot_floer_homology()
        return name, s_half, vals, h['tau'], h.get('epsilon'), h.get('nu'), flags
    except Exception as e:
        return name, None, [], None, None, None, f'error {type(e).__name__}: {str(e)[:80]}'


def side_of(r):
    a, b = int(r['sc_K']), int(r['minus_sc_mK'])
    return {(-2, 0): 'CP2', (0, 2): 'CP2bar', (-2, 2): 'both'}.get((a, b), f'other{(a, b)}')


def blocks(side, sig, vals, tau):
    """Which classical obstructions rule out H-sliceness on this side (standard sigma convention)."""
    lo, hi = (-2, 0) if side == 'CP2' else (0, 2)
    by_sigma = sig is not None and not (lo <= sig <= hi)
    by_lt = any(not (lo <= v <= hi) for v in vals)
    by_tau = tau is not None and (tau < 0 if side == 'CP2' else tau > 0)
    return by_sigma, by_lt, by_tau


def main():
    nw = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    P = {r['knot']: r for r in csv.DictReader(open(PAIRS))}
    # 1. calibration on all knots up to 11 crossings
    cal = [k for k, r in P.items() if int(r['crossings']) <= 11]
    with mp.Pool(nw) as pool:
        C = {x[0]: x for x in pool.map(work, cal, chunksize=20)}
    s2t = Counter('s=2tau' if int(P[k]['s_Q']) == 2 * C[k][3] else ('s=-2tau' if int(P[k]['s_Q']) == -2 * C[k][3] else 'other')
                  for k in cal if C[k][3] is not None)
    alt = [k for k in cal if 'a' in k[1:] and C[k][1] is not None]
    ssig = Counter('s=-sigma' if int(P[k]['s_Q']) == -C[k][1] else ('s=+sigma' if int(P[k]['s_Q']) == C[k][1] else 'other') for k in alt)
    print(f'calibration on {len(cal)} knots <= 11 crossings: {dict(s2t)}; alternating ({len(alt)}): {dict(ssig)}')
    k3 = C['K3a1']; print(f'K3a1: s = {P["K3a1"]["s_Q"]}, sigma = {k3[1]}, tau = {k3[3]}')
    if s2t['s=-2tau'] > s2t['s=2tau'] / 10 or ssig['s=+sigma'] > 0 or k3[1] != -2 or k3[3] != 1:
        sys.exit('CALIBRATION FAILED: conventions disagree, stopping')
    # 2. all s = 0 knots with s~c != s
    todo = [k for k, r in P.items() if int(r['crossings']) <= 15 and int(r['s_Q']) == 0
            and not (r['sc_K'] == r['s_Q'] == r['minus_sc_mK'])]
    print(f'{len(todo)} knots <= 15 crossings with s = 0 and s~c != s; running ({nw} workers)', flush=True)
    with mp.Pool(nw) as pool:
        R = pool.map(work, todo, chunksize=25)
    rows = []
    for name, sig, vals, tau, eps, nu, flags in R:
        r = P[name]; side = side_of(r)
        bs, bl, bt = blocks(side, sig, vals, tau) if side in ('CP2', 'CP2bar') else (None, None, None)
        rows.append(dict(knot=name, crossings=r['crossings'], s=r['s_Q'], sc_K=r['sc_K'], minus_sc_mK=r['minus_sc_mK'],
                         side=side, sigma=sig, lt_values=' '.join(map(str, vals)), tau=tau, epsilon=eps, nu=nu,
                         by_sigma=bs, by_lt=bl, by_tau=bt,
                         thm9_only=(None if bs is None else not (bs or bl or bt)), flags=flags))
    with open(OUT, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    # 3. summary
    print('sides:', dict(Counter(r['side'] for r in rows)), '| errors/flags:', sum(bool(r['flags']) for r in rows))
    ok = [r for r in rows if r['side'] in ('CP2', 'CP2bar') and not r['flags']]
    print(f'sigma(-1) blocks the same side: {sum(r["by_sigma"] for r in ok)}; sigma(-1) = 0: {sum(r["sigma"] == 0 for r in ok)}')
    print(f'  of those with sigma(-1) = 0: Levine-Tristram blocks {sum(r["by_lt"] for r in ok if r["sigma"] == 0)}, '
          f'tau blocks {sum(r["by_tau"] for r in ok if r["sigma"] == 0)}, '
          f'tau but not LT {sum(r["by_tau"] and not r["by_lt"] for r in ok if r["sigma"] == 0)}')
    new = [r for r in ok if r['thm9_only']]
    print(f'THEOREM 9 ONLY (s, sigma_w, tau all silent on that side): {len(new)}')
    print('  by crossings:', sorted(Counter(int(r['crossings']) for r in new).items()),
          '| sides:', dict(Counter(r['side'] for r in new)), '| epsilon:', dict(Counter(r['epsilon'] for r in new)))
    print('  smallest:', ', '.join(f'{r["knot"]} ({r["side"]})' for r in sorted(new, key=lambda r: (int(r['crossings']), r['knot']))[:15]))
    print('wrote', OUT)


if __name__ == '__main__':
    main()
