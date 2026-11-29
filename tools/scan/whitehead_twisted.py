"""Calibration of the Whitehead tests (28 Nov 2026): s~c of twisted positive Whitehead doubles D+(K, t).
Question: can a Whitehead double have s~c != s at all? If none ever does, the (0, 0) results of the untwisted tests
(whitehead_family.csv) say little; if some do, those tests had something to detect.
For each companion K (braid word) and framing t, build D+(K, t) (positive clasp, t full twists in the band, i.e.
t - e extra full twists on top of the blackboard framing e) and check it:
  - det = |4t + 1| (the Alexander polynomial of D+(K,t) is -t x + (2t+1) - t/x);
  - knot Floer genus 1 (t != 0 or K nontrivial) and tau = 1 if t < 2 tau(K), else 0 [Hedden].
Then KnotJob -s0 -scr. Output: tools/scan/whitehead_twisted.csv. Usage: whitehead_twisted.py"""
import csv, os, re, sys, time
import snappy, sympy
from whitehead_double import Slices
from whitehead_family import closure, hfk, knotjob
from cc_scan import consecutive_pd

HERE = os.path.dirname(os.path.abspath(__file__))
RUN = os.path.expanduser('~/spc4-lab/runs/whitehead_twisted')
OUT = f'{HERE}/whitehead_twisted.csv'
COMP = [('T(2,3)', [1] * 3, 2), ('T(2,-3)', [-1] * 3, 2), ('4_1', [1, -2, 1, -2], 3),
        ('T(2,5)', [1] * 5, 2), ('T(2,-5)', [-1] * 5, 2)]


def double(word, n, t):
    D = Slices()
    for i in range(2 * n): D.birth(i)
    D.birth(1); D.cross(0, 'BL'); D.cross(2, 'BL'); D.death(1)               # positive clasp
    e = sum(1 if g > 0 else -1 for g in word); extra = t - e
    for _ in range(2 * abs(extra)): D.cross(0, 'BL' if extra > 0 else 'BR')  # framing t
    for g in word:
        p = 2 * (abs(g) - 1)
        for i in (p + 1, p, p + 2, p + 1): D.cross(i, 'BL' if g > 0 else 'BR')
    for i in reversed(range(2 * n)): D.death(i)
    pd, comps = D.pd()
    return snappy.Link(pd), comps


def main():
    os.makedirs(RUN, exist_ok=True)
    F = ['companion', 'tau_K', 't', 'crossings', 'det_ok', 'genus', 'tau', 'tau_expected', 'checks', 's', 'pair', 'refined', 'seconds']
    w = csv.DictWriter(open(OUT, 'w', newline=''), F); w.writeheader()
    for label, word, n in COMP:
        tK = hfk(closure(word, n))[1]
        for t in range(2 * tK - 4, 2 * tK + 5):
            t0 = time.time()
            W, comps = double(word, n, t)
            V = sympy.Matrix(W.seifert_matrix()); det = abs((V + V.T).det())
            g, tau = hfk(W); tau_exp = 1 if t < 2 * tK else 0
            ok = comps == 1 and det == abs(4 * t + 1) and tau == tau_exp and g in (0, 1)
            row = dict(companion=label, tau_K=tK, t=t, crossings=len(W.crossings), det_ok=det == abs(4 * t + 1), genus=g,
                       tau=tau, tau_expected=tau_exp, checks='PASS' if ok else 'FAIL')
            if ok:
                pd, _ = consecutive_pd(W)
                path = f"{RUN}/{re.sub(r'[^A-Za-z0-9]', '_', label)}_t{t}.txt"
                open(path, 'w').write('W = PD[' + ','.join('X[%d,%d,%d,%d]' % tuple(x) for x in pd) + ']\n')
                s, pair, note = knotjob(path, 1800, '6g')
                row.update(s=s, pair=pair, refined=(pair is not None and s is not None and pair != (s, s)))
            row['seconds'] = round(time.time() - t0)
            w.writerow(row); print({k: row.get(k) for k in ('companion', 't', 'crossings', 'checks', 's', 'pair', 'refined')}, flush=True)


if __name__ == '__main__':
    main()
