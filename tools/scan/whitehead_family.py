"""Whitehead-double tests of Theorem 9 and of Conjecture A for n summands (27-28 Nov 2026).

MMSW (sources_v3/mmsw/sections/sec-LinksS3.tex:256-258): if n crossing changes from negative to positive turn K into
the unknot, then W = Wh+(K, 0) is H-slice in CP^2 and in #^n CP^2-bar, and s(W) = 0. Hence, with KnotJob's pair
(s~c(W), -s~c(mirror W)):
  first number:  must be 0 by Theorem 9 (one CP^2 summand), for every such K;
  second number: must be 0 by Theorem 9 if n = 1, and by Conjecture A with n summands if n >= 2.
For each companion, given as a braid word (letter +i = sigma_i = positive crossing, strand i over strand i+1):
  1. certify n: the least number of negative letters whose change to positive gives the unknot (knot Floer genus 0);
  2. build W from the doubled braid closure: positive clasp on band 0, -e full twists on band 0 (e = exponent sum
     = blackboard framing of the closure), each letter doubled into 4 crossings;
  3. check W: one component, Alexander polynomial 1 (untwisted), knot Floer genus 1 and tau = 0;
  4. KnotJob -s0 -scr (KnotJob.jar untouched).
Writes runs/whitehead_family/<label>.txt and appends to tools/scan/whitehead_family.csv.
Usage: whitehead_family.py [TIMEOUT_S=3600] [HEAP=8g]"""
import csv, itertools, os, re, subprocess, sys, time
import multiprocessing as mp
import snappy
from whitehead_double import Slices, alexander_is_one
from cc_scan import consecutive_pd

HERE = os.path.dirname(os.path.abspath(__file__))
RUN = os.path.expanduser('~/spc4-lab/runs/whitehead_family')
OUT = f'{HERE}/whitehead_family.csv'
KJ = os.path.expanduser('~/spc4-lab/tools/KnotJob/KnotJob.jar')
JAVA = '/opt/homebrew/opt/openjdk@23/bin/java'
FIELDS = ['label', 'word', 'strands', 'companion_crossings', 'companion_tau', 'n', 'flipped', 'W_crossings',
          'alexander_1', 'W_genus', 'W_tau', 'checks', 's', 'pair', 'test_first', 'test_second', 'seconds', 'note']

# label, braid word (positive letter = positive crossing), strands.  Negative torus knots need n = u changes.
COMPANIONS = [
    ('T(2,-3)', [-1] * 3, 2), ('4_1', [1, -2, 1, -2], 3), ('T(2,-5)', [-1] * 5, 2),
    ('5_2', [1, 1, 1, 2, -1, 2], 3), ('5_2m', [-1, -1, -1, -2, 1, -2], 3),
    ('6_2', [1, 1, 1, -2, 1, -2], 3), ('6_2m', [-1, -1, -1, 2, -1, 2], 3), ('6_3', [1, 1, -2, 1, -2, -2], 3),
    ('T(2,-7)', [-1] * 7, 2), ('7_3m', [-1, -1, -1, -1, -1, -2, 1, -2], 3), ('7_5m', [-1, -1, -1, -1, -2, 1, -2, -2], 3),
    ('T(3,-4)', [-1, -2] * 4, 3), ('T(2,-9)', [-1] * 9, 2), ('T(3,-5)', [-1, -2] * 5, 3),
]


def closure(word, n, flips=()):
    D = Slices()
    for i in range(n):
        D.birth(i)
    for k, g in enumerate(word):
        pos = g if k not in flips else -g
        D.cross(abs(g) - 1, 'BL' if pos > 0 else 'BR')
    for i in reversed(range(n)):
        D.death(i)
    return snappy.Link(D.pd()[0])


def whitehead(word, n):
    D = Slices()
    for i in range(2 * n):
        D.birth(i)
    D.birth(1); D.cross(0, 'BL'); D.cross(2, 'BL'); D.death(1)              # positive clasp on band 0
    e = sum(1 if g > 0 else -1 for g in word)
    for _ in range(2 * abs(e)):                                              # -e full twists on band 0
        D.cross(0, 'BL' if e < 0 else 'BR')
    for g in word:                                                           # doubled letter: band A crosses band B
        p = 2 * (abs(g) - 1)
        for i in (p + 1, p, p + 2, p + 1):
            D.cross(i, 'BL' if g > 0 else 'BR')
    for i in reversed(range(2 * n)):
        D.death(i)
    pd, comps = D.pd()
    return snappy.Link(pd), comps


def hfk(L):
    h = L.knot_floer_homology(); return h['seifert_genus'], h['tau']


def certify_n(word, n, cap=4):
    neg = [k for k, g in enumerate(word) if g < 0]
    for m in range(1, cap + 1):
        for S in itertools.combinations(neg, m):
            if hfk(closure(word, n, set(S)))[0] == 0:
                return m, S
    return None, None


def knotjob(path, tmo, heap):
    try:
        p = subprocess.run([JAVA, f'-Xmx{heap}', '-jar', KJ, os.path.basename(path), '-s0', '-scr', '-nf'],
                           cwd=os.path.dirname(path), capture_output=True, text=True, timeout=tmo)
        o = p.stdout + p.stderr
        s = re.search(r'S-Invariant mod 0\s*:\s*(-?\d+)', o)
        m = re.search(r'Complete reduced LS-Invariant\s*:\s*\((-?\d+),\s*(-?\d+)\)', o)
        return (int(s.group(1)) if s else None), ((int(m.group(1)), int(m.group(2))) if m else None), ''
    except subprocess.TimeoutExpired:
        return None, None, f'TIMEOUT {tmo}s'


def main():
    tmo = int(sys.argv[1]) if len(sys.argv) > 1 else 3600
    heap = sys.argv[2] if len(sys.argv) > 2 else '8g'
    os.makedirs(RUN, exist_ok=True)
    done = {r['label'] for r in csv.DictReader(open(OUT))} if os.path.exists(OUT) else set()
    if not os.path.exists(OUT):
        csv.DictWriter(open(OUT, 'w', newline=''), FIELDS).writeheader()
    for label, word, n in COMPANIONS:
        if label in done:
            continue
        t0 = time.time(); row = dict(label=label, word=' '.join(map(str, word)), strands=n, note='')
        K = closure(word, n); g, tau = hfk(K)
        row.update(companion_crossings=len(word), companion_tau=tau)
        m, S = certify_n(word, n)
        row.update(n=m, flipped=' '.join(map(str, S)) if S else '')
        if m is None:
            row.update(checks='SKIP', note='no unknotting by <= 4 negative-to-positive changes in this diagram')
        else:
            W, comps = whitehead(word, n)
            a1 = alexander_is_one(W)[0]
            with mp.Pool(1) as pool:
                try:
                    Wg, Wt = pool.apply_async(hfk, (W,)).get(timeout=900)
                except mp.TimeoutError:
                    Wg, Wt = None, None
            ok = comps == 1 and a1 and Wg in (1, None) and Wt in (0, None)
            row.update(W_crossings=len(W.crossings), alexander_1=a1, W_genus=Wg, W_tau=Wt,
                       checks='PASS' if ok else 'FAIL')
            if ok:
                pd, _ = consecutive_pd(W)
                path = f"{RUN}/{re.sub(r'[^A-Za-z0-9]', '_', label)}.txt"
                open(path, 'w').write('W = PD[' + ','.join('X[%d,%d,%d,%d]' % tuple(x) for x in pd) + ']\n')
                s, pair, note = knotjob(path, tmo, heap)
                row.update(s=s, pair=pair, note=note)
                if pair:
                    row.update(test_first='pass' if pair[0] == 0 else 'FAIL (Theorem 9)',
                               test_second='pass' if pair[1] == 0 else
                               ('FAIL (Theorem 9)' if m == 1 else f'FAIL (Conjecture A, n={m})'))
        row['seconds'] = round(time.time() - t0)
        csv.DictWriter(open(OUT, 'a', newline=''), FIELDS).writerow(row)
        print({k: row.get(k) for k in ('label', 'n', 'W_crossings', 'checks', 's', 'pair', 'test_first', 'test_second',
                                       'seconds', 'note')}, flush=True)


if __name__ == '__main__':
    main()
