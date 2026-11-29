"""Untwisted positive Whitehead double of the left-handed trefoil, Wh+(T(2,-3), 0), as a PD code (27 Nov 2026).

Why: MMSW's theorem (sources_v3/mmsw/sections/sec-LinksS3.tex:256-258) says Wh+(K, 0) is H-slice in CP^2 and in
#^n CP^2-bar when n crossing changes from negative to positive unknot K. For the left-handed trefoil n = 1, so
Lemma 10a (proofs/nogo_corollary.md, from Theorem 9) predicts s~c = 0 for this knot AND its mirror. A non-zero value
would contradict Theorem 9.

Construction, slice by slice from bottom to top (positions = strands crossing a horizontal line):
  - closure of the 2-braid sigma_1^-3 (left-handed trefoil), drawn with return strands on the right;
  - every braid strand doubled into a band of two parallel strands (4 braid positions);
  - a positive clasp joining the two parallel strands of band A (cap over cup on the left, under it on the right);
  - +3 full twists in band A: the blackboard framing of a braid closure is its writhe (-3), so this makes the
    parallel push-off untwisted (framing 0).
Checks:
  - one component;
  - Alexander polynomial 1, which shows the framing is 0;
  - Seifert genus 1 (rules out the unknot) and tau = 0, from knot Floer homology. tau(Wh+(K,0)) = 0 for the
    left-handed trefoil but 1 for the right-handed one [Hedden], and -1 for the latter's mirror, so tau = 0 pins
    the pair {Wh+(LHT,0), its mirror}. The prediction is mirror-symmetric, so the overall chirality does not matter.
Writes OUTDIR/WhLHT.txt (the 20-crossing diagram) and OUTDIR/WhLHT_simplified.txt (SnapPy-simplified, if smaller).
Usage: whitehead_double.py OUTDIR"""
import os, sys
from fractions import Fraction
import snappy, sympy

CCW = ['BL', 'BR', 'TR', 'TL']                     # counterclockwise around a crossing
THROUGH = {'BL': 'TR', 'TR': 'BL', 'BR': 'TL', 'TL': 'BR'}


class Slices:
    def __init__(self):
        self.pos, self.parent, self.n, self.X = [], {}, 0, []

    def _new(self):
        e = self.n; self.n += 1; self.parent[e] = e; return e

    def find(self, e):
        while self.parent[e] != e:
            self.parent[e] = self.parent[self.parent[e]]; e = self.parent[e]
        return e

    def birth(self, i):                            # local minimum: one new edge with both ends at positions i, i+1
        e = self._new(); self.pos[i:i] = [e, e]

    def death(self, i):                            # local maximum: joins the edges at positions i, i+1
        a, b = self.find(self.pos[i]), self.find(self.pos[i + 1])
        self.parent[a] = b; del self.pos[i:i + 2]

    def cross(self, i, over):                      # strand BL->TR and strand BR->TL; over = 'BL' or 'BR'
        tl, tr = self._new(), self._new()
        self.X.append({'BL': self.pos[i], 'BR': self.pos[i + 1], 'TL': tl, 'TR': tr, 'over': over})
        self.pos[i], self.pos[i + 1] = tl, tr

    def pd(self):
        """Orient by traversal, number edges consecutively along each component, return KnotAtlas PD tuples."""
        inc = {}
        for c, x in enumerate(self.X):
            for s in CCW:
                inc.setdefault(self.find(x[s]), []).append((c, s))
        assert all(len(v) == 2 for v in inc.values()), 'an edge without two crossing ends'
        label, incoming, k = {}, {}, 0
        comps = 0
        for c0 in range(len(self.X)):
            for s0 in ('BL', 'BR'):
                if (c0, s0) in label:                  # this strand was traversed already
                    continue
                comps += 1
                c, s = c0, s0                          # enter crossing c at slot s, leave through THROUGH[s]
                while True:
                    incoming[(c, 'in', 'BLTR' if s in ('BL', 'TR') else 'BRTL')] = s
                    out = THROUGH[s]
                    e = self.find(self.X[c][out])
                    a, b = inc[e]
                    nc, ns = b if a == (c, out) else a
                    label[(c, out)] = k; label[(nc, ns)] = k; k += 1
                    c, s = nc, ns
                    if (c, s) == (c0, s0):
                        break
        tuples = []
        for c, x in enumerate(self.X):
            under = 'BRTL' if x['over'] == 'BL' else 'BLTR'
            sin = incoming[(c, 'in', under)]
            start = CCW.index(sin)
            tuples.append(tuple(label[(c, CCW[(start + j) % 4])] for j in range(4)))
        return tuples, comps


def build():
    D = Slices()
    for i in range(4):                             # nested births: braid positions 0-3, returns 4-7
        D.birth(i)
    D.birth(1)                                     # positive clasp on band A (positions 0, 1)
    D.cross(0, 'BL'); D.cross(2, 'BL'); D.death(1)
    for _ in range(6):                             # +3 full twists of band A (positive for parallel strands)
        D.cross(0, 'BL')
    for _ in range(3):                             # sigma_1^-1 doubled: band A passes under band B, rightwards
        for i in (1, 0, 2, 1):
            D.cross(i, 'BR')
    for i in (3, 2, 1, 0):                         # nested deaths close the braid
        D.death(i)
    assert not D.pos
    return D


def alexander_is_one(L):
    V = sympy.Matrix(L.seifert_matrix())
    g2 = V.shape[0]
    vals = {t: (V - t * V.T).det() for t in (2, 3, 5)}
    return all(abs(vals[t]) == t ** (g2 // 2) for t in vals), g2, vals


def main():
    out = sys.argv[1]; os.makedirs(out, exist_ok=True)
    D = build()
    pd, comps = D.pd()
    L = snappy.Link(pd)
    h = L.knot_floer_homology()
    a1, g2, vals = alexander_is_one(L)
    print(f'diagram: {len(pd)} crossings, {comps} component(s) by traversal, SnapPy components {len(L.link_components)}')
    print(f'writhe {sum(c.sign for c in L.crossings)}; Alexander = 1: {a1} (Seifert matrix {g2}x{g2}, det(V - tV^T) at 2,3,5: {list(vals.values())})')
    print(f'knot Floer: genus {h["seifert_genus"]}, tau {h["tau"]}, epsilon {h["epsilon"]}, total rank {h["total_rank"]}')
    ok = comps == 1 and len(L.link_components) == 1 and a1 and h['seifert_genus'] == 1 and h['tau'] == 0
    print('CHECKS', 'PASS' if ok else 'FAIL')
    if not ok:
        sys.exit(1)
    open(f'{out}/WhLHT.txt', 'w').write('WhLHT = PD[' + ','.join('X[%d,%d,%d,%d]' % t for t in pd) + ']\n')
    best = L.copy()
    for _ in range(20):
        M = L.copy(); M.simplify('global')
        if len(M.crossings) < len(best.crossings):
            best = M
    hb = best.knot_floer_homology()
    a1b, _, _ = alexander_is_one(best)
    print(f'simplified: {len(best.crossings)} crossings; genus {hb["seifert_genus"]}, tau {hb["tau"]}, Alexander = 1: {a1b}, '
          f'same knot Floer ranks: {hb["ranks"] == h["ranks"]}')
    if len(best.crossings) < len(pd) and hb['ranks'] == h['ranks'] and a1b:
        from cc_scan import consecutive_pd
        spd, n2 = consecutive_pd(best)
        open(f'{out}/WhLHT_simplified.txt', 'w').write(
            'WhLHTs = PD[' + ','.join('X[%d,%d,%d,%d]' % tuple(x) for x in spd) + ']\n')
        print('wrote', f'{out}/WhLHT_simplified.txt')
    print('wrote', f'{out}/WhLHT.txt')


if __name__ == '__main__':
    main()
