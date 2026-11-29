"""Falsification test of the every-n corollary for Dunfield-Gong's knots (28 Nov 2026).

Corollary (ours; Conjecture A for every n + Nakamura's Lemma arb_zero_surg_hslice, MMSW convention):
  - 16n68278 (r = +1) is not H-slice in #^n CP^2 for any n;
  - 17nh0010647 and 18nh00098198 (r = -1) are not H-slice in #^n CP^2-bar for any n.
Changing positive crossings to negative until the unknot appears makes a knot H-slice in #^n CP^2 (n = number of
changes); negative to positive gives #^n CP^2-bar. So the corollary forbids
  - unknotting 16n68278 by changing positive crossings only,
  - unknotting 17nh0010647 or 18nh00098198 by changing negative crossings only.
This script tries all subsets of one sign on the stored diagrams (all sizes), and subsets up to size 4 on random
re-drawings (backtrack + global simplify). Unknot test: knot Floer genus 0. The other sign is recorded as data.
Usage: one_sign_unknotting.py [REDRAWS=4]"""
import itertools, os, random, sys
import snappy

KN = os.path.expanduser('~/spc4-lab/runs/pilot/knots')
CASES = [('16n68278', 'P1_K_16n68278.txt', +1)]          # forbidden sign: changing crossings of this sign
for f in sorted(os.listdir(KN)):
    if f.startswith(('P2_K_17nh', 'P3_K_17nh')) and 'friend' not in f:
        CASES.append(('17nh0010647', f, -1))
    if f.startswith('P4_K_18nh') and 'friend' not in f:
        CASES.append(('18nh00098198', f, -1))


def load(f):
    t = open(f'{KN}/{f}').read()
    pd = [tuple(map(int, x.split(','))) for x in t[t.index('[X[') + 3:t.rindex(']]')].split('],X[')]
    return snappy.Link(pd)


def change(L, idxs):
    M = L.copy()
    for i in idxs:
        M.crossings[i].rotate_by_90()
    M._rebuild()
    return M


def unknotted(L):
    return L.knot_floer_homology()['seifert_genus'] == 0


def search(L, sign, cap=None):
    idx = [i for i, c in enumerate(L.crossings) if c.sign == sign]
    tried, hits = 0, []
    for k in range(1, (cap or len(idx)) + 1):
        for S in itertools.combinations(idx, k):
            tried += 1
            if unknotted(change(L, S)):
                hits.append(S)
        if hits:
            break                                         # smallest size found
    return len(idx), tried, hits


def main():
    redraws = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    random.seed(1)
    for name, f, bad in CASES:
        L0 = load(f)
        assert not unknotted(L0)
        diagrams = [('stored ' + f, L0, None)]
        for r in range(redraws):
            M = L0.copy(); M.backtrack(12); M.simplify('global')
            diagrams.append((f'redraw {r + 1}', M, 4))
        for label, L, cap in diagrams:
            for sign in (bad, -bad):
                n, tried, hits = search(L, sign, cap)
                tag = 'FORBIDDEN' if sign == bad else 'allowed'
                print(f'{name} | {label} ({len(L.crossings)} X) | {tag} sign {sign:+d}: {n} crossings of that sign, '
                      f'{tried} subsets tried, unknot found: {"YES " + str(hits[0]) if hits else "no"}', flush=True)


if __name__ == '__main__':
    main()
