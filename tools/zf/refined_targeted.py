"""Near misses (28 Nov 2026): for the 45 refined pairs, try harder to make the base knot H-slice on the side where
the (chirality-corrected) friend carries its -2. A success means: an exotic #^n CP^2 if that side is the swap side,
or a counterexample to Conjecture A if it is the transfer side (Nakamura's lemma in both directions); either way a
major finding to verify. Stored diagram: one-sign subsets up to size 5; 4 random re-drawings (backtrack + global
simplify): up to size 4. Output tools/zf/refined_targeted.csv."""
import ast, csv, itertools, os, random, sys
import multiprocessing as mp
import snappy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.expanduser('~/spc4-lab/tools/scan'))
from one_sign_bases import unknot
from one_sign_unknotting import change
csv.field_size_limit(sys.maxsize)
HERE = os.path.dirname(os.path.abspath(__file__))


def attempt(L, sign, cap):
    idx = [i for i, c in enumerate(L.crossings) if c.sign == sign]
    tried = 0
    for k in range(1, min(cap, len(idx)) + 1):
        for S in itertools.combinations(idx, k):
            tried += 1
            if unknot(change(L, S)):
                return tried, S
    return tried, None


def one(args):
    base, side, pd, seed = args
    random.seed(seed)
    L0 = snappy.Link([tuple(x) for x in ast.literal_eval(pd)])
    sign = +1 if side == 'CP2' else -1          # CP2: positive -> negative changes give H-slice in #^n CP^2
    res = dict(base_knot=base, needed_side=side, sign=sign)
    diagrams = [('stored', L0, 5)]
    for r in range(4):
        M = L0.copy(); M.backtrack(12); M.simplify('global'); diagrams.append((f'redraw{r + 1}', M, 4))
    total, hit = 0, ''
    for lab, L, cap in diagrams:
        t, S = attempt(L, sign, cap); total += t
        if S:
            hit = f'{lab}: {len(L.crossings)} X, changes {S}'; break
    res.update(subsets_tried=total, HIT=hit)
    return res


if __name__ == '__main__':
    base = {r['name']: r['PD_code'] for r in csv.DictReader(open(f'{HERE}/base_pds.csv'))}
    jobs = set()
    for r in csv.DictReader(open(f'{HERE}/chirality_check.csv')):
        if r['stored_side'] == 'refined':
            for side in r['true_side'].split('+'):
                jobs.add((r['base_knot'], side))
    jobs = sorted(jobs)
    print(len(jobs), '(base knot, needed side) jobs', flush=True)
    with mp.Pool(8) as p:
        res = p.map(one, [(b, s, base[b], i) for i, (b, s) in enumerate(jobs)])
    with open(f'{HERE}/refined_targeted.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, list(res[0])); w.writeheader(); w.writerows(res)
    hits = [r for r in res if r['HIT']]
    print('HITS:', len(hits), hits[:5])
    print('subsets tried in total:', sum(r['subsets_tried'] for r in res))
