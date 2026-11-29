"""Exotic #^n CP^2 funnel, stage 2 (28 Nov 2026): which base knots are H-slice in a definite #^n by one-sign
unknotting? Both signs are tested for every knot, so the friends' chirality question is decoupled (it is verified
only for knots that pass). Positive -> negative changes ending at the unknot: H-slice in #^n CP^2 (MMSW convention);
negative -> positive: #^n CP^2-bar. Unknot test: det = 1 (mod a large prime) as a cheap prefilter, then global
simplification to 0 crossings, else knot Floer genus 0. Subsets up to size CAP of each sign.
Input tools/zf/base_pds.csv; output tools/zf/base_one_sign.csv. Usage: one_sign_bases.py [PROCS=8] [CAP=3]"""
import ast, csv, itertools, os, sys, time
import multiprocessing as mp
import snappy
sys.path.insert(0, os.path.expanduser('~/spc4-lab/tools/scan'))
from one_sign_unknotting import change
csv.field_size_limit(sys.maxsize)
P = 1_000_003
HERE = os.path.dirname(os.path.abspath(__file__))


def det_mod(M):
    M = [[x % P for x in row] for row in M]; n = len(M); d = 1
    for c in range(n):
        piv = next((r for r in range(c, n) if M[r][c]), None)
        if piv is None:
            return 0
        if piv != c:
            M[c], M[piv] = M[piv], M[c]; d = -d
        d = d * M[c][c] % P; inv = pow(M[c][c], P - 2, P)
        for r in range(c + 1, n):
            f = M[r][c] * inv % P
            if f:
                M[r] = [(a - f * b) % P for a, b in zip(M[r], M[c])]
    return d % P


def unknot(L):
    V = L.seifert_matrix()
    if det_mod([[V[i][j] + V[j][i] for j in range(len(V))] for i in range(len(V))]) not in (1, P - 1):
        return False
    M = L.copy(); M.simplify('global')
    return len(M.crossings) == 0 or M.knot_floer_homology()['seifert_genus'] == 0


def one(args):
    name, pd, cap = args
    t0 = time.time()
    L = snappy.Link([tuple(x) for x in ast.literal_eval(pd)])
    row = dict(name=name, crossings=len(L.crossings))
    for sign, lab in ((+1, 'pos'), (-1, 'neg')):
        idx = [i for i, c in enumerate(L.crossings) if c.sign == sign]
        hit, tried = '', 0
        for k in range(1, min(cap, len(idx)) + 1):
            for S in itertools.combinations(idx, k):
                tried += 1
                if unknot(change(L, S)):
                    hit = ' '.join(map(str, S)); break
            if hit:
                break
        row.update({f'{lab}_count': len(idx), f'{lab}_tried': tried, f'{lab}_hit': hit})
    row['seconds'] = round(time.time() - t0, 1)
    return row


if __name__ == '__main__':
    procs = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    cap = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    jobs = [(r['name'], r['PD_code'], cap) for r in csv.DictReader(open(f'{HERE}/base_pds.csv'))]
    with mp.Pool(procs) as p, open(f'{HERE}/base_one_sign.csv', 'w', newline='') as f:
        w = None
        for i, row in enumerate(p.imap_unordered(one, jobs, chunksize=4), 1):
            if w is None:
                w = csv.DictWriter(f, list(row)); w.writeheader()
            w.writerow(row); f.flush()
            if i % 100 == 0:
                print(i, 'done', flush=True)
    print('finished', len(jobs), flush=True)
