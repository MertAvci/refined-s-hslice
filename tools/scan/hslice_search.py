"""Search for a certificate that a knot J is H-slice in #k CP^2: a set of k positive crossings of J whose change to
negative gives the unknot.  Signature can only stay or rise by 2 under a positive->negative change, so every crossing
along the way must keep sigma = 0 (pruned depth-first search).
Usage: python hslice_search.py KNOT.txt [MAX_DEPTH] [WORKERS]"""
import re, sys, json, multiprocessing as mp
import spherogram
from cc_scan import signature, consecutive_pd


def sigma(pd):
    V = [list(map(int, r)) for r in spherogram.Link(pd).seifert_matrix()]
    return signature([[V[i][j] + V[j][i] for j in range(len(V))] for i in range(len(V))])


def change(pd, i):
    a, b, c, d = pd[i]
    return pd[:i] + [(d, a, b, c)] + pd[i + 1:]


def is_unknot(pd, tries=3):
    for _ in range(tries):
        L = spherogram.Link(pd); L.simplify('global')
        if len(L.crossings) == 0: return True
    return False


def branch(args):
    pd, n2, path, max_depth = args
    found, stack, nodes = [], [(pd, path)], 0
    while stack:
        cur, p = stack.pop(); nodes += 1
        if is_unknot(cur): found.append(p); continue
        if len(p) >= max_depth: continue
        for i in range(p[-1] + 1, len(cur)):
            a, b, c, d = cur[i]
            if (b - d) % n2 != 1: continue                      # positive crossings only
            nxt = change(cur, i)
            if sigma(nxt) == 0: stack.append((nxt, p + [i]))
    return found, nodes


if __name__ == '__main__':
    path = sys.argv[1]; max_depth = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else 6
    quads = [tuple(int(x) for x in q.split(',')) for q in re.findall(r'X\[([-\d,]+)\]', open(path).read())]
    pd, n2 = consecutive_pd(spherogram.Link(quads))
    pos = [i for i, (a, b, c, d) in enumerate(pd) if (b - d) % n2 == 1]
    print(f'{path}: {len(pd)} crossings, {len(pos)} positive, sigma = {sigma(pd)}', flush=True)
    elig = [i for i in pos if sigma(change(pd, i)) == 0]
    print(f'positive crossings keeping sigma = 0: {len(elig)} {elig}', flush=True)
    jobs = [(change(pd, i), n2, [i], max_depth) for i in elig]
    allfound, total = [], 0
    with mp.get_context('fork').Pool(workers) as pool:
        for found, nodes in pool.imap_unordered(branch, jobs):
            allfound += found; total += nodes
    allfound = sorted({tuple(f) for f in allfound}, key=len)
    print(f'searched {total} change-sets up to size {max_depth}; unknotting sets found: {len(allfound)}')
    for f in allfound[:10]: print('  change positive crossings', list(f))
    with open(path.replace('.txt', '_hslice.json'), 'w') as fh: json.dump({'pd': pd, 'sets': [list(f) for f in allfound]}, fh)
