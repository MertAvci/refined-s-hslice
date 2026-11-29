"""Option (2), stage 1 (28 Nov 2026): census knots that are H-slice on BOTH sides by one-sign unknotting.
Candidates: knots with s = 0 and s~c pair (0, 0) (necessary, by MMSW and Corollary 10 / Conjecture A), up to MAXC
crossings, from tools/scan/thm9_small_pairs.csv; SnapPy's census diagram; subsets up to CAP of each sign; unknot test
as in one_sign_bases.py. Output tools/zf/both_sides.csv. Usage: both_sides.py [MAXC=14] [CAP=3] [PROCS=8]"""
import csv, itertools, os, sys, time
import multiprocessing as mp
import snappy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.expanduser('~/spc4-lab/tools/scan'))
from one_sign_bases import unknot
from one_sign_unknotting import change
HERE = os.path.dirname(os.path.abspath(__file__))


def one(args):
    name, cap = args
    L = snappy.Link(name)
    row = dict(name=name, crossings=len(L.crossings))
    for sign, lab in ((+1, 'pos'), (-1, 'neg')):
        idx = [i for i, c in enumerate(L.crossings) if c.sign == sign]
        hit = ''
        for k in range(1, min(cap, len(idx)) + 1):
            for S in itertools.combinations(idx, k):
                if unknot(change(L, S)):
                    hit = ' '.join(map(str, S)); break
            if hit:
                break
        row[f'{lab}_hit'] = hit
    return row


if __name__ == '__main__':
    maxc = int(sys.argv[1]) if len(sys.argv) > 1 else 14
    cap = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    procs = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    names = [r['knot'] for r in csv.DictReader(open(os.path.expanduser('~/spc4-lab/tools/scan/thm9_small_pairs.csv')))
             if r['s_Q'] == '0' and r['sc_K'] == '0' and r['minus_sc_mK'] == '0' and int(r['crossings']) <= maxc]
    print(len(names), 'knots', flush=True)
    t0 = time.time(); both = 0
    with mp.Pool(procs) as p, open(f'{HERE}/both_sides.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, ['name', 'crossings', 'pos_hit', 'neg_hit']); w.writeheader()
        for i, row in enumerate(p.imap_unordered(one, [(n, cap) for n in names], chunksize=16), 1):
            w.writerow(row)
            both += bool(row['pos_hit'] and row['neg_hit'])
            if i % 2000 == 0:
                f.flush(); print(i, 'done;', both, 'both sides;', round(time.time() - t0), 's', flush=True)
    print('finished:', len(names), 'knots;', both, 'H-slice on both sides (within', cap, 'changes)', flush=True)
