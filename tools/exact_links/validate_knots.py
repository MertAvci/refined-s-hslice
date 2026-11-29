"""Validation 2: sc~ on knots against the KnotJob table thm9_small_pairs.csv.

Knots: all knots with <= 9 crossings, plus every knot with <= 12 crossings
whose sc_K or minus_sc_mK differs from s_Q.  For each knot K (SnapPy diagram)
we compute sc~(K) and sc~(mirror K) (mirror = planar reflection
X[a,b,c,d] -> X[a,d,c,b]) and compare with sc_K and -minus_sc_mK.
Every computed value is also certified and the certificate self-checked.
Usage: validate_knots.py [nproc]
"""
import sys
import os
import csv
import json
import time
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
TABLE = os.path.expanduser('~/spc4-lab/tools/scan/thm9_small_pairs.csv')


def job(args):
    nm, mir, typ = args
    import snappy
    from exlink.diagram import Diagram
    from exlink.sc import compute_sc
    from exlink.verify import verify
    L = snappy.Link(nm)
    pd = [tuple(x) for x in L.PD_code()]
    P = [(a, d, c, b) for (a, b, c, d) in pd] if mir else pd
    D = Diagram(P)
    base = D.components[0][0]
    t0 = time.time()
    r = compute_sc(D, base, typ)
    errs = verify(r['Ce'], r['Co'], r['tau'], r['cert'])
    return {'knot': nm, 'mirror': mir, 'typ': typ, 'value': r['value'],
            'qstar': r['qstar'], 'cert_errors': errs,
            'time': time.time() - t0, 'n': D.n}


def main():
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    rows = list(csv.DictReader(open(TABLE)))
    sel = []
    for r in rows:
        c = int(r['crossings'])
        s, a, b = int(r['s_Q']), int(r['sc_K']), int(r['minus_sc_mK'])
        if c <= 9 or (c <= 12 and (a != s or b != s)):
            sel.append(r)
    jobs = []
    for r in sel:
        for mir in (False, True):
            jobs.append((r['knot'], mir, 'X'))
    out = []
    with Pool(nproc) as pool:
        for res in pool.imap_unordered(job, jobs):
            out.append(res)
            print(res['knot'], 'mirror' if res['mirror'] else 'K', res['value'],
                  'errs' if res['cert_errors'] else '', '%.1fs' % res['time'], flush=True)
    tab = {r['knot']: r for r in sel}
    agree = disagree = 0
    bad = []
    for res in out:
        r = tab[res['knot']]
        exp = -int(r['minus_sc_mK']) if res['mirror'] else int(r['sc_K'])
        res['expected'] = exp
        res['s_Q'] = int(r['s_Q'])
        if res['value'] == exp and not res['cert_errors']:
            agree += 1
        else:
            disagree += 1
            bad.append(res)
    out.sort(key=lambda x: (int(tab[x['knot']]['crossings']), x['knot'], x['mirror']))
    summary = {'n_knots': len(sel), 'n_computations': len(out), 'agree': agree,
               'disagree': disagree, 'bad': bad,
               'n_le9': sum(1 for r in sel if int(r['crossings']) <= 9),
               'n_diff_le12': sum(1 for r in sel if int(r['crossings']) > 9 or
                                  int(r['sc_K']) != int(r['s_Q']) or
                                  int(r['minus_sc_mK']) != int(r['s_Q']))}
    json.dump({'summary': summary, 'results': out},
              open(os.path.join(HERE, 'validation', 'knots_vs_table.json'), 'w'), indent=1)
    print(json.dumps(summary, indent=1))


if __name__ == '__main__':
    main()
