"""Our explicit surfaces against LinkInfo (30 Nov 2026, user's go): a check of the genus count behind
unlink_upper*.py against published data. For every oriented link in LinkInfo, on LinkInfo's own PD, search all
constructions with at most KMAX crossing changes and band moves at crossings (unlink_upper2.search_cr) and compare the
best genus with LinkInfo's smooth four-genus (an integer, or an interval [lo, hi]) and with our refined lower bound on
the same PD (linkinfo_compare_all.csv).
VIOLATION: our surface has genus below LinkInfo's lower bound (our genus count or construction would be wrong, or
LinkInfo's bound is). CONTRADICTION: below our own lower bound. SETTLES: equals LinkInfo's lower bound < upper bound.
IMPROVES: below LinkInfo's upper bound but above its lower bound. Output tools/links/linkinfo_upper.csv.
Usage: linkinfo_upper.py [WORKERS=6] [KMAX=4]"""
import ast, csv, os, re, sys, time
import multiprocessing as mp
from collections import Counter
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.expanduser('~/spc4-lab/tools/scan'))
import snappy
from link_explore import to_cr
from stage4_data import validate
from unlink_upper2 import search_cr
from linkinfo_compare import SRC, interval


def job(args):
    tag, pd, kmax = args
    try:
        cr, comps = to_cr(snappy.Link(pd)); validate(cr, comps)
    except Exception as e:
        return tag, None, None, f'unreadable: {e}'
    best, ops = search_cr(cr, comps, kmax, None, pure=True, name=tag)
    return tag, best, ops, ''


if __name__ == '__main__':
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    kmax = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    csv.field_size_limit(10 ** 9)
    meta, jobs = {}, []
    for r in csv.DictReader(open(SRC, encoding='utf-8', errors='replace'), delimiter='|'):
        if not r['name'].startswith('L'):
            continue
        tag = 'LI_' + re.sub(r'[^A-Za-z0-9]', '_', r['name'])
        try:
            pd = [tuple(x) for x in ast.literal_eval(r['pd_notation_vector'].replace('{', '[').replace('}', ']'))]
        except Exception:
            continue
        meta[tag] = dict(name=r['name'], LinkInfo_g4=r['smooth_four_genus'], iv=interval(r['smooth_four_genus']))
        jobs.append((tag, pd, kmax))
    ours = {r['tag']: int(r['g_ref']) for r in csv.DictReader(open(os.path.join(HERE, 'linkinfo_compare_all.csv')))}
    print(time.strftime('%H:%M'), f'{len(jobs)} oriented links', flush=True)
    with mp.Pool(workers) as pool:
        res = list(pool.imap_unordered(job, jobs, chunksize=8))
    out, c = [], Counter()
    for tag, best, ops, err in res:
        m = meta[tag]; iv = m['iv']; low = ours.get(tag)
        if err or iv is None:
            st = err or 'LinkInfo value unparsed'
        elif best is None:
            st = 'no surface found'
        elif best < iv[0]:
            st = 'VIOLATION'
        elif low is not None and best < low:
            st = 'CONTRADICTION'
        elif best == iv[0] < iv[1]:
            st = 'SETTLES'
        elif iv[0] < best < iv[1]:
            st = 'IMPROVES'
        else:
            st = 'consistent'
        c[st] += 1
        out.append(dict(name=m['name'], LinkInfo_g4=m['LinkInfo_g4'], our_lower=low, our_upper=best,
                        ops=' '.join(f"{i}{'s' if t == 1 else 'b'}" for i, t in sorted(ops.items())) if ops else '', status=st))
    out.sort(key=lambda r: r['name'])
    with open(os.path.join(HERE, 'linkinfo_upper.csv'), 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
    print(time.strftime('%H:%M'), dict(c))
    for st in ('VIOLATION', 'CONTRADICTION', 'SETTLES', 'IMPROVES'):
        rs = [r for r in out if r['status'] == st]
        print(st, len(rs), [(r['name'], r['LinkInfo_g4'], r['our_lower'], r['our_upper']) for r in rs[:12]])
