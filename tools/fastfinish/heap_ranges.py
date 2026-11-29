"""Per-twist column 'heap_needed' in tools/scan/twist_big_fastfinish.csv, worked out from every attempt on the twist
(decision of 27 Nov 2026: record memory for every big run). Values:
  '12.3 GB measured'  peak heap after garbage collection in a finished attempt (memmeter.py; attempts from 27 Nov on;
                      the smallest if several were measured)
  '<= 4g'             finished with a 4g heap limit, and no attempt ran out of memory
  '4g-10g'            ran out of memory at 4g, finished at 10g
  '> 15g'             ran out of memory at 15g, not finished yet
  ''                  nothing known (e.g. only time-capped attempts: a time cap says nothing about memory)
Attempts: twist_big.py's first pass at 4g, without compact object headers (out of memory is read from its run.out,
as that pass did not stop on it), and the retries in tools/scan/twist_big_retry.csv (with compact object headers).
Usage: heap_ranges.py [dry]   (also called at the end of twist_retry.py)"""
import csv, os, sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twist_retry as tr


def mb(h):
    return float(h[:-1]) * (1024 if h[-1].lower() == 'g' else 1)


def needed(att):
    """att: list of (heap, outcome, peak_heap_mb), outcome 'ok' (finished), 'oom' (out of memory) or 'none'."""
    ok = [a[0] for a in att if a[1] == 'ok']; oom = [a[0] for a in att if a[1] == 'oom']
    meas = [float(a[2]) for a in att if a[1] == 'ok' and a[2]]
    if meas: return f'{min(meas) / 1024:.1f} GB measured'
    lo = max(oom, key=mb) if oom else None; hi = min(ok, key=mb) if ok else None
    if hi and lo: return f'{lo}-{hi}' if mb(lo) < mb(hi) else f'<= {hi} (but out of memory at {lo})'
    if hi: return f'<= {hi}'
    if lo: return f'> {lo}'
    return ''


def update(write=True):
    with open(tr.IN, newline='') as fh:
        rd = csv.DictReader(fh); head = rd.fieldnames; rows = list(rd)
    att = defaultdict(list)
    for r in rows:
        s = r['status']
        if tr.settled(s): att[r['id']].append(('4g', 'ok', ''))
        else:
            p = os.path.join(tr.ROOT, r['id'].replace('|', '_'), 'run.out')
            oom = os.path.exists(p) and 'OutOfMemoryError' in open(p, errors='replace').read()
            att[r['id']].append(('4g', 'oom' if oom else 'none', ''))
    if os.path.exists(tr.OUT):
        with open(tr.OUT, newline='') as fh:
            for a in csv.DictReader(fh):
                s = a['status']
                o = 'ok' if tr.settled(s) else 'oom' if s.startswith('out of memory') else 'none'
                att[a['id']].append((a['heap'], o, a.get('peak_heap_mb') or ''))
    for r in rows: r['heap_needed'] = needed(att[r['id']])
    c = Counter(r['heap_needed'] if 'measured' not in r['heap_needed'] else 'measured' for r in rows)
    print('heap_needed:', dict(c.most_common()), flush=True)
    if write:
        cols = head + ([] if 'heap_needed' in head else ['heap_needed'])
        with open(tr.IN + '.tmp', 'w', newline='') as fh:
            wr = csv.DictWriter(fh, fieldnames=cols); wr.writeheader(); wr.writerows(rows)
        os.replace(tr.IN + '.tmp', tr.IN)
    return rows


if __name__ == '__main__':
    update(write=sys.argv[1:] != ['dry'])
