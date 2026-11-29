"""Round 3 of the retry (user's go, 27 Nov): the twists that hit the time cap at 10 GB in round 1 ('no copy within
10800 s') run again with a bigger heap and a longer cap, WORKERS at a time (at 10 GB the heap was nearly full after an
hour, so these are probably memory-starved rather than just slow). Same runner, settling and results file as
twist_retry.py (appends to tools/scan/twist_big_retry.csv). What runs out of memory here goes to round 2 (30 GB alone).
Usage: twist_capped.py WORKERS HEAP CAP      (twist_capped.py dry: list what it would run)"""
import csv, os, sys, time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twist_retry as tr


def main():
    todo = [r for r in csv.DictReader(open(tr.IN)) if r['status'].startswith('no copy')]
    att = defaultdict(dict)
    for a in csv.DictReader(open(tr.OUT)): att[a['id']][a['heap']] = a['status']
    capped = lambda r: (not any(tr.settled(s) for s in att[r['id']].values())
                        and att[r['id']].get('10g', '').startswith('no copy'))
    if sys.argv[1:] == ['dry']:
        rows = [r for r in todo if capped(r)]
        for r in rows: print(r['id'], r['crossings'], dict(att[r['id']]))
        print(len(rows), 'open and time-capped at 10g'); return
    workers, heap, cap = int(sys.argv[1]), sys.argv[2], int(sys.argv[3])
    rows = [r for r in todo if capped(r) and heap not in att[r['id']]]
    print(time.strftime('%H:%M:%S'), f'{len(rows)} to do, {workers} at a time, heap {heap}, cap {cap} s', flush=True)
    tr.ensure_header()                       # memory columns (27 Nov 2026)
    with open(tr.OUT, 'a', newline='') as fo, ThreadPoolExecutor(workers) as ex:
        wr = csv.DictWriter(fo, fieldnames=tr.FIELDS)
        for fu in as_completed([ex.submit(tr.one, r, heap, cap) for r in rows]):
            res = fu.result(); wr.writerow(res); fo.flush()
            print(time.strftime('%H:%M:%S'), res['id'], res['crossings'], 'cr | heap', heap, '| scan', res['scan_s'],
                  's | finish', res['finish_s'], 's |', res['status'], flush=True)
    print('DONE', flush=True)


if __name__ == '__main__':
    main()
