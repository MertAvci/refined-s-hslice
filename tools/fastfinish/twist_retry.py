"""Retry the twists that twist_big.py left open ('no copy within ... s'). Most of them were KnotJob running out of its
4 GB heap after 9-24 min; the JVM then sat idle until the cap. Same diagram (the k.txt of the first attempt), bigger
heap, longer cap, -XX:+UseCompactObjectHeaders, and -XX:+ExitOnOutOfMemoryError so a heap failure ends the run at
once. Round 1: WORKERS at a time with HEAP1 and CAP1. Round 2: what ran out of memory in round 1 (or in round 3, twist_capped.py),
one at a time with HEAP2 and CAP2. Settling as in twist_big.py: FastFinish p2 on KnotJob's pass-1 copy. Resumable (attempts are kept).

Usage: twist_retry.py WORKERS HEAP1 CAP1 HEAP2 CAP2      (twist_retry.py dry: list what round 1 would run)
results: tools/scan/twist_big_retry.csv
"""
import csv, os, sys, time, subprocess
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed

sys.path.insert(0, os.path.expanduser('~/spc4-lab/tools/fastfinish'))
import twist_finish as tf
import memmeter as mm

SCAN = os.path.expanduser('~/spc4-lab/tools/scan')
IN, OUT = f'{SCAN}/twist_big_fastfinish.csv', f'{SCAN}/twist_big_retry.csv'
ROOT = tf.ROOT.replace('twistfinish', 'twistbig')
# Memory columns (from 27 Nov 2026; earlier rows have them blank): peak_heap_mb = largest heap occupancy after a garbage
# collection over both steps (GC logs gc_scan_HEAP.log, gc_finish_HEAP.log in the run directory), peak_rss_mb = peak
# memory of the Java process over both steps (ps, sampled every 2-5 s), jvm = Java version.
FIELDS = ['id', 'crossings', 'heap', 'cap', 'scan_s', 'finish_s', 'sc_K', 'graded', 'anchor', 'precision', 'status',
          'peak_heap_mb', 'peak_rss_mb', 'jvm']


def settled(s): return s.startswith('keeps') or s.startswith('CHECK')


def one(r, heap, cap):
    w = os.path.join(ROOT, r['id'].replace('|', '_'))
    d1, log = os.path.join(w, 'd_1.txt'), os.path.join(w, f'run_{heap}.out')
    gc1, gc2, flog = f'gc_scan_{heap}.log', f'gc_finish_{heap}.log', os.path.join(w, f'finish_{heap}.out')
    for x in (d1, os.path.join(w, gc1), os.path.join(w, gc2)):
        if os.path.exists(x): os.remove(x)
    rss = 0
    res = {k: '' for k in FIELDS}

    def mem():   # memory columns: peaks over the steps run so far
        hp = [v for v in (mm.peak_after_gc(os.path.join(w, g)) for g in (gc1, gc2)) if v is not None]
        res.update(peak_heap_mb=f'{max(hp):.0f}' if hp else '', peak_rss_mb=f'{rss:.0f}' if rss else '',
                   jvm=mm.java_version(tf.J))
        return res

    t0 = time.time()
    p = subprocess.Popen([tf.J, '-Dkj.dump=d', f'-Xmx{heap}', '-XX:+UseCompactObjectHeaders', '-XX:+ExitOnOutOfMemoryError',
                          *mm.gc_flags(gc1), '-jar', f'{tf.FF}/KnotJob_dump.jar', 'k.txt', '-scr', '-nf'],
                         cwd=w, stdout=open(log, 'w'), stderr=subprocess.STDOUT)
    while not tf.complete(d1) and p.poll() is None and time.time() - t0 < cap:
        rss = max(rss, mm.rss_mb(p.pid))
        time.sleep(5)
    scan = time.time() - t0
    if p.poll() is None: p.kill()
    p.wait()
    res.update(id=r['id'], crossings=r['crossings'], heap=heap, cap=str(cap), scan_s=f'{scan:.0f}')
    if not tf.complete(d1):
        oom = 'OutOfMemoryError' in open(log, errors='replace').read()
        res['status'] = f'out of memory at {heap}' if oom else f'no copy within {cap} s'
        return mem()
    t1 = time.time()
    q = subprocess.Popen([tf.J, f'-Xmx{heap}', *mm.gc_flags(gc2), '-cp', tf.CP,
                          'knotjob.homology.oddkhov.unified.sinv.FastFinish', 'p2', 'd_1.txt'],
                         cwd=w, stdout=open(flog, 'w'), stderr=subprocess.STDOUT)
    while True:
        rss = max(rss, mm.rss_mb(q.pid))
        try:
            q.wait(timeout=2)
            out = open(flog, errors='replace').read()
            break
        except subprocess.TimeoutExpired:
            if time.time() - t1 > 7200:
                q.kill(); q.wait(); out = 'timeout'
                break
    res['finish_s'] = f'{time.time() - t1:.0f}'
    mem()
    m = tf.LINE.search(out)
    if not m:
        res['status'] = 'fast finish failed: ' + out[-200:].replace('\n', ' ')
        return res
    res.update(graded=m.group(1), anchor=m.group(3), sc_K=m.group(4), precision=m.group(5))
    res['status'] = 'keeps -2 (not slice)' if m.group(4) == '-2' else 'CHECK: ' + m.group(4)
    try: os.remove(d1)   # the copies are large; keep only the result
    except OSError: pass
    return res


def ensure_header():
    """OUT written before 27 Nov 2026 lacks the memory columns: rewrite it once with the new header (old rows blank
    there; a row already written with the new columns under the old header is moved into them). Call only while
    nothing else is writing OUT."""
    if not os.path.exists(OUT): return
    with open(OUT, newline='') as fh:
        rd = csv.DictReader(fh); head = rd.fieldnames; rows = list(rd)
    if head == FIELDS: return
    assert head == FIELDS[:len(head)], head
    for row in rows:
        extra = row.pop(None, None)
        if extra: row.update(zip(FIELDS[len(head):], extra))
    with open(OUT + '.tmp', 'w', newline='') as fh:
        wr = csv.DictWriter(fh, fieldnames=FIELDS, restval=''); wr.writeheader(); wr.writerows(rows)
    os.replace(OUT + '.tmp', OUT)


def main():
    todo = [r for r in csv.DictReader(open(IN)) if r['status'].startswith('no copy')]
    att = defaultdict(dict)                                                   # id -> heap -> status
    if os.path.exists(OUT):
        for a in csv.DictReader(open(OUT)): att[a['id']][a['heap']] = a['status']
    if sys.argv[1:] == ['dry']:
        for r in todo: print(r['id'], r['crossings'], dict(att[r['id']]))
        print(len(todo), 'open in', IN)
        return
    workers, h1, c1, h2, c2 = int(sys.argv[1]), sys.argv[2], int(sys.argv[3]), sys.argv[4], int(sys.argv[5])
    ensure_header()
    new = not os.path.exists(OUT)
    with open(OUT, 'a', newline='') as fo:
        wr = csv.DictWriter(fo, fieldnames=FIELDS)
        if new: wr.writeheader()

        def run(rows, n, heap, cap):
            print(time.strftime('%H:%M:%S'), f'{len(rows)} to do, {n} at a time, heap {heap}, cap {cap} s', flush=True)
            with ThreadPoolExecutor(n) as ex:
                for fu in as_completed([ex.submit(one, r, heap, cap) for r in rows]):
                    res = fu.result()
                    wr.writerow(res); fo.flush(); att[res['id']][heap] = res['status']
                    print(time.strftime('%H:%M:%S'), res['id'], res['crossings'], 'cr | heap', heap, '| scan',
                          res['scan_s'], 's | finish', res['finish_s'], 's |', res['status'], flush=True)

        open_ = lambda r: not any(settled(s) for s in att[r['id']].values())
        run([r for r in todo if open_(r) and h1 not in att[r['id']]], workers, h1, c1)
        run([r for r in todo if open_(r) and h2 not in att[r['id']]
             and any(v.startswith('out of memory') for v in att[r['id']].values())], 1, h2, c2)
    print('DONE', flush=True)
    try:                                     # refresh the per-twist heap_needed column
        import heap_ranges; heap_ranges.update()
    except Exception as e:
        print('heap_ranges failed:', e, flush=True)


if __name__ == '__main__':
    main()
