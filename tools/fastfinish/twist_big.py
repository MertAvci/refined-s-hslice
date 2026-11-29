"""The 500 twists on the -2 side that sc_check never tried (4-strand, open, more than 23 crossings after
simplification), settled with the fast finish like twist_finish.py: KnotJob (validation copy KnotJob_dump.jar) until
its pass-1 copy is written, then FastFinish p2 on it. Same preparation as tools/scan/sc_check.py (spherogram
simplify('global'), consecutive labels). Smallest first, WORKERS at a time, CAP seconds per scan; resumable (skips
ids already in the output). A 2-adic -2 is conclusive for the one-way-rule table; a 0 would need the odd-prime check.

Usage: twist_big.py WORKERS CAP_SECONDS      results: tools/scan/twist_big_fastfinish.csv
"""
import csv, json, os, sys, time, subprocess
from concurrent.futures import ThreadPoolExecutor
import spherogram

sys.path.insert(0, os.path.expanduser('~/spc4-lab/tools/scan'))
from cc_scan import consecutive_pd
sys.path.insert(0, os.path.expanduser('~/spc4-lab/tools/fastfinish'))
import twist_finish as tf

SCAN = os.path.expanduser('~/spc4-lab/tools/scan')
OUT = f'{SCAN}/twist_big_fastfinish.csv'
ROOT = tf.ROOT.replace('twistfinish', 'twistbig')
FIELDS = ['id', 'crossings', 'scan_s', 'finish_s', 'sc_K', 'graded', 'anchor', 'precision', 'status']


def prepare():
    done = {r['id'] for r in csv.DictReader(open(f'{SCAN}/twist4_all_sc_minus2.csv'))}
    if os.path.exists(OUT): done |= {r['id'] for r in csv.DictReader(open(OUT))}
    todo = []
    for r in csv.DictReader(open(f'{SCAN}/twist4_all.csv')):
        if r['verdict'] != 'open' or r['sc_minus2_side'] != 'True': continue
        rid = f"{r['knot']}|{r['side']}|{r['arc']}"
        if rid in done: continue
        L = spherogram.Link([tuple(q) for q in json.loads(r['twisted_PD'])])
        L.simplify('global')
        todo.append({'id': rid, 'crossings': str(len(L.crossings)), 'PD': str(consecutive_pd(L)[0])})
    todo.sort(key=lambda r: int(r['crossings']))
    return todo


def one(r, cap, heap='4g'):
    w = os.path.join(ROOT, r['id'].replace('|', '_'))
    os.makedirs(w, exist_ok=True)
    pd = eval(r['PD'])
    with open(os.path.join(w, 'k.txt'), 'w') as f:
        f.write(f"k = PD[{','.join(f'X[{a},{b},{c},{d}]' for a, b, c, d in pd)}]\n")
    t0 = time.time()
    p = subprocess.Popen([tf.J, '-Dkj.dump=d', f'-Xmx{heap}', '-jar', f'{tf.FF}/KnotJob_dump.jar', 'k.txt', '-scr', '-nf'],
                         cwd=w, stdout=open(os.path.join(w, 'run.out'), 'w'), stderr=subprocess.STDOUT)
    d1 = os.path.join(w, 'd_1.txt')
    while not tf.complete(d1) and p.poll() is None and time.time() - t0 < cap:
        time.sleep(5)
    scan = time.time() - t0
    if p.poll() is None: p.kill()
    p.wait()
    res = {k: '' for k in FIELDS}
    res.update(id=r['id'], crossings=r['crossings'], scan_s=f'{scan:.0f}')
    if not tf.complete(d1):
        res['status'] = f'no copy within {cap} s'
        return res
    t1 = time.time()
    try:
        f = subprocess.run([tf.J, f'-Xmx{heap}', '-cp', tf.CP, 'knotjob.homology.oddkhov.unified.sinv.FastFinish', 'p2',
                            'd_1.txt'], cwd=w, capture_output=True, text=True, timeout=7200)
        out = f.stdout + f.stderr
    except subprocess.TimeoutExpired:
        out = 'timeout'
    res['finish_s'] = f'{time.time() - t1:.0f}'
    m = tf.LINE.search(out)
    if not m:
        res['status'] = 'fast finish failed: ' + out[-200:].replace('\n', ' ')
        return res
    res.update(graded=m.group(1), anchor=m.group(3), sc_K=m.group(4), precision=m.group(5))
    res['status'] = 'keeps -2 (not slice)' if m.group(4) == '-2' else 'CHECK: ' + m.group(4)
    try: os.remove(d1)   # the copies are large; keep only the result
    except OSError: pass
    return res


def main():
    workers, cap = int(sys.argv[1]), int(sys.argv[2])
    os.makedirs(ROOT, exist_ok=True)
    todo = prepare()
    print(time.strftime('%H:%M:%S'), f'{len(todo)} twists to do, crossings {todo[0]["crossings"]}..{todo[-1]["crossings"]}, '
          f'{workers} at a time, cap {cap} s', flush=True)
    new = not os.path.exists(OUT)
    with open(OUT, 'a', newline='') as fo, ThreadPoolExecutor(workers) as ex:
        wr = csv.DictWriter(fo, fieldnames=FIELDS)
        if new: wr.writeheader()
        for res in ex.map(lambda r: one(r, cap), todo):
            wr.writerow(res)
            fo.flush()
            print(time.strftime('%H:%M:%S'), res['id'], res['crossings'], 'cr | scan', res['scan_s'], 's | finish',
                  res['finish_s'], 's |', res['status'], flush=True)
    print('DONE', flush=True)


if __name__ == '__main__':
    main()
