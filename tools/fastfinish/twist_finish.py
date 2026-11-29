"""Settle the twists that timed out in sc_check (TIMEOUT rows of tools/scan/twist{2,4}_all_sc_minus2.csv) with the
fast finish. Per knot: run the validation copy KnotJob_dump.jar until its first lipSarkize copy (pass 1 = s~c of the
twisted knot itself, the number the one-way rule is about) is written, stop KnotJob, run FastFinish p2 on that copy.
A 2-adic value of -2 is conclusive for the table (an odd-prime entry could only lower the anchor); a 0 would need the
odd-prime check and an exact confirmation.

Usage: twist_finish.py WORKERS CAP_SECONDS [SKIP_IDS_FILE]     results: tools/scan/twist_timeouts_fastfinish.csv
"""
import ast, csv, os, re, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

J = '/opt/homebrew/opt/openjdk@25/bin/java'
FF = os.path.expanduser('~/spc4-lab/tools/fastfinish')
KJ = os.path.expanduser('~/spc4-lab/tools/KnotJob/KnotJob.jar')
SCAN = os.path.expanduser('~/spc4-lab/tools/scan')
CP = f'{FF}/build_fast:{FF}/build2:{KJ}'
ROOT = '~/spc4-lab/scratch/twistfinish'
OUT = f'{SCAN}/twist_timeouts_fastfinish.csv'
LINE = re.compile(r'\| graded (.*?) \| s=(-?\d+) anchor=(-?\d+) \| value (-?\d+|null).*?2-adic: (.*?) \| (\d+) ms')


def complete(path):
    if not os.path.exists(path): return False
    with open(path, 'rb') as f:
        f.seek(max(0, os.path.getsize(path) - 8))
        return f.read().strip().endswith(b'END')


def one(r, cap):
    w = os.path.join(ROOT, r['id'].replace('|', '_'))
    os.makedirs(w, exist_ok=True)
    pd = ast.literal_eval(r['PD'])
    with open(os.path.join(w, 'k.txt'), 'w') as f:
        f.write(f"k = PD[{','.join(f'X[{a},{b},{c},{d}]' for a, b, c, d in pd)}]\n")
    t0 = time.time()
    p = subprocess.Popen([J, '-Dkj.dump=d', '-Xmx3g', '-jar', f'{FF}/KnotJob_dump.jar', 'k.txt', '-scr', '-nf'],
                         cwd=w, stdout=open(os.path.join(w, 'run.out'), 'w'), stderr=subprocess.STDOUT)
    d1 = os.path.join(w, 'd_1.txt')
    while not complete(d1) and p.poll() is None and time.time() - t0 < cap:
        time.sleep(5)
    scan = time.time() - t0
    if p.poll() is None: p.kill()
    p.wait()
    res = {'id': r['id'], 'strands': '2' if 'twist2' in r['_src'] else '4', 'crossings': r['crossings'],
           'scan_s': f'{scan:.0f}', 'finish_s': '', 'sc_K': '', 'graded': '', 'anchor': '', 'precision': ''}
    if not complete(d1):
        res['status'] = f'no copy within {cap} s'
        return res
    t1 = time.time()
    f = subprocess.run([J, '-Xmx3g', '-cp', CP, 'knotjob.homology.oddkhov.unified.sinv.FastFinish', 'p2', 'd_1.txt'],
                       cwd=w, capture_output=True, text=True, timeout=3600)
    res['finish_s'] = f'{time.time() - t1:.0f}'
    m = LINE.search(f.stdout)
    if not m:
        res['status'] = 'fast finish failed: ' + (f.stdout + f.stderr)[-200:].replace('\n', ' ')
        return res
    res.update(graded=m.group(1), anchor=m.group(3), sc_K=m.group(4), precision=m.group(5))
    res['status'] = 'keeps -2 (not slice)' if m.group(4) == '-2' else 'CHECK: ' + m.group(4)
    return res


def main():
    workers, cap = int(sys.argv[1]), int(sys.argv[2])
    skip = set(open(sys.argv[3]).read().split()) if len(sys.argv) > 3 else set()
    rows = []
    for fn in ('twist2_all_sc_minus2.csv', 'twist4_all_sc_minus2.csv'):
        for r in csv.DictReader(open(f'{SCAN}/{fn}')):
            if r['verdict'] == 'TIMEOUT' and r['id'] not in skip:
                r['_src'] = fn
                rows.append(r)
    print(f'{len(rows)} knots, {workers} at a time, cap {cap} s', flush=True)
    os.makedirs(ROOT, exist_ok=True)
    fields = ['id', 'strands', 'crossings', 'scan_s', 'finish_s', 'sc_K', 'graded', 'anchor', 'precision', 'status']
    new = not os.path.exists(OUT)
    with open(OUT, 'a', newline='') as fo, ThreadPoolExecutor(workers) as ex:
        wr = csv.DictWriter(fo, fieldnames=fields)
        if new: wr.writeheader()
        for res in ex.map(lambda r: one(r, cap), rows):
            wr.writerow(res)
            fo.flush()
            print(time.strftime('%H:%M:%S'), res['id'], res['crossings'], 'cr | scan', res['scan_s'], 's | finish',
                  res['finish_s'], 's |', res['status'], flush=True)
    print('DONE', flush=True)


if __name__ == '__main__':
    main()
