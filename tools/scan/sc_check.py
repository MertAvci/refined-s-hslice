"""KnotJob s~c on the 'open' twisted knots of a twist scan (sigma = 0, square det, Fox-Milnor, tau = eps = 0).
s~c vanishes on slice knots, so a nonzero value on either chirality proves the twisted knot is not slice.  If everything
vanishes, the twisted knot is a candidate: a ribbon disk for it would make the original knot H-slice in CP^2 while its
s~c is -2, a counterexample to Conjecture A.
Smallest knots first; saves after every knot; rerunning resumes.
Usage: python sc_check.py SCAN.csv [HEAP=3g] [TIMEOUT_MIN=20] [SIDE=minus2|zero] [WORKERS=4] [SAMPLE=0 (all)]"""
import csv, hashlib, json, os, random, re, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor, as_completed
import spherogram
from twist_scan import consecutive_pd

KJ = os.path.expanduser('~/spc4-lab/tools/KnotJob/KnotJob.jar')
JAVA = '/opt/homebrew/opt/openjdk@23/bin/java'
PAT = re.compile(r'Complete reduced LS-Invariant\s*:\s*\((-?\d+),\s*(-?\d+)\)')

def run(job, work, heap, tmo):
    nc, rid, r, pd = job
    name = 'tw' + hashlib.md5(rid.encode()).hexdigest()[:12]
    with open(os.path.join(work, name + '.txt'), 'w') as kf:
        kf.write(f"{name} = PD[{','.join(f'X[{a},{b},{c},{d}]' for a, b, c, d in pd)}]\n")
    t0 = time.time()
    try:
        p = subprocess.run([JAVA, f'-Xmx{heap}', '-jar', KJ, name + '.txt', '-scr', '-nf'], cwd=work,
                           capture_output=True, text=True, timeout=tmo)
        m = PAT.search(p.stdout + p.stderr)
        a, b = (int(m.group(1)), int(m.group(2))) if m else ('', '')
        v = 'ERROR' if not m else 'not slice (s~c)' if (a, b) != (0, 0) else 'CANDIDATE'
    except subprocess.TimeoutExpired:
        a, b, v = '', '', 'TIMEOUT'
    return [rid, r['knot'], r['side'], r['arc'], nc, a, b, v, round(time.time() - t0), json.dumps(pd)]


if __name__ == '__main__':
    scan = sys.argv[1]; heap = sys.argv[2] if len(sys.argv) > 2 else '3g'
    tmo = 60 * float(sys.argv[3]) if len(sys.argv) > 3 else 1200
    side = sys.argv[4] if len(sys.argv) > 4 else 'minus2'
    workers = int(sys.argv[5]) if len(sys.argv) > 5 else 4
    sample = int(sys.argv[6]) if len(sys.argv) > 6 else 0
    maxc = int(sys.argv[7]) if len(sys.argv) > 7 else 0   # skip knots above this many crossings (0 = no cap)
    out =scan.replace('.csv', f'_sc_{side}.csv'); work = scan.replace('.csv', f'_sc_{side}_knots')
    os.makedirs(work, exist_ok=True)
    done = {r['id'] for r in csv.DictReader(open(out))} if os.path.exists(out) else set()
    rows = sorted((r for r in csv.DictReader(open(scan)) if r['verdict'] == 'open'
                   and r['sc_minus2_side'] == ('True' if side == 'minus2' else 'False')),
                  key=lambda r: (r['knot'], r['side'], r['arc']))
    if sample: rows = random.Random(0).sample(rows, min(sample, len(rows)))
    todo, skipped = [], 0
    for r in rows:
        rid = f"{r['knot']}|{r['side']}|{r['arc']}"
        if rid in done: continue
        L = spherogram.Link([tuple(q) for q in json.loads(r['twisted_PD'])]); L.simplify('global')
        if maxc and len(L.crossings) > maxc: skipped += 1; continue
        todo.append((len(L.crossings), rid, r, consecutive_pd(L)[0]))
    todo.sort(key=lambda t: t[0])
    print(f'{len(done)} done, {len(todo)} to check ({side} side, {workers} workers'
          + (f', {skipped} above {maxc} crossings skipped)' if skipped else ')'), flush=True)
    tally = {}
    with open(out, 'a', newline='') as fh, ThreadPoolExecutor(workers) as ex:
        w = csv.writer(fh)
        if not done: w.writerow(['id', 'knot', 'side', 'arc', 'crossings', 'sc_K', 'minus_sc_mK', 'verdict', 'seconds', 'PD'])
        futs = [ex.submit(run, j, work, heap, tmo) for j in todo]
        for n, f in enumerate(as_completed(futs), 1):
            row = f.result(); w.writerow(row); fh.flush(); os.fsync(fh.fileno())
            key = f"{row[7]} ({row[5]}, {row[6]})"; tally[key] = tally.get(key, 0) + 1
            if row[7] in ('CANDIDATE', 'ERROR', 'TIMEOUT') or n % 100 == 0 or n == len(todo):
                print(f'{n}/{len(todo)}: ' + ', '.join(f'{k}={v}' for k, v in sorted(tally.items()))
                      + (f'  <- {row[7]}: {row[1]} {row[3]}' if row[7] != 'not slice (s~c)' else ''), flush=True)
