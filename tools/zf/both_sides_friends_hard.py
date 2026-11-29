"""Hard pass of the both-sides friend search (29 Nov 2026, user's go): friends too wide for plain KnotJob (girth above
GMAX in the girth pass, or timed out there), with the pipeline used for 16n68278's friend (diary 26-27 Nov):
1. KnotJob_dump.jar (-scr) until its pass-1 copy d_1.txt is complete (cap CAP s, heap HEAP); KnotJob is then stopped;
2. FastFinish p2 on d_1.txt gives s, the anchor and s~c(K') (the 2-adic fast finish);
3. dual_dump.py turns d_1.txt into the complex of the mirror (our derivation, validated 40/40 on known cases), and
   FastFinish p2 on that gives s~c(mirror of K').
One knot at a time, thinnest first (girth, then crossings). DECISIVE if s != 0 or either s~c != 0: the dumps are then
kept for exact certification (tools/exact/sc_cert.py, check_cert.py) and a direct check; otherwise they are deleted.
Resumable: friends already in the output are skipped.
Output tools/zf/both_sides_friends_hard.csv; work directories runs/both_sides_hard/.
Usage: both_sides_friends_hard.py [HEAP=30g] [CAP=28800] [GMAX=10]"""
import csv, json, os, subprocess, sys, time
sys.path.insert(0, os.path.expanduser('~/spc4-lab/tools/fastfinish'))
import twist_finish as tf
HERE = os.path.dirname(os.path.abspath(__file__))
RUN = os.path.expanduser('~/spc4-lab/runs/both_sides_hard')
EXACT = os.path.expanduser('~/spc4-lab/tools/exact')
PY = os.path.expanduser('~/spc4-lab/venv/bin/python')
OUT = f'{HERE}/both_sides_friends_hard.csv'
FIELDS = ['base', 'friend', 'source', 'girth', 'crossings', 'scan_s', 's', 'anchor', 'sc', 'sc_mirror', 'DECISIVE',
          'status', 'seconds']


def fastfinish(w, dump, heap, tmo=7200):
    path = os.path.join(w, f'finish_{dump}.out')
    try:
        subprocess.run([tf.J, f'-Xmx{heap}', '-cp', tf.CP, 'knotjob.homology.oddkhov.unified.sinv.FastFinish', 'p2', dump],
                       cwd=w, stdout=open(path, 'w'), stderr=subprocess.STDOUT, timeout=tmo)
    except subprocess.TimeoutExpired:
        return None
    return tf.LINE.search(open(path, errors='replace').read())


def one(job, heap, cap):
    w = os.path.join(RUN, f'{job["base"]}_{job["friend"]}')
    os.makedirs(w, exist_ok=True)
    open(os.path.join(w, 'k.txt'), 'w').write(job['pd'])
    d1, log = os.path.join(w, 'd_1.txt'), os.path.join(w, 'run.out')
    if os.path.exists(d1):
        os.remove(d1)
    res = {k: job.get(k, '') for k in ('base', 'friend', 'source', 'girth', 'crossings')}
    t0 = time.time()
    p = subprocess.Popen([tf.J, '-Dkj.dump=d', f'-Xmx{heap}', '-XX:+UseCompactObjectHeaders',
                          '-XX:+ExitOnOutOfMemoryError', '-jar', f'{tf.FF}/KnotJob_dump.jar', 'k.txt', '-scr', '-nf'],
                         cwd=w, stdout=open(log, 'w'), stderr=subprocess.STDOUT)
    while not tf.complete(d1) and p.poll() is None and time.time() - t0 < cap:
        time.sleep(10)
    if p.poll() is None:
        p.kill()
    p.wait()
    res['scan_s'] = round(time.time() - t0)
    if not tf.complete(d1):
        oom = 'OutOfMemoryError' in open(log, errors='replace').read()
        res['status'] = f'out of memory at {heap}' if oom else f'no copy within {cap} s'
        return res
    m = fastfinish(w, 'd_1.txt', heap)
    if not m or m.group(4) == 'null':
        res['status'] = 'fast finish failed or undecided'
        return res
    res.update(s=m.group(2), anchor=m.group(3), sc=m.group(4))
    subprocess.run([PY, os.path.join(EXACT, 'dual_dump.py'), d1, os.path.join(w, 'dual_d1.txt')], check=True,
                   capture_output=True)
    m2 = fastfinish(w, 'dual_d1.txt', heap)
    res['sc_mirror'] = m2.group(4) if m2 and m2.group(4) != 'null' else ''
    res['status'] = 'done' if res['sc_mirror'] != '' else 'mirror value undecided'
    res['DECISIVE'] = any(v not in ('', '0') for v in (res['s'], res['sc'], res['sc_mirror']))
    res['seconds'] = round(time.time() - t0)
    if not res['DECISIVE']:
        for f in ('d_1.txt', 'dual_d1.txt'):
            try: os.remove(os.path.join(w, f))
            except OSError: pass
    return res


if __name__ == '__main__':
    heap = sys.argv[1] if len(sys.argv) > 1 else '30g'
    cap = int(sys.argv[2]) if len(sys.argv) > 2 else 28800
    gmax = int(sys.argv[3]) if len(sys.argv) > 3 else 10
    os.makedirs(RUN, exist_ok=True)
    jobs = json.load(open(f'{HERE}/both_sides_friends_girth_jobs.json'))['jobs']
    girth_rows = {(r['base'], r['friend'], r['source']): r for r in csv.DictReader(open(f'{HERE}/both_sides_friends_girth.csv'))
                  if r.get('friend') not in (None, '')}
    queue = []
    for j in jobs:
        r = girth_rows.get((j['base'], str(j['friend']), j['source']))
        if j['girth'] > gmax or (r is not None and r.get('pair') in (None, '')):
            queue.append(j)
    queue.sort(key=lambda j: (j['girth'], j['crossings']))
    done = set()
    if os.path.exists(OUT):
        done = {(r['base'], r['friend']) for r in csv.DictReader(open(OUT))}
    else:
        with open(OUT, 'w', newline='') as fh:
            csv.DictWriter(fh, fieldnames=FIELDS).writeheader()
    queue = [j for j in queue if (j['base'], str(j['friend'])) not in done]
    print(time.strftime('%H:%M'), f'hard pass: {len(queue)} friends queued (heap {heap}, cap {cap} s), first girths '
          f'{[j["girth"] for j in queue[:10]]}', flush=True)
    for n, j in enumerate(queue, 1):
        res = one(j, heap, cap)
        with open(OUT, 'a', newline='') as fh:
            csv.DictWriter(fh, fieldnames=FIELDS, extrasaction='ignore').writerow(res)
        print(time.strftime('%H:%M'), f'{n}/{len(queue)} {j["base"]} friend {j["friend"]} girth {j["girth"]} '
              f'{j["crossings"]} cr: {res.get("status")} s={res.get("s", "")} sc={res.get("sc", "")} '
              f'mirror={res.get("sc_mirror", "")}{"  DECISIVE" if res.get("DECISIVE") else ""}', flush=True)
