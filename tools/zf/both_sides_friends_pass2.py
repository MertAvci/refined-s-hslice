"""Pass 2 of the both-sides friend search (29 Nov 2026, overnight).
Pass 1 (both_sides_friends.py) skipped friends with more than 40 crossings and gave up on some after 900 s. Here:
- for every base with a skipped friend, recompute its friends exactly as pass 1 (friend_finder, geodesics up to 3.0),
  and drop friends that pass 1 already computed (matched by volume and geodesic length);
- for the pass-1 timeouts, reread the saved diagram;
- shrink each diagram by Reidemeister moves only (spherogram: global simplify, then rounds of backtrack + global
  simplify, keeping the smallest). Reidemeister moves do not change the knot, so chirality is kept;
- run KnotJob on the friends with at most MAXX crossings after shrinking, smallest first: -s0 (s over Q, 600 s), then
  -s0 -scr (s~c pair, TMO s). DECISIVE if s != 0 or the pair is not (0, 0), as in pass 1.
Output tools/zf/both_sides_friends_pass2.csv; diagrams in runs/both_sides_friends_pass2/.
Usage: both_sides_friends_pass2.py [MAXX=55] [WORKERS=3] [TMO=1800] [--test BASE]"""
import csv, os, re, subprocess, sys, time
import multiprocessing as mp
import snappy, spherogram
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import friend_finder as FF
RUN1 = os.path.expanduser('~/spc4-lab/runs/both_sides_friends')
RUN = os.path.expanduser('~/spc4-lab/runs/both_sides_friends_pass2')
JAVA = '/opt/homebrew/opt/openjdk@23/bin/java'
KJ = os.path.expanduser('~/spc4-lab/tools/KnotJob/KnotJob.jar')


def pd_text(name, L):
    return f'{name} = PD[' + ','.join('X[%d,%d,%d,%d]' % tuple(c) for c in L.PD_code()) + ']\n'


def read_pd(path):
    return [tuple(map(int, m)) for m in re.findall(r'X\[(\d+),(\d+),(\d+),(\d+)\]', open(path).read())]


def shrink(pd, rounds=25):
    best = spherogram.Link(pd)
    best.simplify('global')
    for _ in range(rounds):
        L = best.copy()
        L.backtrack(steps=max(10, len(L.crossings) // 4))
        L.simplify('global')
        if len(L.crossings) < len(best.crossings):
            best = L
    return best


def knotjob(path, flags, tmo):
    try:
        p = subprocess.run([JAVA, '-Xmx6g', '-jar', KJ, os.path.basename(path)] + flags + ['-nf'],
                           cwd=os.path.dirname(path), capture_output=True, text=True, timeout=tmo)
        o = p.stdout + p.stderr
        s = re.search(r'S-Invariant mod 0\s*:\s*(-?\d+)', o)
        m = re.search(r'Complete reduced LS-Invariant\s*:\s*\((-?\d+),\s*(-?\d+)\)', o)
        return (int(s.group(1)) if s else None), (f'({m.group(1)}, {m.group(2)})' if m else None), ''
    except subprocess.TimeoutExpired:
        return None, None, f'TIMEOUT {tmo}s'


def prepare(args):
    """Friends of one base that still need work, shrunk. Returns a list of job dicts."""
    base, done = args
    jobs = []
    try:
        fr = FF.friends(snappy.Link(base), max_len=3.0, diagrams=True)
    except Exception as e:
        return [dict(base=base, note=f'friend search error {type(e).__name__}')]
    for i, f in enumerate(fr or []):
        key = (round(float(f.get('volume') or 0), 5), round(float(abs(complex(f.get('length') or 0))), 5))
        if key in done or 'PD' not in f:
            continue
        L = shrink(f['PD'])
        jobs.append(dict(base=base, friend=i, length=f.get('length'), volume=f.get('volume'),
                         crossings_before=f['crossings'], crossings=len(L.crossings), pd=pd_text(f'{base}_p{i}', L)))
    return jobs


def prepare_timeout(row):
    path = f'{RUN1}/{row["base"]}_f{row["friend"]}.txt'
    L = shrink(read_pd(path))
    return [dict(base=row['base'], friend=row['friend'], length=row['length'], volume=row['volume'],
                 crossings_before=row['crossings'], crossings=len(L.crossings),
                 pd=pd_text(f'{row["base"]}_t{row["friend"]}', L), retry='pass-1 timeout')]


def run(args):
    job, maxx, tmo = args
    t0 = time.time()
    row = {k: v for k, v in job.items() if k != 'pd'}
    if job['crossings'] > maxx:
        row['note'] = f'still {job["crossings"]} crossings > {maxx}'
        return row
    tag = 't' if job.get('retry') else 'p'
    path = f'{RUN}/{job["base"]}_{tag}{job["friend"]}.txt'
    open(path, 'w').write(job['pd'])
    s, _, note_s = knotjob(path, ['-s0'], 600)
    s2, pair, note = knotjob(path, ['-s0', '-scr'], tmo)
    s = s if s is not None else s2
    row.update(s=s, pair=pair, note='; '.join(x for x in (note_s and 's ' + note_s, note) if x),
               DECISIVE=bool((s not in (None, 0)) or (pair not in (None, '(0, 0)'))), seconds=round(time.time() - t0))
    return row


if __name__ == '__main__':
    os.makedirs(RUN, exist_ok=True)
    if '--test' in sys.argv:
        base = sys.argv[sys.argv.index('--test') + 1]
        for j in prepare((base, set())):
            print(j.get('base'), j.get('friend'), j.get('crossings_before'), '->', j.get('crossings'), j.get('note', ''))
        sys.exit()
    maxx, workers, tmo = (int(sys.argv[i]) if len(sys.argv) > i else d for i, d in ((1, 55), (2, 3), (3, 1800)))
    rows1 = list(csv.DictReader(open(f'{HERE}/both_sides_friends.csv')))
    done = {}
    for r in rows1:
        if r.get('s') not in (None, ''):
            key = (round(float(r['volume']), 5), round(abs(complex(r['length'].replace(' ', ''))), 5))
            done.setdefault(r['base'], set()).add(key)
    bases = sorted({r['base'] for r in rows1 if r['note'].startswith('skipped')})
    timeouts = [r for r in rows1 if r['note'].startswith('TIMEOUT')]
    print(time.strftime('%H:%M'), f'{len(bases)} bases with skipped friends, {len(timeouts)} pass-1 timeouts', flush=True)
    with mp.Pool(workers) as pool:
        jobs = [j for js in pool.imap_unordered(prepare, [(b, done.get(b, set())) for b in bases]) for j in js]
    jobs += [j for r in timeouts for j in prepare_timeout(r)]
    errors = [j for j in jobs if 'note' in j]
    jobs = sorted([j for j in jobs if 'note' not in j], key=lambda j: j['crossings'])
    print(time.strftime('%H:%M'), f'{len(jobs)} friends to try; {sum(j["crossings"] <= maxx for j in jobs)} at most {maxx} '
          f'crossings after shrinking; {len(errors)} friend-search errors', flush=True)
    out = f'{HERE}/both_sides_friends_pass2.csv'
    fields = ['base', 'friend', 'retry', 'length', 'volume', 'crossings_before', 'crossings', 's', 'pair', 'DECISIVE', 'note',
              'seconds']
    with open(out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction='ignore'); w.writeheader()
        for e in errors:
            w.writerow(e)
        n = dec = 0
        with mp.Pool(workers) as pool:
            for row in pool.imap_unordered(run, [(j, maxx, tmo) for j in jobs]):
                w.writerow(row); fh.flush(); n += 1; dec += bool(row.get('DECISIVE'))
                if row.get('DECISIVE'):
                    print(time.strftime('%H:%M'), 'DECISIVE', row, flush=True)
                if n % 10 == 0:
                    print(time.strftime('%H:%M'), f'{n}/{len(jobs)} done; {dec} decisive', flush=True)
    print(time.strftime('%H:%M'), f'pass 2 done: {n} rows, {dec} decisive', flush=True)
