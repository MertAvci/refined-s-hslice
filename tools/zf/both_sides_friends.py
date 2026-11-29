"""Option (2), stage 2 (28 Nov 2026): 0-friends of the knots that are H-slice on BOTH sides, and their invariants.
For such a knot K (one-sign unknotting both ways), any 0-friend K' with a nonzero s~c is decisive: by Conjecture A and
Nakamura's transfer its -2 must lie on the swap side, and then the trace swap gives an exotic #^n CP^2 (or, if it lies
on the transfer side, Conjecture A is false). A friend with s != 0 would contradict the d-invariant/tau link unless
s != 2 tau, and would also be decisive. Friends come from friend_finder.friends (geodesics up to MAX_LEN), with
chirality matching K by construction. KnotJob -s0 -scr on friends of at most MAXX crossings.
Output tools/zf/both_sides_friends.csv; friend diagrams in runs/both_sides_friends/.
Usage: both_sides_friends.py [MAX_LEN=3.0] [MAXX=40] [WORKERS=3]"""
import csv, os, re, subprocess, sys, time
import multiprocessing as mp
import snappy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import friend_finder as FF
HERE = os.path.dirname(os.path.abspath(__file__))
RUN = os.path.expanduser('~/spc4-lab/runs/both_sides_friends')
JAVA = '/opt/homebrew/opt/openjdk@23/bin/java'
KJ = os.path.expanduser('~/spc4-lab/tools/KnotJob/KnotJob.jar')


def knotjob(path, tmo=900):
    try:
        p = subprocess.run([JAVA, '-Xmx3g', '-jar', KJ, os.path.basename(path), '-s0', '-scr', '-nf'],
                           cwd=os.path.dirname(path), capture_output=True, text=True, timeout=tmo)
        o = p.stdout + p.stderr
        s = re.search(r'S-Invariant mod 0\s*:\s*(-?\d+)', o)
        m = re.search(r'Complete reduced LS-Invariant\s*:\s*\((-?\d+),\s*(-?\d+)\)', o)
        return (int(s.group(1)) if s else None), (f'({m.group(1)}, {m.group(2)})' if m else None), ''
    except subprocess.TimeoutExpired:
        return None, None, f'TIMEOUT {tmo}s'


def one(args):
    name, max_len, maxx = args
    t0 = time.time()
    rows = []
    try:
        fr = FF.friends(snappy.Link(name), max_len=max_len, diagrams=True)
    except Exception as e:
        return [dict(base=name, note=f'friend search error {type(e).__name__}')]
    if not fr:
        return [dict(base=name, note='no friends', seconds=round(time.time() - t0))]
    for i, f in enumerate(fr):
        row = dict(base=name, friend=i, length=f.get('length'), volume=f.get('volume'), crossings=f.get('crossings'),
                   orientation=f.get('orientation'), note=f.get('error', ''))
        if 'PD' in f and f['crossings'] <= maxx:
            path = f'{RUN}/{name}_f{i}.txt'
            open(path, 'w').write(f'{name}_f{i} = PD[' + ','.join('X[%d,%d,%d,%d]' % tuple(c) for c in f['PD']) + ']\n')
            s, pair, note = knotjob(path)
            row.update(s=s, pair=pair, note=note or row['note'],
                       DECISIVE=bool((s not in (None, 0)) or (pair not in (None, '(0, 0)'))))
        elif 'PD' in f:
            row['note'] = f'skipped: {f["crossings"]} crossings > {maxx}'
        rows.append(row)
    rows[-1]['seconds'] = round(time.time() - t0)
    return rows


if __name__ == '__main__':
    max_len = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    maxx = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    os.makedirs(RUN, exist_ok=True)
    targets = [r['name'] for r in sorted(csv.DictReader(open(f'{HERE}/both_sides.csv')), key=lambda r: int(r['crossings'])) if r['pos_hit'] and r['neg_hit']]
    print(len(targets), 'knots H-slice on both sides', flush=True)
    F = ['base', 'friend', 'length', 'volume', 'crossings', 'orientation', 's', 'pair', 'DECISIVE', 'note', 'seconds']
    dec = 0
    with mp.Pool(workers, maxtasksperchild=8) as p, open(f'{HERE}/both_sides_friends.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, F, restval=''); w.writeheader()
        for i, rows in enumerate(p.imap_unordered(one, [(n, max_len, maxx) for n in targets]), 1):
            w.writerows(rows); f.flush()
            dec += sum(1 for r in rows if r.get('DECISIVE'))
            if i % 20 == 0:
                print(i, 'knots done;', dec, 'decisive', flush=True)
    print('finished;', dec, 'DECISIVE friends', flush=True)
