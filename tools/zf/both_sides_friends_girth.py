"""Girth pass of the both-sides friend search (29 Nov 2026; replaces pass 2, which went by crossing number).
KnotJob's cost is driven by the girth of the diagram (the scanning width; estimate from runs/pilot/redraw.py), not by
its crossing number. In pass 2, friends of girth 8-10 mostly finished and every girth-12 friend timed out.
For every friend not yet fully computed in pass 1 or pass 2 (pass-1 skipped friends, pass-1 timeouts, pass-2 partial
results): recompute it as in pass 1 (or reread the diagram pass 1 saved), shrink it by Reidemeister moves (chirality is
kept), and estimate its girth; if that is above GMAX, try random redraws by Reidemeister moves to thin it. Then run
KnotJob on every friend of girth <= GMAX, thinnest first: -s0 (900 s), then -s0 -scr (TMO s). Thicker friends are only
listed. DECISIVE if s != 0 or the pair is not (0, 0), as in pass 1.
Phase 1 writes the job list (girth, crossings, PD) to both_sides_friends_girth_jobs.json; phase 2 writes
both_sides_friends_girth.csv; diagrams go to runs/both_sides_friends_girth/.
Usage: both_sides_friends_girth.py [GMAX=10] [WORKERS=3] [TMO=3600] [--test BASE]"""
import csv, json, os, sys, time
import multiprocessing as mp
import snappy
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.expanduser('~/spc4-lab/runs/pilot'))
import friend_finder as FF
import both_sides_friends_pass2 as P2      # shrink, knotjob, pd_text, read_pd
import redraw                              # girth estimate
RUN = os.path.expanduser('~/spc4-lab/runs/both_sides_friends_girth')
JOBS = f'{HERE}/both_sides_friends_girth_jobs.json'


def key(volume, length):
    return (round(float(volume), 5), round(abs(complex(length)), 5))


def gir(L, restarts=60):
    return redraw.girth([tuple(c) for c in L.PD_code()], restarts=restarts)


def thin(pd, gmax):
    L = P2.shrink(pd, rounds=10)
    best = (gir(L), len(L.crossings), L)
    rounds = 25 if best[1] <= 150 else 5
    for _ in range(rounds):
        if best[0] <= gmax:
            break
        L2 = best[2].copy()
        L2.backtrack(steps=max(10, len(L2.crossings) // 3))
        L2.simplify('global')
        g2 = gir(L2, 40)
        if (g2, len(L2.crossings)) < best[:2]:
            best = (g2, len(L2.crossings), L2)
    return best


def prepare(args):
    base, done, gmax = args
    try:
        fr = FF.friends(snappy.Link(base), max_len=3.0, diagrams=True)
    except Exception as e:
        return [dict(base=base, note=f'friend search error {type(e).__name__}')]
    jobs = []
    for i, f in enumerate(fr or []):
        if 'PD' not in f or key(f.get('volume') or 0, f.get('length') or 0) in done:
            continue
        g, c, L = thin(f['PD'], gmax)
        jobs.append(dict(base=base, friend=i, source='recomputed', volume=f.get('volume'), length=str(f.get('length')),
                         crossings_before=f['crossings'], crossings=c, girth=g, pd=P2.pd_text(f'{base}_g{i}', L)))
    return jobs


def prepare_saved(args):
    row, gmax = args
    g, c, L = thin(P2.read_pd(f'{P2.RUN1}/{row["base"]}_f{row["friend"]}.txt'), gmax)
    return [dict(base=row['base'], friend=row['friend'], source='pass-1 timeout', volume=row['volume'],
                 length=row['length'], crossings_before=row['crossings'], crossings=c, girth=g,
                 pd=P2.pd_text(f'{row["base"]}_s{row["friend"]}', L))]


def run(args):
    job, gmax, tmo = args
    row = {k: v for k, v in job.items() if k != 'pd'}
    if job['girth'] > gmax:
        row['note'] = f'girth {job["girth"]} > {gmax}: not run'
        return row
    t0 = time.time()
    path = f'{RUN}/{job["base"]}_{"s" if job["source"] == "pass-1 timeout" else "g"}{job["friend"]}.txt'
    open(path, 'w').write(job['pd'])
    s, _, note_s = P2.knotjob(path, ['-s0'], 900)
    s2, pair, note = P2.knotjob(path, ['-s0', '-scr'], tmo)
    s = s if s is not None else s2
    row.update(s=s, pair=pair, note='; '.join(x for x in (note_s and 's ' + note_s, note) if x),
               DECISIVE=bool((s not in (None, 0)) or (pair not in (None, '(0, 0)'))), seconds=round(time.time() - t0))
    return row


if __name__ == '__main__':
    os.makedirs(RUN, exist_ok=True)
    if '--test' in sys.argv:
        for j in prepare((sys.argv[sys.argv.index('--test') + 1], set(), 10)):
            print(j.get('friend'), j.get('crossings_before'), '->', j.get('crossings'), 'girth', j.get('girth'), j.get('note', ''))
        sys.exit()
    args = sys.argv[1:]
    gmax, workers, tmo = (int(args[i]) if len(args) > i else d for i, d in ((0, 10), (1, 3), (2, 3600)))
    rows1 = list(csv.DictReader(open(f'{HERE}/both_sides_friends.csv')))
    rows2 = list(csv.DictReader(open(f'{HERE}/both_sides_friends_pass2.csv')))
    done = {}
    for r in rows1:
        if r.get('s') not in (None, ''):
            done.setdefault(r['base'], set()).add(key(r['volume'], r['length']))
    for r in rows2:
        if r.get('pair') not in (None, ''):
            done.setdefault(r['base'], set()).add(key(r['volume'], r['length']))
    bases = sorted({r['base'] for r in rows1 if r['note'].startswith('skipped')})
    timeouts = [r for r in rows1 if r['note'].startswith('TIMEOUT') and r['base'] not in bases
                and key(r['volume'], r['length']) not in done.get(r['base'], set())]
    print(time.strftime('%H:%M'), f'phase 1: {len(bases)} bases to recompute, {len(timeouts)} saved pass-1 timeouts', flush=True)
    jobs = []
    with mp.Pool(workers) as pool:
        for js in pool.imap_unordered(prepare, [(b, done.get(b, set()), gmax) for b in bases]):
            jobs += js
        for js in pool.imap_unordered(prepare_saved, [(r, gmax) for r in timeouts]):
            jobs += js
    errors = [j for j in jobs if 'note' in j]
    jobs = sorted([j for j in jobs if 'note' not in j], key=lambda j: (j['girth'], j['crossings']))
    json.dump(dict(errors=errors, jobs=jobs), open(JOBS, 'w'))
    dist = {}
    for j in jobs:
        dist[j['girth']] = dist.get(j['girth'], 0) + 1
    print(time.strftime('%H:%M'), f'phase 1 done: {len(jobs)} friends, girth distribution {dict(sorted(dist.items()))}; '
          f'{sum(j["girth"] <= gmax for j in jobs)} with girth <= {gmax}; {len(errors)} friend-search errors', flush=True)
    out = f'{HERE}/both_sides_friends_girth.csv'
    fields = ['base', 'friend', 'source', 'volume', 'length', 'crossings_before', 'crossings', 'girth', 's', 'pair',
              'DECISIVE', 'note', 'seconds']
    with open(out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction='ignore'); w.writeheader()
        for e in errors:
            w.writerow(e)
        n = dec = 0
        with mp.Pool(workers) as pool:
            for row in pool.imap_unordered(run, [(j, gmax, tmo) for j in jobs]):
                w.writerow(row); fh.flush(); n += 1; dec += bool(row.get('DECISIVE'))
                if row.get('DECISIVE'):
                    print(time.strftime('%H:%M'), 'DECISIVE', row, flush=True)
                if n % 20 == 0:
                    print(time.strftime('%H:%M'), f'{n}/{len(jobs)} rows; {dec} decisive', flush=True)
    print(time.strftime('%H:%M'), f'girth pass done: {n} rows, {dec} decisive', flush=True)
