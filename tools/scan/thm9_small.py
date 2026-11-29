"""Theorem 9 test on all prime knots up to MAXC crossings (review v3, §5.4.1).

Phase 1: KnotJob (original jar) gives s over Q and the pair (s~c(K), -s~c(mK)) for every knot of the Hoste-Thistlethwaite
table (SnapPy's diagrams), in batches, WORKERS at a time.  Resumable: thm9_small_pairs.csv.
Phase 2: for every knot with a non-constant pair, every crossing of the table diagram is changed and the result tested for
the unknot (certificates: the diagram simplifies to 0 crossings, or the knot group is Z).  Crossing signs by the
KnotTheory rule (X[a,b,c,d] positive iff b = d + 1), checked against spherogram's writhe.
Theorem 9: a positive unknotting crossing makes K H-slice in CP^2, so the first entry must be >= 0; a negative one makes
K H-slice in CP^2-bar, so the second entry must be <= 0 (mirror statement).  A test is sharp when s = 0.
Also: number of knots with a non-constant pair per crossing number, to compare with DLS's table (9:1 10:2 11:10 12:50
13:297).
Usage: thm9_small.py MAXC [WORKERS=3]"""
import csv, os, re, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor, as_completed
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import snappy, spherogram
from cc_scan import consecutive_pd

KJ = os.path.expanduser('~/spc4-lab/tools/KnotJob/KnotJob.jar')
JAVA = '/opt/homebrew/opt/openjdk@23/bin/java'
HERE = os.path.dirname(os.path.abspath(__file__))
PAIRS, TEST = f'{HERE}/thm9_small_pairs.csv', f'{HERE}/thm9_small_test.csv'
WORK = '~/spc4-lab/scratch/thm9test/small_batches'
DLS = {9: 1, 10: 2, 11: 10, 12: 50, 13: 297, 14: 1797, 15: 11819, 16: 77929}
S_PAT = re.compile(r'S-Invariant mod 0\s*:\s*(-?\d+)')
P_PAT = re.compile(r'Complete reduced LS-Invariant\s*:\s*\((-?\d+),\s*(-?\d+)\)')


def batch(job):
    k, items = job
    path = os.path.join(WORK, f'b{k}.txt')
    with open(path, 'w') as f:
        for name, pd in items:
            f.write(f"{name} = PD[{','.join(f'X[{a},{b},{c},{d}]' for a, b, c, d in pd)}]\n")
    p = subprocess.run([JAVA, '-Xmx1500m', '-jar', KJ, f'b{k}.txt', '-s0', '-scr', '-nf'], cwd=WORK,
                       capture_output=True, text=True, timeout=3600)
    names = {n for n, _ in items}
    res, cur = {}, None
    for line in p.stdout.splitlines():
        line = line.strip()
        if line in names:
            cur = line; res[cur] = ['', '', '']
        elif cur and (m := S_PAT.search(line)):
            res[cur][0] = m.group(1)
        elif cur and (m := P_PAT.search(line)):
            res[cur][1:] = [m.group(1), m.group(2)]
    return [(n, len(pd), *res.get(n, ['', '', ''])) for n, pd in items]


def unknot_certificate(pd):
    L = spherogram.Link(pd)
    L.simplify('global')
    if len(L.crossings) == 0:
        return 'simplifies to 0 crossings'
    G = L.exterior().fundamental_group()
    if G.num_generators() == 1 and len(G.relators()) == 0:
        return 'knot group Z'
    return None


def phase2(name):
    L = snappy.Link(name)
    pd, n2 = consecutive_pd(L)
    pos = [(b - d) % n2 == 1 for a, b, c, d in pd]
    writhe = sum(1 if q else -1 for q in pos)
    assert writhe == sum(x.sign for x in spherogram.Link(pd).crossings)
    found = []
    for i, (a, b, c, d) in enumerate(pd):
        new = pd[:i] + [(d, a, b, c) if pos[i] else (b, c, d, a)] + pd[i + 1:]
        cert = unknot_certificate(new)
        if cert:
            found.append(('+' if pos[i] else '-', i, cert))
    return name, ''.join('+' if q else '-' for q in pos), found


def main():
    maxc = int(sys.argv[1]); workers = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    os.makedirs(WORK, exist_ok=True)
    t0 = time.time()
    done = {r['knot']: r for r in csv.DictReader(open(PAIRS))} if os.path.exists(PAIRS) else {}
    todo = []
    for n in range(3, maxc + 1):
        for M in snappy.HTLinkExteriors(knots_vs_links='knots', crossings=n):
            name = M.name()
            if name not in done:
                try:
                    todo.append((name, consecutive_pd(snappy.Link(name))[0]))
                except AssertionError:
                    print('   skipped (labels not consecutive):', name, flush=True)
    print(time.strftime('%H:%M:%S'), f'phase 1: {len(done)} done, {len(todo)} to run', flush=True)
    jobs = [(k, todo[i:i + 100]) for k, i in enumerate(range(0, len(todo), 100))]
    with open(PAIRS, 'a', newline='') as fh, ThreadPoolExecutor(workers) as ex:
        w = csv.writer(fh)
        if not done:
            w.writerow(['knot', 'crossings', 's_Q', 'sc_K', 'minus_sc_mK'])
        for m, fut in enumerate(as_completed([ex.submit(batch, j) for j in jobs]), 1):
            for row in fut.result():
                w.writerow(row); done[row[0]] = dict(zip(['knot', 'crossings', 's_Q', 'sc_K', 'minus_sc_mK'], map(str, row)))
            fh.flush()
            if m % 20 == 0:
                print(time.strftime('%H:%M:%S'), f'{m}/{len(jobs)} batches', flush=True)
    rows = [r for r in done.values() if int(r['crossings']) <= maxc]
    missing = [r['knot'] for r in rows if r['sc_K'] == '']
    nonconst = [r for r in rows if r['sc_K'] != '' and r['sc_K'] != r['minus_sc_mK']]
    print(time.strftime('%H:%M:%S'), f'phase 1 done: {len(rows)} knots, {len(missing)} without a pair '
          f'{missing[:5]}, {len(nonconst)} with a non-constant pair', flush=True)
    for n in range(9, maxc + 1):
        c = sum(1 for r in nonconst if int(r['crossings']) == n)
        print(f'   {n} crossings: {c} non-constant (DLS table: {DLS.get(n, "?")})', flush=True)
    out = []
    if True:  # sequential: the SnapPy kernel is not known to be thread-safe
        for name, signs, found in map(phase2, [r['knot'] for r in nonconst]):
            r = done[name]; a, b, s = int(r['sc_K']), int(r['minus_sc_mK']), int(r['s_Q'])
            ps = sorted({x[0] for x in found})
            verdict = []
            if '+' in ps:
                verdict.append(f"pos: first {a} >= 0 {'ok' if a >= 0 else 'VIOLATION'}{' (sharp)' if s == 0 else ''}")
            if '-' in ps:
                verdict.append(f"neg: second {b} <= 0 {'ok' if b <= 0 else 'VIOLATION'}{' (sharp)' if s == 0 else ''}")
            out.append([name, r['crossings'], s, a, b, signs, ' '.join(f'{x[0]}{x[1]}' for x in found),
                        '; '.join(verdict) or 'no unknotting crossing in this diagram'])
    out.sort(key=lambda x: (int(x[1]), x[0]))
    with open(TEST, 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['knot', 'crossings', 's_Q', 'sc_K', 'minus_sc_mK', 'signs', 'unknotting_crossings', 'verdict'])
        w.writerows(out)
    tested = [x for x in out if x[7].startswith(('pos', 'neg'))]
    sharp = [x for x in tested if '(sharp)' in x[7]]
    bad = [x for x in tested if 'VIOLATION' in x[7]]
    print(time.strftime('%H:%M:%S'), f'phase 2 done: {len(nonconst)} non-constant knots, {len(tested)} with an '
          f'unknotting crossing, {len(sharp)} sharp tests, {len(bad)} violations', flush=True)
    for x in bad:
        print('   VIOLATION:', x, flush=True)
    print(f'total {round(time.time() - t0)} s', flush=True)


if __name__ == '__main__':
    main()
