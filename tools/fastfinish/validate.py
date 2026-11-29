"""Check FastFinish against KnotJob on knots with known -scr pairs (tools/scan/*.csv).

For each batch: run KnotJob (original jar, -scr) under the debugger, dump the complex at both lipSarkize calls of every
knot (Dump.java break), finish every dump with FastFinish in `exact` and `auto` mode, and compare the pairs with
KnotJob's printed pairs and with the stored CSV pairs.

Usage: validate.py N SEED [BATCH]      results: tools/fastfinish/validate_<SEED>.log
"""
import ast, csv, os, random, re, subprocess, sys, time

J = '/opt/homebrew/opt/openjdk@25/bin/java'
KJ = os.path.expanduser('~/spc4-lab/tools/KnotJob/KnotJob.jar')
FF = os.path.expanduser('~/spc4-lab/tools/fastfinish')
SCAN = os.path.expanduser('~/spc4-lab/tools/scan')
CP = f'{FF}/build:{KJ}'
PAIR = re.compile(r'Complete reduced LS-Invariant\s*:\s*\((-?\d+),\s*(-?\d+)\)')
LINE = re.compile(r'^(\S+) \| (\w+) \| mirror=(\w+) \| graded (.*?) \| s=(-?\d+) anchor=(-?\d+) \| value (-?\d+|null)')
SOURCES = [('twist4_all_sc_minus2.csv', 0.5), ('twist2_all_sc_minus2.csv', 0.25), ('twist4_all_sc_zero.csv', 0.25)]


def sample(n, seed):
    rnd = random.Random(seed)
    out = []
    for fn, share in SOURCES:
        with open(os.path.join(SCAN, fn)) as f:
            rows = [r for r in csv.DictReader(f) if r['sc_K'] not in ('', 'None')]
        out += rnd.sample(rows, min(len(rows), round(n * share)))
    return out


def finish(work, mode, dumps):
    p = subprocess.run([J, '-Xmx2g', '-cp', CP, 'knotjob.homology.oddkhov.unified.sinv.FastFinish', mode, *dumps],
                       cwd=work, capture_output=True, text=True, timeout=7200)
    res = {}
    for l in p.stdout.splitlines():
        m = LINE.match(l)
        if m: res[m.group(1)] = (m.group(4), int(m.group(5)), int(m.group(6)),
                                 None if m.group(7) == 'null' else int(m.group(7)), l)
    if len(res) != len(dumps): raise RuntimeError(f'{mode}: {len(res)} of {len(dumps)} results\n{p.stderr[-2000:]}')
    return res


def batch(work, rows, port, log):
    os.makedirs(work, exist_ok=True)
    with open(os.path.join(work, 't.txt'), 'w') as f:
        for i, r in enumerate(rows):
            pd = ast.literal_eval(r['PD'])
            f.write(f"k{i} = PD[{','.join(f'X[{a},{b},{c},{d}]' for a, b, c, d in pd)}]\n")
    if os.environ.get('VIA_JDI'):   # dumps through the debug port (Dump.java), as for DGm: slow
        kj = subprocess.Popen([J, f'-agentlib:jdwp=transport=dt_socket,server=y,suspend=y,address=127.0.0.1:{port}',
                               '-Xmx2g', '-jar', KJ, 't.txt', '-scr', '-nf'], cwd=work,
                              stdout=open(os.path.join(work, 'run.out'), 'w'), stderr=subprocess.STDOUT)
        for attempt in range(20):
            time.sleep(0.5)
            d = subprocess.run([J, f'{FF}/Dump.java', 'break', str(port), 'd'], cwd=work, capture_output=True,
                               text=True)
            if 'Connection refused' not in d.stderr: break
        kj.wait(timeout=7200)
        if d.returncode != 0: raise RuntimeError('dump failed: ' + d.stderr[-2000:])
    else:   # in-process dumps (DumpWriter, same format) from the validation copy KnotJob_dump.jar: fast
        with open(os.path.join(work, 'run.out'), 'w') as o:
            subprocess.run([J, '-Dkj.dump=d', '-Xmx2g', '-jar', f'{FF}/KnotJob_dump.jar', 't.txt', '-scr', '-nf'],
                           cwd=work, stdout=o, stderr=subprocess.STDOUT, timeout=7200)
    printed = PAIR.findall(open(os.path.join(work, 'run.out')).read())
    if len(printed) != len(rows): raise RuntimeError(f'KnotJob printed {len(printed)} pairs for {len(rows)} knots')
    dumps = [f'd_{i}.txt' for i in range(1, 2 * len(rows) + 1)]
    modes = os.environ.get('MODES', 'exact,auto').split(',')
    res = {mode: finish(work, mode, dumps) for mode in modes}
    bad = 0
    for i, r in enumerate(rows):
        want = (int(r['sc_K']), int(r['minus_sc_mK']))
        kjp = tuple(map(int, printed[i]))
        got = {}
        for mode in modes:
            a, b = res[mode][dumps[2 * i]], res[mode][dumps[2 * i + 1]]
            got[mode] = (a[3], None if b[3] is None else -b[3])
        ok = kjp == want and all(got[m] == want for m in modes)
        bad += not ok
        last = modes[-1]
        a2, b2 = res[last][dumps[2 * i]], res[last][dumps[2 * i + 1]]
        prec = ' ; '.join(x.split(' | 2-adic: ')[1].split(' | ')[0] for x in (a2[4], b2[4]) if ' | 2-adic: ' in x)
        log.write(f"{'OK ' if ok else 'BAD'} {r['id']} | {r['crossings']} cr | stored {want} | KnotJob {kjp} | "
                  + ' | '.join(f'{m} {got[m]}' for m in modes) + f" | graded {a2[0]} . {b2[0]} | {prec}\n")
    log.flush()
    return bad


if __name__ == '__main__':
    n, seed = int(sys.argv[1]), int(sys.argv[2])
    size = int(sys.argv[3]) if len(sys.argv) > 3 else 50
    rows = sample(n, seed)
    root = f'~/spc4-lab/scratch/val{seed}'
    total = 0
    t0 = time.time()
    with open(os.path.join(FF, f'validate_{seed}.log'), 'w') as log:
        for b in range(0, len(rows), size):
            total += batch(f'{root}/b{b // size}', rows[b:b + size], 5101, log)
            print(f'{min(b + size, len(rows))}/{len(rows)} knots, {total} disagreements, {time.time() - t0:.0f} s',
                  flush=True)
        log.write(f'TOTAL {len(rows)} knots, {total} disagreements\n')
    print('DONE', len(rows), 'knots,', total, 'disagreements')
