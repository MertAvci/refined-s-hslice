"""Where does KnotJob spend its time on the twists that timed out in sc_check (20 min cap)? Runs a few of them with
the validation copy KnotJob_dump.jar (in-process copies at every lipSarkize call), samples the computing thread every
30 s (building the complex = CompleteSInvariant.getComplex, final algebra = lipSarkize and below), and runs the 2-adic
fast finish (FastFinish p2) on every copy as soon as it is written.

Usage: twist_test.py [CAP_SECONDS]      log: tools/fastfinish/twist_test.log
"""
import ast, csv, os, re, subprocess, sys, time

J = '/opt/homebrew/opt/openjdk@25/bin/java'
JCMD = '/opt/homebrew/opt/openjdk@25/bin/jcmd'
FF = os.path.expanduser('~/spc4-lab/tools/fastfinish')
KJ = os.path.expanduser('~/spc4-lab/tools/KnotJob/KnotJob.jar')
SCAN = os.path.expanduser('~/spc4-lab/tools/scan')
CP = f'{FF}/build_fast:{FF}/build2:{KJ}'
ROOT = '~/spc4-lab/scratch/twisttest'
CAP = int(sys.argv[1]) if len(sys.argv) > 1 else 1200
PAIR = re.compile(r'Complete reduced LS-Invariant\s*:\s*\((-?\d+),\s*(-?\d+)\)')


def picks():
    t2 = [r for r in csv.DictReader(open(f'{SCAN}/twist2_all_sc_minus2.csv')) if r['verdict'] == 'TIMEOUT']
    t4 = [r for r in csv.DictReader(open(f'{SCAN}/twist4_all_sc_minus2.csv')) if r['verdict'] == 'TIMEOUT']
    return [t2[0], next(r for r in t4 if r['crossings'] == '21'), next(r for r in t4 if r['crossings'] == '23')]


def phase(pid):
    out = subprocess.run([JCMD, str(pid), 'Thread.print'], capture_output=True, text=True).stdout
    for block in out.split('\n\n'):
        if 'CompleteSInvariant.' not in block:
            continue
        frames = re.findall(r'at knotjob\.[\w.$]+\.(\w+)\.(\w+)\(', block)
        names = [f'{c}.{m}' for c, m in frames]
        if any(n.startswith('CompleteSInvariant.getComplex') for n in names): return 'building the complex'
        top = next((n for n in names if not n.startswith(('BigInt', 'BigInteger'))), names[0] if names else '?')
        return 'final algebra (' + top + ')'
    return 'setup or between passes'


def main():
    os.makedirs(ROOT, exist_ok=True)
    log = open(f'{FF}/twist_test.log', 'w')
    def say(s):
        line = time.strftime('%H:%M:%S ') + s
        print(line, flush=True)
        log.write(line + '\n')
        log.flush()
    runs = []
    for r in picks():
        w = os.path.join(ROOT, r['id'].replace('|', '_'))
        os.makedirs(w, exist_ok=True)
        pd = ast.literal_eval(r['PD'])
        with open(os.path.join(w, 'k.txt'), 'w') as f:
            f.write(f"k = PD[{','.join(f'X[{a},{b},{c},{d}]' for a, b, c, d in pd)}]\n")
        p = subprocess.Popen([J, '-Dkj.dump=d', '-Xmx4g', '-jar', f'{FF}/KnotJob_dump.jar', 'k.txt', '-scr', '-nf'],
                             cwd=w, stdout=open(os.path.join(w, 'run.out'), 'w'), stderr=subprocess.STDOUT)
        runs.append({'id': r['id'], 'cr': r['crossings'], 'w': w, 'p': p, 'seen': set(), 'ff': {}})
        say(f"started {r['id']} ({r['crossings']} crossings, earlier: TIMEOUT after {r['seconds']} s)")
    t0 = time.time()
    while time.time() - t0 < CAP and any(x['p'].poll() is None for x in runs):
        time.sleep(30)
        for x in runs:
            for d in sorted(f for f in os.listdir(x['w']) if re.match(r'd_\d+\.txt$', f)):
                path = os.path.join(x['w'], d)
                if d in x['seen']:
                    continue
                with open(path, 'rb') as f:
                    f.seek(max(0, os.path.getsize(path) - 8))
                    if not f.read().strip().endswith(b'END'):
                        continue
                x['seen'].add(d)
                say(f"{x['id']}: copy {d} written after {time.time() - t0:.0f} s "
                    f"({os.path.getsize(path) / 1e6:.1f} MB); starting the fast finish on it")
                x['ff'][d] = (subprocess.Popen([J, '-Xmx3g', '-cp', CP, 'knotjob.homology.oddkhov.unified.sinv.FastFinish',
                                                'p2', d], cwd=x['w'], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                               text=True), time.time())
            if x['p'].poll() is None:
                say(f"{x['id']}: {time.time() - t0:.0f} s, {phase(x['p'].pid)}, copies so far {len(x['seen'])}")
    for x in runs:
        if x['p'].poll() is None:
            x['p'].kill()
            say(f"{x['id']}: stopped at the {CAP} s cap")
        else:
            m = PAIR.findall(open(os.path.join(x['w'], 'run.out')).read())
            say(f"{x['id']}: KnotJob finished, pair {m[-1] if m else None}")
    for x in runs:
        for d, (fp, ts) in sorted(x['ff'].items()):
            try:
                out, _ = fp.communicate(timeout=1800)
            except subprocess.TimeoutExpired:
                fp.kill()
                out = 'fast finish: no result within 30 min'
            res = next((l for l in out.splitlines() if '| p2 |' in l), out.strip()[-300:])
            say(f"{x['id']} {d}: {res.split(' | ', 1)[-1][:230]}")
    say('DONE')


if __name__ == '__main__':
    main()
