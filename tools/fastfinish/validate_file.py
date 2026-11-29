"""Like validate.py, for a KnotJob input file without stored pairs (e.g. KnotJob/Knots/StrGrade.kjb, whose knots have
nontrivial graded s-invariants): KnotJob's printed -scr pairs vs FastFinish exact vs FastFinish auto.

Usage: validate_file.py FILE PORT      results: tools/fastfinish/validate_<FILE name>.log
"""
import os, shutil, subprocess, sys, time
from validate import J, KJ, FF, PAIR, finish

src, port = os.path.abspath(sys.argv[1]), sys.argv[2]
name = os.path.basename(src)
work = f'~/spc4-lab/scratch/valf_{name}'
os.makedirs(work, exist_ok=True)
shutil.copy(src, os.path.join(work, name))
kj = subprocess.Popen([J, f'-agentlib:jdwp=transport=dt_socket,server=y,suspend=y,address=127.0.0.1:{port}', '-Xmx2g',
                       '-jar', KJ, name, '-scr', '-nf'], cwd=work,
                      stdout=open(os.path.join(work, 'run.out'), 'w'), stderr=subprocess.STDOUT)
for attempt in range(20):
    time.sleep(0.5)
    d = subprocess.run([J, f'{FF}/Dump.java', 'break', port, 'd'], cwd=work, capture_output=True, text=True)
    if 'Connection refused' not in d.stderr: break
kj.wait()
out = open(os.path.join(work, 'run.out')).read()
printed = PAIR.findall(out)
n = len(printed)
dumps = [f'd_{i}.txt' for i in range(1, 2 * n + 1)]
res = {mode: finish(work, mode, dumps) for mode in ('exact', 'auto')}
bad = 0
with open(os.path.join(FF, f'validate_{name}.log'), 'w') as log:
    for i in range(n):
        kjp = tuple(map(int, printed[i]))
        got = {m: (res[m][dumps[2 * i]][3], -res[m][dumps[2 * i + 1]][3]) for m in res}
        ok = kjp == got['exact'] == got['auto']
        bad += not ok
        a, b = res['auto'][dumps[2 * i]], res['auto'][dumps[2 * i + 1]]
        log.write(f"{'OK ' if ok else 'BAD'} knot {i + 1} | KnotJob {kjp} | exact {got['exact']} | auto {got['auto']}"
                  f" | graded {a[0]} . {b[0]} | anchors {a[2]}, {b[2]}\n")
    log.write(f'TOTAL {n} knots, {bad} disagreements\n')
print('DONE', n, 'knots,', bad, 'disagreements')
