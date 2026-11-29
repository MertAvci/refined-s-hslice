"""Second half of link_explore.py (29 Nov 2026): s of the MIRROR of each oriented link, computed directly with KnotJob
(for links s(mirror L) is not -s(L); e.g. the 2-component unlink has s = -1 for both). Then the CP2-side and the
mirror's B^4 gains, the full sandwich check, and the B^4 bound. Reads link_explore.csv; writes link_explore_full.csv.
Usage: link_explore_mirror.py [MAXC=11]"""
import csv, itertools, os, re, subprocess, sys
from collections import Counter, defaultdict
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.expanduser('~/spc4-lab/tools/scan'))
import snappy
from stage4_data import reverse, mirror, validate
from link_explore import link_names, to_cr, RUN, JAVA, KJ, HERE

maxc = int(sys.argv[1]) if len(sys.argv) > 1 else 11
lines = []
for name, L in link_names(maxc):
    cr, comps = to_cr(L)
    m = len(comps)
    for r in range(m):
        for flip in itertools.combinations(range(1, m), r):
            cr2, comps2 = reverse(cr, comps, list(flip)) if flip else (cr, comps)
            cr3, comps3 = mirror(cr2, comps2)
            validate(cr3, comps3)
            o = 'o' + ''.join(map(str, flip)) if flip else 'o'
            lines.append(f"{name}_{o} = PD[{','.join('X[%d,%d,%d,%d]' % tuple(x[:4]) for x in cr3)}]")
open(f'{RUN}/oriented_mirror.txt', 'w').write('\n'.join(lines) + '\n')
p = subprocess.run([JAVA, '-Xmx4g', '-jar', KJ, 'oriented_mirror.txt', '-s0', '-nf'], cwd=RUN, capture_output=True, text=True)
names = {l.split(' = ')[0] for l in lines}
sm, cur = {}, None
for line in (p.stdout + p.stderr).splitlines():
    line = line.strip()
    if line in names: cur = line
    elif cur and (mm := re.match(r'S-Invariant mod 0\s*:\s*(-?\d+)', line)): sm[cur] = int(mm.group(1))
print(f'mirror s computed for {len(sm)} of {len(names)}')
rows = list(csv.DictReader(open(f'{HERE}/link_explore.csv')))
for r in rows:
    s, t = int(r['s']), sm.get(r['oriented'])
    sc, scp, scm, scpm = (int(r[k]) for k in ('sc', 'scp', 'sc_m', 'scp_m'))
    r['s_m'] = t
    r['sandwich_ok'] = sc <= s <= scp and t is not None and scm <= t <= scpm
    r['gain_CP2'] = scpm - t if t is not None else ''
    r['gain_B4_down_m'] = t - scm if t is not None else ''
    # best B^4 bound on chi(F): classical 1 - max(|s|, |s_m|); refined 1 - max(scp, -sc, scp_m, -sc_m)
    r['chi_bound_classical'] = 1 - max(abs(s), abs(t)) if t is not None else ''
    r['chi_bound_refined'] = 1 - max(scp, -sc, scpm, -scm)
with open(f'{HERE}/link_explore_full.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print('full sandwich (L and mirror) holds on', sum(r['sandwich_ok'] for r in rows), 'of', len(rows))
print('s + s_m distribution (oriented links):', dict(Counter(int(r['s']) + r['s_m'] for r in rows if r['s_m'] is not None)))
for side in ('gain_CP2bar', 'gain_CP2', 'gain_B4_down', 'gain_B4_down_m'):
    print(side, dict(Counter(str(r[side]) for r in rows)))
imp = defaultdict(set)
for r in rows:
    if int(r['gain_CP2bar']) > 0: imp['CP2bar (and B4)'].add(r['link'])
    if r['gain_CP2'] != '' and int(r['gain_CP2']) > 0: imp['CP2 (and B4)'].add(r['link'])
    if r['chi_bound_classical'] != '' and r['chi_bound_refined'] < r['chi_bound_classical']: imp['B4 overall'].add(r['link'])
print({k: len(v) for k, v in imp.items()}, '(distinct links)')
print('B4 improvement examples:', sorted(imp['B4 overall'])[:12])
