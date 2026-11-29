"""s over F2, F3 and Q (KnotJob -s2 -s3 -s0) for the 149 knots of thm9_every_n.csv (review item M5, 28 Nov 2026).
A knot is 'classical' if Ren's s_F >= 0 obstruction (every field) already gives the same side as our refined one:
side CP2 needs min s_F < 0, side CP2bar needs max s_F > 0. Output: thm9_every_n_sF.csv."""
import csv, os, re, subprocess
from concurrent.futures import ThreadPoolExecutor
import snappy
HERE = os.path.dirname(os.path.abspath(__file__))
RUN = os.path.expanduser('~/spc4-lab/runs/sF_149'); os.makedirs(RUN, exist_ok=True)
JAVA = '/opt/homebrew/opt/openjdk@25/bin/java'
KJ = os.path.expanduser('~/spc4-lab/tools/KnotJob/KnotJob.jar')

def write_pd(name):                     # SnapPy's knot database is single-threaded: write all files first
    pd = snappy.Link(name).PD_code()
    open(f'{RUN}/{name}.txt', 'w').write(f'{name} = PD[' + ','.join('X[%d,%d,%d,%d]' % tuple(c) for c in pd) + ']\n')

def run(row):
    name = row['knot']; f = f'{name}.txt'
    try:
        p = subprocess.run([JAVA, '-Xmx2g', '-jar', KJ, f, '-s0', '-s2', '-s3', '-nf'], cwd=RUN,
                           capture_output=True, text=True, timeout=600)
        out = p.stdout + p.stderr
        s = {k: (int(m.group(1)) if (m := re.search(rf'S-Invariant mod {k}\s*:\s*(-?\d+)', out)) else None)
             for k in (0, 2, 3)}
    except subprocess.TimeoutExpired:
        s = {0: None, 2: None, 3: None}
    vals = [v for v in s.values() if v is not None]
    classical = (min(vals) < 0) if row['side'] == 'CP2' else (max(vals) > 0)
    return dict(knot=name, side=row['side'], sQ=s[0], sF2=s[2], sF3=s[3], classical=classical)

rows = list(csv.DictReader(open(f'{HERE}/thm9_every_n.csv')))
for r in rows:
    write_pd(r['knot'])
with ThreadPoolExecutor(2) as ex:
    res = list(ex.map(run, rows))
with open(f'{HERE}/thm9_every_n_sF.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(res[0])); w.writeheader(); w.writerows(res)
print(len(res), 'knots;', sum(r['classical'] for r in res), 'already obstructed by some s_F;',
      sum(None in (r['sQ'], r['sF2'], r['sF3']) for r in res), 'with a missing value')
