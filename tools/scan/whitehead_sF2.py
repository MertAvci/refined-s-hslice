"""s over F2 and F3 for the 50 refined Whitehead doubles with s = 0 (30 Nov 2026, user's go; the last open item of the
AI review, S3). Reads the diagrams saved by whitehead_window_plats.py (runs/whitehead_window_plats/<label>_t<t>.txt),
runs KnotJob -s0 -s2 -s3 on all of them in one file, and writes tools/scan/whitehead_sF2.csv. Where s_F2 = 2 the pair
must be (x, 2) by s~c <= s_Z <= s_F2 [DLS], so only the first entry is tested; where s_F2 = 0 both exclusions of
Theorem A are tested."""
import csv, os, re, sys
from collections import Counter
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.expanduser('~/spc4-lab/tools/links'))
from link_explore2 import kj_values

SRC = os.path.expanduser('~/spc4-lab/runs/whitehead_window_plats')
RUN = os.path.expanduser('~/spc4-lab/runs/whitehead_sF2'); os.makedirs(RUN, exist_ok=True)
rows = [r for r in csv.DictReader(open(os.path.join(HERE, 'whitehead_window_plats.csv'))) if r.get('refined') == 'True' and r.get('s') == '0']
lines = []
for r in rows:
    r['tag'] = 'WD_' + re.sub(r'[^A-Za-z0-9]', '_', r['companion']) + f"_t{r['t']}".replace('-', 'm')
    pd = open(f"{SRC}/{re.sub(r'[^A-Za-z0-9]', '_', r['companion'])}_t{r['t']}.txt").read().strip()
    lines.append(r['tag'] + pd[pd.index(' = '):])
open(f'{RUN}/doubles.txt', 'w').write('\n'.join(lines) + '\n')
V = kj_values(RUN, 'doubles.txt', {r['tag'] for r in rows})
out = []
for r in rows:
    v = V.get(r['tag'], {})
    out.append(dict(companion=r['companion'], t=r['t'], crossings=r['crossings'], pair=r['pair'], s=v.get(0), sF2=v.get(2), sF3=v.get(3)))
with open(os.path.join(HERE, 'whitehead_sF2.csv'), 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
print('s over Q agrees with the stored s:', all(str(o['s']) == '0' for o in out))
print('s over F2:', dict(Counter(o['sF2'] for o in out)), '| s over F3:', dict(Counter(o['sF3'] for o in out)))
