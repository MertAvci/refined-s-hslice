"""Inputs for the exact check of the 14-crossing links, 20% sample (2 Dec 2026, user's go): the oriented links where the refined
4-ball genus bound beats every classical bound we compared (tools/links/link_explore2_14_14_s5.csv, gain_B4_vs_all).
The exact program computes s~c only, so it can certify a row when the bound from s~c alone, max(-s~c(L), -s~c(mirror)),
already beats the classical bound; rows that need s~c+ are counted but not certified here (their s~c+ values rest on
khi alone). For each certifiable row: the diagram exactly as given to khi (base = first edge of component 0) and its
mirror (stage4_data.mirror). The program (exlink, run_inputs.py, check_link_cert.py) is an unchanged copy of
tools/exact_links. Writes inputs_links.txt and needed_values.json next to this file."""
import csv, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.expanduser('~/spc4-lab/tools/links'))
sys.path.insert(0, os.path.expanduser('~/spc4-lab/tools/scan'))
import snappy
from link_explore import to_cr
from link_explore2 import gen
from stage4_data import reverse, mirror, validate, fmt

rows = list(csv.DictReader(open(os.path.expanduser('~/spc4-lab/tools/links/link_explore2_14_14_s5.csv'))))
based = {l.split(' = ')[0]: l.strip() for l in open(os.path.expanduser('~/spc4-lab/runs/link_explore2_14_14_s5/based.txt'))}
iv = lambda x: int(x) if x not in ('', 'None') else None
out, needed, c = [], {}, {'B4 new': 0, 'certifiable by s~c alone': 0, 'needs s~c+': 0,
                         'CP2bar side new (needs s~c+)': 0, 'CP2 side new (needs s~c+)': 0}
for r in rows:
    c['CP2bar side new (needs s~c+)'] += r.get('gain_CP2bar_vs_all') == 'True'
    c['CP2 side new (needs s~c+)'] += r.get('gain_CP2_vs_all') == 'True'
    if r.get('gain_B4_vs_all') != 'True':
        continue
    c['B4 new'] += 1
    mu = int(r['mu']); sc, scm = int(r['sc']), int(r['sc_m'])
    cl = max(abs(v) for v in [iv(r[k]) for k in ('s', 's_m', 'sF2', 'sF3', 'sF2_m', 'sF3_m', 'sig_abs')] if v is not None)
    if gen(max(-sc, -scm), mu) <= gen(cl, mu):
        c['needs s~c+'] += 1; continue
    c['certifiable by s~c alone'] += 1
    o = r['oriented']; name, suf = o.rsplit('_o', 1); flip = [int(ch) for ch in suf]
    cr, comps = to_cr(snappy.Link(name)); validate(cr, comps)
    cr2, comps2 = reverse(cr, comps, flip) if flip else (cr, comps); validate(cr2, comps2)
    line = fmt(o, cr2, comps2, comps2[0][0]); assert line == based[o], f'{o}: diagram differs from the khi input'
    crm, compsm = mirror(cr2, comps2); validate(crm, compsm)
    out += [line, fmt('M_' + o, crm, compsm, compsm[0][0])]
    needed[o] = sc; needed['M_' + o] = scm
open(os.path.join(HERE, 'inputs_links.txt'), 'w').write('\n'.join(out) + '\n')
json.dump(needed, open(os.path.join(HERE, 'needed_values.json'), 'w'), indent=1)
print(c); print(len(out), 'inputs written; L lines identical to the khi inputs')
