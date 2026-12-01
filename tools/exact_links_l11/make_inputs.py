"""Inputs for the exact check of the 11-crossing links (1 Dec 2026, for the paper's link section): the oriented links where the refined bound beats
every classical bound we compared (tools/links/link_explore2_2_11.csv). For each: the diagram exactly as given to
khi (base = first edge of component 0) and its mirror (stage4_data.mirror, as for KnotJob's s of the mirror); the
bound comes from s~c of the mirror. The program (exlink, run_inputs.py, check_link_cert.py) is an unchanged copy of
tools/exact_links. Writes inputs_links.txt next to this file and checks the L lines against khi's input file."""
import csv, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.expanduser('~/spc4-lab/tools/links'))
sys.path.insert(0, os.path.expanduser('~/spc4-lab/tools/scan'))
import snappy
from link_explore import to_cr
from stage4_data import reverse, mirror, validate, fmt

rows = [r for r in csv.DictReader(open(os.path.expanduser('~/spc4-lab/tools/links/link_explore2_2_11.csv')))
        if r.get('gain_B4_vs_all') == 'True' or r.get('gain_CP2bar_vs_all') == 'True']
based = {l.split(' = ')[0]: l.strip() for l in open(os.path.expanduser('~/spc4-lab/runs/link_explore2_2_11/based.txt'))}
out = []
for r in rows:
    o = r['oriented']
    name, suf = o.rsplit('_o', 1)
    flip = [int(ch) for ch in suf]
    cr, comps = to_cr(snappy.Link(name)); validate(cr, comps)
    cr2, comps2 = reverse(cr, comps, flip) if flip else (cr, comps)
    validate(cr2, comps2)
    line = fmt(o, cr2, comps2, comps2[0][0])
    assert line == based[o], f'{o}: diagram differs from the khi input'
    crm, compsm = mirror(cr2, comps2); validate(crm, compsm)
    out += [line, fmt('M_' + o, crm, compsm, compsm[0][0])]
    print(o, 'crossings', len(cr2), 'components', len(comps2))
open(os.path.join(HERE, 'inputs_links.txt'), 'w').write('\n'.join(out) + '\n')
print(len(out), 'inputs written; L lines identical to the khi inputs')
