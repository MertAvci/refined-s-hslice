"""The four 14-crossing orientations left open by unlink_l14.py (2 Dec 2026): search with up to 5 operations on SnapPy's
diagram (a 5-component link needs at least 5 to reach genus 1), then alternative diagrams with up to 4. Updates
unlink_l14.csv and unlink_l14.json. Same construction, genus count and orientation check as unlink_l14.py."""
import csv, json, os, random, sys, zlib
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.expanduser('~/spc4-lab/tools/scan'))
import snappy
from link_explore import to_cr
from stage4_data import reverse, validate
from unlink_upper2 import search_cr
from unlink_l14 import oriented_invariants

rows = list(csv.DictReader(open(os.path.join(HERE, 'unlink_l14.csv'))))
alts = json.load(open(os.path.join(HERE, 'unlink_l14.json')))
for r in rows:
    if r['status'] == 'SETTLED':
        continue
    o, low = r['oriented'], int(r['lower'])
    best = int(r['upper']) if r['upper'] not in ('', 'None') else None
    name, suf = o.rsplit('_o', 1); flip = [int(ch) for ch in suf]
    cr, comps = to_cr(snappy.Link(name))
    if flip:
        cr, comps = reverse(cr, comps, flip)
    validate(cr, comps)
    b, ops = search_cr(cr, comps, 5, best, pure=True, name=o)
    if ops:
        best = b; r['surface'] = 'SnapPy diagram, ops ' + ' '.join(f"{i}{'s' if t == 1 else 'b'}" for i, t in sorted(ops.items()))
    print(o, 'up to 5 operations on SnapPy diagram: genus', best, flush=True)
    if best is None or best > low:
        inv0 = oriented_invariants(cr); random.seed(zlib.crc32(o.encode()) + 1)
        for trial in range(60):
            L = snappy.Link([tuple(x[:4]) for x in cr]); L.backtrack(steps=random.randint(4, 10)); L.simplify('basic')
            if len(L.crossings) > 16:
                continue
            cr2, comps2 = to_cr(L); validate(cr2, comps2)
            b2, ops2 = search_cr(cr2, comps2, 4 if len(comps2) < 5 else 5, best, pure=True, name=o)
            if ops2 and oriented_invariants(cr2) == inv0:
                best = b2; opstr = ' '.join(f"{i}{'s' if t == 1 else 'b'}" for i, t in sorted(ops2.items()))
                r['surface'] = f'alternative diagram, ops {opstr}'
                alts[o] = dict(trial=trial, pd=[list(x[:4]) for x in cr2], components=comps2, genus=best, ops=opstr)
                print('   alternative diagram', trial, len(cr2), 'crossings: genus', best, flush=True)
                if best <= low:
                    break
    r['upper'] = best
    r['status'] = 'OPEN' if best is None or best > low else 'CONTRADICTION' if best < low else 'SETTLED'
    print(o, '->', r['status'], flush=True)
with open(os.path.join(HERE, 'unlink_l14.csv'), 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
json.dump(alts, open(os.path.join(HERE, 'unlink_l14.json'), 'w'), indent=1)
