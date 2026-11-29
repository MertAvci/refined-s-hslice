"""Exotic #^n CP^2 funnel, stage 1 (28 Nov 2026): candidate pairs from Dunfield-Gong's friend data.
A pair (K = base_knot, K' = friend) is a candidate on side CP2 when s_2 or s_3 of K' is -2 (K' not H-slice in any
#^n CP^2 by MMSW, KnotJob = MMSW sign convention), on side CP2bar when it is +2. Refined-only friends (s_2 = s_3 = 0,
a nonzero DLS vector) are listed separately with their vectors; their side needs DLS's vector convention.
Base knots known slice are skipped (their friends are all slice in the data).
Input: data/dg_dataverse/.../zero_friends.csv.bz2 and more_zero_friends.csv.bz2. Output: tools/zf/candidates.csv"""
import bz2, csv, os, sys, collections
csv.field_size_limit(sys.maxsize)
D = os.path.expanduser('~/spc4-lab/data/dg_dataverse/plausibly_slice_V1/data')
out = []
for fn in ('zero_friends.csv.bz2', 'more_zero_friends.csv.bz2'):
    with bz2.open(f'{D}/{fn}', 'rt') as f:
        for i, x in enumerate(csv.DictReader(f)):
            if x.get('base_slice') == '1':
                continue
            s = {c: x.get(c, '') for c in ('s_2', 's_3')}
            vals = {float(v) for v in s.values() if v not in ('', None)}
            vec = {c: x.get(c, '') for c in ('Sq1_odd', 'bls_odd', 'Sq1_sum') if x.get(c, '') not in ('', '(0,0,0,0)')}
            if any(v < 0 for v in vals):
                side = 'CP2'
            elif any(v > 0 for v in vals):
                side = 'CP2bar'
            elif vec:
                side = 'refined'
            else:
                continue
            if any(v < 0 for v in vals) and any(v > 0 for v in vals):
                side = 'BOTH?'
            out.append(dict(file=fn.split('.')[0], row=i, base_knot=x['base_knot'], base_slice=x['base_slice'],
                            friend_slice=x.get('slice', ''), s_2=s['s_2'], s_3=s['s_3'], vectors=str(vec), side=side,
                            num_cross=int(float(x['num_cross'])) if x.get('num_cross') else '', PD_code=x['PD_code']))
with open(os.path.expanduser('~/spc4-lab/tools/zf/candidates.csv'), 'w', newline='') as f:
    w = csv.DictWriter(f, list(out[0])); w.writeheader(); w.writerows(out)
print(len(out), 'candidate friends;', collections.Counter(o['side'] for o in out))
print('by file:', collections.Counter(o['file'] for o in out))
bs = collections.Counter((o['base_knot'], o['side']) for o in out)
print('distinct (base knot, side):', len(bs), '| distinct base knots:', len({b for b, _ in bs}))
print('base knots with both sides among friends:', sum(1 for b in {b for b, _ in bs} if (b, 'CP2') in bs and (b, 'CP2bar') in bs))
print('base crossing counts:', sorted(collections.Counter(int(b[1:3]) if b.startswith('K') else int(b[:2]) for b, _ in bs).items()))
