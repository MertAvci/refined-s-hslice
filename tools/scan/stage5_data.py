"""Input data for stage 5 of the independent program, 28 Nov 2026. Writes OUTDIR/data/links_stage5.txt (same line
format as stage 4) and the private key OUTDIR/../stage5_key.json (never sent).
Lines (base on the knot unless stated):
  K+TL4_a, K+TL4_b            for the 362 refined knots and the 100 controls of stage 4
  K+TL4_a#t                   base on the torus-link piece, 30 refined knots <= 12 crossings
  K+TL2_a+TL2_a, K+TL2_a+TL4_a, K+TL2_b+TL2_a   for the same 462 knots (three pieces)
  K+TL2_a+TL2_a, K+TL2_b+TL2_a for all knots <= 8 crossings and K9n4 (small: room for the explicit cube)
The torus-link diagrams are rebuilt exactly as in stage4_data.py and checked against the stage-4 lines.
Usage: stage5_data.py OUTDIR"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stage4_data import braid_closure, reverse, mirror, knot, disjoint, validate, fmt

S4 = os.path.expanduser('~/spc4-lab/independent')


def torus():
    full = lambda n: [i for _ in range(n) for i in range(1, n)]
    T = {}
    for nm, n, rev in (('TL2', 2, [1]), ('TL4', 4, [0, 1])):
        cr, comps = braid_closure(full(n), n)
        cr, comps = reverse(cr, comps, rev)
        T[nm + '_a'] = (cr, comps); T[nm + '_b'] = mirror(cr, comps)
    old = {l.split('=')[0].strip(): l.strip() for l in open(f'{S4}/stage4_package/data/links_stage4.txt') if '=' in l}
    for nm, (cr, comps) in T.items():                          # identical to the diagrams of stage 4
        assert fmt(f'{nm}#0', cr, comps, comps[0][0]) == old[f'{nm}#0'], nm
    return T


def main():
    out = sys.argv[1]; os.makedirs(f'{out}/data', exist_ok=True)
    key4 = json.load(open(f'{S4}/stage4_key.json'))
    refined, ctrl = key4['refined_knots'], key4['controls']
    T = torus(); L_out = []

    def add(name, pieces, base_piece=0):
        cr, comps = knot(pieces[0]) if isinstance(pieces[0], str) else pieces[0]
        offs = [0]
        for p in pieces[1:]:
            offs.append(len(comps)); cr, comps = disjoint((cr, comps), T[p])
        validate(cr, comps)
        L_out.append(fmt(name, cr, comps, comps[offs[base_piece]][0]))

    for k in refined + ctrl:
        for h in ('TL4_a', 'TL4_b'):
            add(f'{k}+{h}', [k, h])
    import csv
    P = {r['knot']: r for r in csv.DictReader(open(os.path.join(os.path.dirname(__file__), 'thm9_small_pairs.csv')))}
    for k in [x for x in refined if int(P[x]['crossings']) <= 12][:30]:
        add(f'{k}+TL4_a#t', [k, 'TL4_a'], base_piece=1)
    for k in refined + ctrl:
        for a, b in (('TL2_a', 'TL2_a'), ('TL2_a', 'TL4_a'), ('TL2_b', 'TL2_a')):
            add(f'{k}+{a}+{b}', [k, a, b])
    small = sorted((k for k, r in P.items() if int(r['crossings']) <= 8), key=lambda k: (int(P[k]['crossings']), k)) + ['K9n4']
    for k in small:
        for a, b in (('TL2_a', 'TL2_a'), ('TL2_b', 'TL2_a')):
            add(f'{k}+{a}+{b}#small', [k, a, b])
    open(f'{out}/data/links_stage5.txt', 'w').write('\n'.join(L_out) + '\n')
    key = {'refined_knots': refined, 'controls': ctrl, 'small': small,
           'note': 'TL2_a = T(2,2)_{1,1} (proof T, p=1), TL4_a = T(4,4)_{2,2} (proof T, p=2); _b = mirrors; '
                   'diagrams identical to stage 4'}
    json.dump(key, open(f'{out}/../stage5_key.json', 'w'), indent=1)
    cr = [l.count('X[') for l in L_out]
    print(len(L_out), 'lines; crossings', min(cr), 'to', max(cr), '; three-piece lines:', sum(l.split('=')[0].count('+') == 2 for l in L_out))


if __name__ == '__main__':
    main()
