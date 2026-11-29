"""Robustness checks (no certificates).

(a) Inputs: sc~ with the basepoint on EVERY edge of EVERY component; all edges
    of one component must give the same value (independence of the basepoint
    position within the component).
(b) Validation knots (same list as validate_knots.py): for K and its mirror,
    the type-Y edge assignment, the Viro-flipped diagram, and a second mirror
    convention (crossing change instead of planar reflection) must reproduce
    the type-X value.
(c) Sanity (validation 4): for the inputs and further SnapPy links,
    s - 2 <= sc~(L,k) <= s with s = KnotJob -s0 on the same diagram; also
    records q* (the largest q for condition (i), over Z).
Usage: validate_robustness.py [nproc]
"""
import sys
import os
import csv
import json
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
TABLE = os.path.expanduser('~/spc4-lab/tools/scan/thm9_small_pairs.csv')


def viro_flip(D):
    out = []
    for x, (a, b, c, d) in enumerate(D.pd):
        out.append((d, c, b, a) if D.sign[x] > 0 else (b, a, d, c))
    return out


def crossing_change_mirror(D):
    out = []
    for x, (a, b, c, d) in enumerate(D.pd):
        out.append((d, a, b, c) if D.sign[x] > 0 else (b, c, d, a))
    return out


def job_input(args):
    name, pd, comps, base = args
    from exlink.diagram import Diagram
    from exlink.sc import compute_sc
    D = Diagram(pd, comps, base)
    per = []
    for comp in D.components:
        vals = {}
        for e in comp:
            vals[e] = compute_sc(D, e, 'X', cert=False)['value']
        per.append(vals)
    return {'name': name, 'per_component': [{str(k): v for k, v in d.items()} for d in per],
            'consistent': all(len(set(d.values())) == 1 for d in per),
            'values': [sorted(set(d.values())) for d in per]}


def job_knot(args):
    nm, mir = args
    import snappy
    from exlink.diagram import Diagram
    from exlink.sc import compute_sc
    pd = [tuple(x) for x in snappy.Link(nm).PD_code()]
    D0 = Diagram(pd)
    P = [(a, d, c, b) for (a, b, c, d) in pd] if mir else pd
    D = Diagram(P)
    base = D.components[0][0]
    vX = compute_sc(D, base, 'X', cert=False)['value']
    vY = compute_sc(D, base, 'Y', cert=False)['value']
    Df = Diagram(viro_flip(D))
    vF = compute_sc(Df, Df.components[0][0], 'X', cert=False)['value']
    out = {'knot': nm, 'mirror': mir, 'X': vX, 'Y': vY, 'flip': vF}
    if mir:
        Dm = Diagram(crossing_change_mirror(D0))
        out['mirror2'] = compute_sc(Dm, Dm.components[0][0], 'X', cert=False)['value']
    return out


def job_link_sanity(args):
    name, pd, comps = args
    from exlink.diagram import Diagram
    from exlink.sc import compute_sc
    D = Diagram(pd, comps)
    out = []
    for comp in D.components:
        r = compute_sc(D, comp[0], 'X', cert=False)
        out.append((r['value'], r['qstar']))
    return {'name': name, 'values': out}


def main():
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    from exlink.diagram import parse_input_line
    inputs = []
    for line in open(os.path.join(HERE, 'inputs_links.txt')):
        if line.strip():
            inputs.append(parse_input_line(line))
    rows = list(csv.DictReader(open(TABLE)))
    knots = []
    for r in rows:
        c = int(r['crossings'])
        if c <= 9 or (c <= 12 and (int(r['sc_K']) != int(r['s_Q']) or
                                   int(r['minus_sc_mK']) != int(r['s_Q']))):
            knots.append(r['knot'])
    out = {}
    with Pool(nproc) as pool:
        out['inputs_basepoints'] = sorted(pool.map(job_input, inputs), key=lambda r: r['name'])
        ks = pool.map(job_knot, [(k, m) for k in knots for m in (False, True)])
    bad = [r for r in ks if not (r['X'] == r['Y'] == r['flip'] == r.get('mirror2', r['X']))]
    out['knots'] = {'computations': len(ks), 'consistent': len(ks) - len(bad), 'bad': bad}
    # sanity against KnotJob s0 (from validation/homology_vs_knotjob.json)
    hom = json.load(open(os.path.join(HERE, 'validation', 'homology_vs_knotjob.json')))
    s0 = {r['name']: r['s0_knotjob'] for r in hom['diagrams']}
    res = json.load(open(os.path.join(HERE, 'results.json')))['results']
    sanity = []
    for r in res:
        s = s0[r['name']]
        sanity.append({'name': r['name'], 'value': r['value'], 'qstar': r['qstar'], 's_knotjob': s,
                       'ok': s - 2 <= r['value'] <= s})
    # further SnapPy links: every component
    import snappy
    links = [r['name'] for r in hom['diagrams'] if r['name'].startswith('L')]
    items = []
    for nm in links:
        L = snappy.Link(nm)
        pd = [tuple(x) for x in L.PD_code()]
        comps, st = [], 0
        for comp in L.link_components:
            comps.append(list(range(st, st + len(comp))))
            st += len(comp)
        items.append((nm, pd, comps))
    with Pool(nproc) as pool:
        lres = pool.map(job_link_sanity, items)
    for r in lres:
        s = s0[r['name']]
        for k, (v, qs) in enumerate(r['values']):
            sanity.append({'name': '%s (component %d)' % (r['name'], k), 'value': v,
                           'qstar': qs, 's_knotjob': s, 'ok': s - 2 <= v <= s})
    out['sanity'] = {'checked': len(sanity), 'ok': sum(x['ok'] for x in sanity),
                     'qstar_equals_s': sum(x['qstar'] == x['s_knotjob'] for x in sanity),
                     'rows': sanity}
    json.dump(out, open(os.path.join(HERE, 'validation', 'robustness.json'), 'w'), indent=1)
    print('inputs basepoint-consistent:', sum(r['consistent'] for r in out['inputs_basepoints']),
          '/', len(out['inputs_basepoints']))
    for r in out['inputs_basepoints']:
        print('  ', r['name'], r['values'])
    print('knots:', out['knots']['consistent'], '/', out['knots']['computations'], 'bad:', bad)
    print('sanity:', out['sanity']['ok'], '/', out['sanity']['checked'],
          'q*==s:', out['sanity']['qstar_equals_s'])
    for x in sanity:
        if not x['ok'] or x['qstar'] != x['s_knotjob']:
            print('  ', x)


if __name__ == '__main__':
    main()
