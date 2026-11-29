"""Validation 1: integral Khovanov homology against KnotJob.

For every diagram we compare
  * unreduced even Khovanov cohomology over Z (KnotJob -kb0, 'unreduced'),
  * reduced even Khovanov cohomology over Z (KnotJob -kb0, 'reduced'); we
    compute it for a basepoint on every component and record which agree,
  * reduced odd Khovanov cohomology over Z (KnotJob -ko0); ours for a basepoint
    on every component (it must not depend on the component),
and record KnotJob's s-invariant over Q (-s0) for the sanity checks.
Diagrams: the 28 inputs, SnapPy knots (all <= 10 crossings and the 12-crossing
knots of the validation list), and SnapPy links.
Usage: validate_homology.py [nproc]
"""
import sys
import os
import re
import json
import time
import subprocess
import tempfile
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
JAVA = '/opt/homebrew/opt/openjdk@25/bin/java'
KJ = os.path.expanduser('~/spc4-lab/tools/KnotJob/KnotJob.jar')


def snappy_diagram(name):
    import snappy
    L = snappy.Link(name)
    pd = [tuple(x) for x in L.PD_code()]
    comps = []
    start = 0
    for comp in L.link_components:
        comps.append(list(range(start, start + len(comp))))
        start += len(comp)
    return pd, comps


def run_knotjob(items):
    """items: list of (name, pd).  Returns name -> parsed dict."""
    with tempfile.TemporaryDirectory() as td:
        f = os.path.join(td, 'batch.txt')
        with open(f, 'w') as fh:
            for name, pd in items:
                fh.write('%s = PD[%s]\n' % (name, ','.join('X[%d,%d,%d,%d]' % tuple(x) for x in pd)))
        out = subprocess.run([JAVA, '-jar', KJ, f, '-s0', '-kb0', '-ko0', '-nf'],
                             capture_output=True, text=True, cwd=td).stdout
    res = {}
    cur = None
    sect = None
    names = {n for n, _ in items}
    for line in out.splitlines():
        line = line.strip()
        if line in names:
            cur = res.setdefault(line, {})
            sect = None
            continue
        if cur is None or ':' not in line:
            continue
        key, val = [s.strip() for s in line.split(':', 1)]
        if key.startswith('S-Invariant'):
            cur['s0'] = int(val)
        elif key.startswith('Integral unreduced'):
            sect = 'unred'
            cur[sect] = {'free': val, 'tors': {}}
        elif key.startswith('Integral reduced'):
            sect = 'red'
            cur[sect] = {'free': val, 'tors': {}}
        elif key.startswith('Odd integral'):
            sect = 'odd'
            cur[sect] = {'free': val, 'tors': {}}
        elif key.startswith('Torsion of order'):
            m = int(re.findall(r'\d+', key)[0])
            cur[sect]['tors'][m] = val
    return res


def ours(args):
    name, pd, comps = args
    from exlink.diagram import Diagram
    from exlink.complexes import Cube, build_complex, edge_assignment
    from exlink.homology import cohomology, format_poly
    t0 = time.time()
    D = Diagram(pd, comps)
    cube = Cube(D)
    eps, ft, counts = edge_assignment(cube, 'X')

    def poly(C):
        f, t = format_poly(cohomology(C))
        return ({'%d,%d' % k: v for k, v in f.items()},
                {str(m): {'%d,%d' % k: v for k, v in d.items()} for m, d in t.items()})
    out = {'name': name, 'components': len(D.components)}
    out['unred'] = poly(build_complex(D, 'even', reduced=False, deformed=False, cube=cube))
    out['red'] = []
    out['odd'] = []
    for ci, comp in enumerate(D.components):
        base = comp[0]
        out['red'].append(poly(build_complex(D, 'even', reduced=True, base=base,
                                             deformed=False, cube=cube)))
        out['odd'].append(poly(build_complex(D, 'odd', reduced=True, base=base,
                                             eps=eps, cube=cube)))
    out['time'] = time.time() - t0
    return out


def primary(poly):
    """Normalise (free, {order: {bideg: mult}}) to primary torsion components."""
    free, tors = poly
    out = {}
    for m, d in tors.items():
        m = int(m)
        f = 2
        parts = []
        while m > 1:
            if m % f == 0:
                pp = 1
                while m % f == 0:
                    m //= f
                    pp *= f
                parts.append(pp)
            f += 1
        for pp in parts:
            for k, v in d.items():
                out.setdefault(str(pp), {})
                out[str(pp)][k] = out[str(pp)].get(k, 0) + v
    return (free, out)


def kj_to_poly(sec):
    from exlink.homology import parse_knotjob_poly
    free = {'%d,%d' % k: v for k, v in parse_knotjob_poly(sec['free']).items()}
    tors = {str(m): {'%d,%d' % k: v for k, v in parse_knotjob_poly(p).items()}
            for m, p in sec['tors'].items()}
    return free, tors


def main():
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    from exlink.diagram import parse_input_line
    items = []
    for line in open(os.path.join(HERE, 'inputs_links.txt')):
        if line.strip():
            name, pd, comps, base = parse_input_line(line)
            items.append((name, pd, comps))
    import snappy
    knots = []
    for n in range(3, 11):
        for K in snappy.HTLinkExteriors(knots_vs_links='knots', crossings=n):
            knots.append(K.name())
    extra = ['K11n12', 'K11n19', 'K11n24', 'K11n38', 'K11n70', 'K12n118', 'K12n119',
             'K12n120', 'K12n200', 'K12n258']
    links = ['L2a1', 'L4a1', 'L5a1', 'L6a1', 'L6a2', 'L6a3', 'L6a4', 'L6a5', 'L6n1',
             'L7a1', 'L7a5', 'L7a7', 'L7n1', 'L7n2', 'L8a14', 'L8n3', 'L8n4', 'L8n6',
             'L9n9', 'L9n15', 'L9n18', 'L10n32', 'L10n36', 'L10n93', 'L10n107',
             'L11n247', 'L11n358']
    for nm in knots + extra + links:
        pd, comps = snappy_diagram(nm)
        items.append((nm, pd, comps))
    kj = run_knotjob([(n, pd) for n, pd, _ in items])
    t0 = time.time()
    with Pool(nproc) as pool:
        mine = {r['name']: r for r in pool.imap_unordered(ours, items)}
    report = []
    stats = {'diagrams': 0, 'unred_agree': 0, 'red_agree_some_component': 0,
             'red_agree_first_component': 0, 'odd_agree_all_components': 0,
             'knots': 0, 'links': 0}
    for name, pd, comps in items:
        k = kj.get(name)
        m = mine[name]
        rec = {'name': name, 'components': m['components'], 's0_knotjob': k.get('s0')}
        stats['diagrams'] += 1
        stats['links' if m['components'] > 1 else 'knots'] += 1
        u = kj_to_poly(k['unred'])
        rec['unred_agree'] = (primary(m['unred']) == primary(u))
        r = kj_to_poly(k['red'])
        rec['red_agree_components'] = [i for i, x in enumerate(m['red']) if primary(x) == primary(r)]
        o = kj_to_poly(k['odd'])
        rec['odd_agree_components'] = [i for i, x in enumerate(m['odd']) if primary(x) == primary(o)]
        stats['unred_agree'] += rec['unred_agree']
        stats['red_agree_some_component'] += bool(rec['red_agree_components'])
        stats['red_agree_first_component'] += (0 in rec['red_agree_components'])
        stats['odd_agree_all_components'] += (len(rec['odd_agree_components']) == m['components'])
        rec['red_differs_between_components'] = len({json.dumps(x, sort_keys=True) for x in m['red']}) > 1
        report.append(rec)
    stats['time_ours_s'] = round(time.time() - t0, 1)
    json.dump({'stats': stats, 'diagrams': report},
              open(os.path.join(HERE, 'validation', 'homology_vs_knotjob.json'), 'w'), indent=1)
    print(json.dumps(stats, indent=1))
    bad = [r for r in report if not (r['unred_agree'] and r['red_agree_components']
                                     and len(r['odd_agree_components']) == r['components'])]
    print('problems:', json.dumps(bad, indent=1))


if __name__ == '__main__':
    main()
