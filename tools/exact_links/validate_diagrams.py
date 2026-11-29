"""Validation 3: diagram independence.

For each test link (the 28 inputs and a few knots) we produce random other
diagrams of the same oriented link with spherogram (backtrack = random
Reidemeister moves that do not decrease the crossing number, followed by a
random level-simplification), keeping crossings <= MAXN.  spherogram rebuilds
with same_components_and_orientations=True; we double-check that the component
order and orientations survived by comparing (a) the linking matrix and (b) the
reduced Khovanov cohomology (over Z) of every single component.  Then sc~ is
computed for a basepoint on EVERY component and compared with the original
diagram.  Usage: validate_diagrams.py [nproc] [trials]
"""
import sys
import os
import json
import random
import time
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
MAXN = int(os.environ.get('EXL_MAXN', '13'))
STEPS = tuple(int(x) for x in os.environ.get('EXL_STEPS', '4,25').split(','))
ONLY = [x for x in os.environ.get('EXL_ONLY', '').split(',') if x]
OUT = os.environ.get('EXL_OUT', 'diagram_independence.json')


def comps_from_spherogram(L):
    comps = []
    start = 0
    for comp in L.link_components:
        comps.append(list(range(start, start + len(comp))))
        start += len(comp)
    return comps


def linking_matrix(D):
    m = len(D.components)
    M = [[0] * m for _ in range(m)]
    for x, cr in enumerate(D.pd):
        a, b = D.comp_of[cr[0]], D.comp_of[cr[1]]
        if a != b:
            M[a][b] += D.sign[x]
            M[b][a] += D.sign[x]
    return [[v // 2 for v in row] for row in M]


def component_invariants(D):
    """Reduced Khovanov cohomology over Z of each component (as a knot)."""
    from exlink.diagram import Diagram
    from exlink.complexes import build_complex
    from exlink.homology import cohomology
    out = []
    for ci, comp in enumerate(D.components):
        cs = set(comp)
        keep = [x for x, cr in enumerate(D.pd) if cr[0] in cs and cr[1] in cs]
        if not keep:
            # crossingless component: reduced Kh of the unknot
            out.append([([0, 0], 1, [])])
            continue
        # relabel: drop crossings with other components, merging edges
        nxt = {}
        for j, e in enumerate(comp):
            nxt[e] = comp[(j + 1) % len(comp)]
        # an edge e of comp survives as the start of a segment if its tail is
        # at a kept crossing; follow the component to compute segment labels
        keepset = set(keep)
        tail_x = {}
        for e in comp:
            hx, hs = D.head[e]
            o = D.occ[e]
            tl = o[1] if o[0] == (hx, hs) else o[0]
            tail_x[e] = tl[0]
        rep = {}
        # segments start at edges whose tail crossing is kept (as a self-crossing)
        starts = [e for e in comp if tail_x[e] in keepset]
        for s in starts:
            e = s
            while True:
                rep[e] = s
                if D.head[e][0] in keepset:
                    break
                e = nxt[e]
        pd2 = [tuple(rep[e] for e in D.pd[x]) for x in keep]
        labs = sorted(set(l for c in pd2 for l in c))
        relab = {l: i for i, l in enumerate(labs)}
        pd2 = [tuple(relab[l] for l in c) for c in pd2]
        order = [relab[rep[e]] for e in comp if e in starts]
        try:
            K = Diagram(pd2, [order])
        except Exception as ex:          # e.g. a nugatory over-only piece
            out.append('err:' + str(ex))
            continue
        res = cohomology(build_complex(K, 'even', reduced=True, base=order[0],
                                       deformed=False))
        out.append(sorted((list(k), v[0], v[1]) for k, v in res.items()))
    out = [[(list(a), b, list(c)) for a, b, c in x] if isinstance(x, list) else x for x in out]
    return out


def signature(D):
    """Crossing number and multiset of face sizes (changes under most moves;
    equal for relabelled copies of the same diagram)."""
    other = {}
    for lab, (o1, o2) in D.occ.items():
        other[o1] = o2
        other[o2] = o1
    seen, sizes = set(), []
    for x in range(D.n):
        for s in range(4):
            if (x, s) in seen:
                continue
            k = 0
            d = (x, s)
            while d not in seen:
                seen.add(d)
                k += 1
                y, t = other[d]
                d = (y, (t + 1) % 4)
            sizes.append(k)
    return [D.n, sorted(sizes)]


def sc_all_components(pd, comps):
    from exlink.diagram import Diagram
    from exlink.sc import compute_sc
    D = Diagram(pd, comps)
    vals = []
    for comp in D.components:
        r = compute_sc(D, comp[0], 'X', cert=False)
        vals.append(r['value'])
    return vals


def job(args):
    name, pd, comps, trials, seed = args
    import spherogram
    from exlink.diagram import Diagram
    random.seed(seed)
    D0 = Diagram(pd, comps)
    lk0 = linking_matrix(D0)
    inv0 = component_invariants(D0)
    base_vals = sc_all_components(pd, comps)
    L0 = spherogram.Link([list(x) for x in pd])
    # orientation / component order of spherogram's reading of the PD code
    Ds = Diagram([tuple(x) for x in L0.PD_code()], comps_from_spherogram(L0))
    out = {'name': name, 'n': D0.n, 'values': base_vals, 'trials': []}
    if linking_matrix(Ds) != lk0 or component_invariants(Ds) != inv0:
        out['error'] = 'spherogram reading of the PD changes components'
        return out
    tries = 0
    seen_sigs = []
    while len(out['trials']) < trials and tries < 20 * trials:
        tries += 1
        L = L0.copy()
        # one move at a time, so that every rebuild can follow the components
        for _ in range(random.randint(*STEPS)):
            L.backtrack(steps=1, prob_type_1=0.2, prob_type_2=0.4)
        if len(out['trials']) % 2 == 1:
            L.simplify('level')
        pd2 = [tuple(x) for x in L.PD_code()]
        if len(pd2) > MAXN or pd2 == [tuple(x) for x in L0.PD_code()]:
            continue
        comps2 = comps_from_spherogram(L)
        if len(comps2) != len(comps):
            continue
        try:
            D2 = Diagram(pd2, comps2)
        except Exception as ex:
            out['trials'].append({'error': str(ex)})
            continue
        if not D2.connected:
            continue
        sig = signature(D2)
        if sig in seen_sigs:
            continue
        seen_sigs.append(sig)
        rec = {'n': D2.n, 'pd': pd2, 'components': comps2,
               'different_from_original': sig != signature(D0)}
        rec['lk_ok'] = linking_matrix(D2) == lk0
        rec['comp_inv_ok'] = component_invariants(D2) == inv0
        t0 = time.time()
        rec['values'] = sc_all_components(pd2, comps2)
        rec['time'] = time.time() - t0
        rec['agree'] = rec['values'] == base_vals
        out['trials'].append(rec)
    return out


def main():
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    trials = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    from exlink.diagram import parse_input_line
    import snappy
    jobs = []
    seed = 12345
    for line in open(os.path.join(HERE, 'inputs_links.txt')):
        if line.strip():
            name, pd, comps, base = parse_input_line(line)
            if not ONLY or name in ONLY:
                jobs.append((name, pd, comps, trials, seed))
            seed += 1
    for nm in [] if ONLY else ['K9n4', 'K10n13', 'K11n12', 'L6a4', 'L7n1', 'L8n4']:
        L = snappy.Link(nm)
        pd = [tuple(x) for x in L.PD_code()]
        jobs.append((nm, pd, comps_from_spherogram(L), trials, seed))
        seed += 1
    results = []
    with Pool(nproc) as pool:
        for r in pool.imap_unordered(job, jobs):
            results.append(r)
            print(r['name'], r['values'], [(t.get('n'), t.get('different_from_original'), t.get('values'), t.get('lk_ok'),
                                             t.get('comp_inv_ok')) for t in r['trials']],
                  r.get('error', ''), flush=True)
    results.sort(key=lambda r: r['name'])
    ntr = sum(len(r['trials']) for r in results)
    nag = sum(1 for r in results for t in r['trials'] if t.get('agree'))
    nchk = sum(1 for r in results for t in r['trials'] if t.get('lk_ok') and t.get('comp_inv_ok'))
    ndiff = sum(1 for r in results for t in r['trials'] if t.get('different_from_original'))
    summary = {'links': len(results), 'diagrams': ntr, 'agree_all_components': nag,
               'combinatorially_different_from_original': ndiff,
               'component_identity_confirmed': nchk,
               'errors': [r['name'] for r in results if 'error' in r]}
    json.dump({'summary': summary, 'results': results},
              open(os.path.join(HERE, 'validation', OUT), 'w'), indent=1)
    print(json.dumps(summary, indent=1))


if __name__ == '__main__':
    main()
