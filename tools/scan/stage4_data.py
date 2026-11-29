"""Input data for stage 4 of the independent program (links), 27 Nov 2026. Writes, into OUTDIR/data/:
  knots_stage4.txt  all knots up to 12 crossings, plus the 13- and 14-crossing knots where s~c differs from s
                    (the same diagrams as in stage 3)
  links_stage4.txt  based oriented links: torus links T(n,n) with mixed orientations, split unions of knots with
                    Hopf links and with T(3,3)_{2,1}, and split unions of two knots
Link line format:  NAME = PD[X[..],..] ; COMPONENTS[[e,e,..],[..]] ; BASE e
  (KnotAtlas/SnapPy convention: X[a,b,c,d], a the incoming under-edge, then counterclockwise; each component is
  listed as its edge labels in the order of its orientation; the basepoint lies on edge BASE.)
A diagram is kept as crossings (a,b,c,d,oi): the PD tuple plus oi, the incoming over-edge (b or d), so that 2-edge
components (Hopf links) keep their orientation through every operation. Crossing sign: +1 iff oi == d.
Private key (which name is which link; never sent): OUTDIR/../stage4_key.json
Usage: stage4_data.py OUTDIR"""
import csv, json, os, random, sys
from collections import defaultdict
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import snappy
from cc_scan import consecutive_pd

HERE = os.path.dirname(os.path.abspath(__file__))
PAIRS = f'{HERE}/thm9_small_pairs.csv'
IND = os.path.expanduser('~/spc4-lab/independent/delivery_2026-11-27/data')


def braid_closure(word, n):
    """Closure of a braid, strands oriented upward. Positive letter i: the strand at position i crosses over the one at
    position i+1 (a positive crossing)."""
    labels, nxt = list(range(n)), n
    seq, owner, cr = {j: [j] for j in range(n)}, list(range(n)), []
    for g in word:
        i = abs(g) - 1
        a, b = labels[i], labels[i + 1]; na, nb = nxt, nxt + 1; nxt += 2
        if g > 0: cr.append([b, na, nb, a, a])     # under b -> nb (right to left), over a -> na
        else:     cr.append([a, b, na, nb, b])     # under a -> na (left to right), over b -> nb
        sl, sr = owner[i], owner[i + 1]
        seq[sl].append(na); seq[sr].append(nb)
        labels[i], labels[i + 1] = nb, na; owner[i], owner[i + 1] = sr, sl
    ident = {labels[j]: j for j in range(n)}
    rep = lambda e: ident.get(e, e)
    cr = [[rep(e) for e in c] for c in cr]
    nextstrand = {owner[pos]: pos for pos in range(n)}
    comps, seen = [], set()
    for j in range(n):
        if j in seen: continue
        cyc, k = [], j
        while k not in seen:
            seen.add(k); cyc += [rep(e) for e in seq[k][:-1]] if len(seq[k]) > 1 else [seq[k][0]]
            k = nextstrand[k]
        comps.append(cyc)
    return relabel(cr, comps)


def relabel(cr, comps):
    m, k = {}, 0
    for c in comps:
        for e in c: m[e] = k; k += 1
    return [[m[e] for e in x] for x in cr], [[m[e] for e in c] for c in comps]


def reverse(cr, comps, which):
    rev = set()
    for i in which: rev |= set(comps[i])
    out = []
    for (a, b, c, d, oi) in cr:
        if b in rev: oi = d if oi == b else b                     # over strand reversed
        out.append([c, d, a, b, oi] if a in rev else [a, b, c, d, oi])   # under strand reversed: enters at c
    return relabel(out, [list(reversed(c)) if i in which else c for i, c in enumerate(comps)])


def mirror(cr, comps):
    """Switch every crossing; orientations kept. The old over strand becomes the under strand (entering at oi)."""
    out = []
    for (a, b, c, d, oi) in cr:
        out.append([b, c, d, a, a] if oi == b else [d, a, b, c, a])
    return relabel(out, comps)


def knot(name):
    pd, n2 = consecutive_pd(snappy.Link(name))
    cr = [[a, b, c, d, b if (d - b) % n2 == 1 else d] for (a, b, c, d) in pd]
    return cr, [list(range(n2))]


def disjoint(A, B):
    (ca, pa), (cb, pb) = A, B
    k = 1 + max(max(x[:4]) for x in ca)
    return ca + [[e + k for e in x] for x in cb], pa + [[e + k for e in c] for c in pb]


def validate(cr, comps):
    """Every edge in exactly two crossing slots, as the outgoing end of one and the incoming end of the next along its
    component; returns (writhe, linking matrix)."""
    comp_of, nxt = {}, {}
    for i, c in enumerate(comps):
        for t, e in enumerate(c): comp_of[e] = i; nxt[e] = c[(t + 1) % len(c)]
    slots = defaultdict(list)
    for x in cr:
        for e in x[:4]: slots[e].append(x)
    assert all(len(v) == 2 for v in slots.values()) and set(slots) == set(comp_of), 'edge slots'
    sign = lambda x: 1 if x[4] == x[3] else -1
    for (a, b, c, d, oi) in cr:
        assert oi in (b, d)
        oo = d if oi == b else b
        assert nxt[a] == c and nxt[oi] == oo, ('orientation', (a, b, c, d, oi))   # in -> out along the component
    n = len(comps); lk = [[0] * n for _ in range(n)]
    for x in cr:
        i, j = comp_of[x[0]], comp_of[x[1]]
        if i != j: lk[i][j] += sign(x); lk[j][i] += sign(x)
    return sum(map(sign, cr)), [[v // 2 for v in row] for row in lk]


def fmt(name, cr, comps, base):
    return (f"{name} = PD[{','.join('X[%d,%d,%d,%d]' % tuple(x[:4]) for x in cr)}] ; "
            f"COMPONENTS[{','.join('[' + ','.join(map(str, c)) + ']' for c in comps)}] ; BASE {base}")


def main():
    out = sys.argv[1]; os.makedirs(f'{out}/data', exist_ok=True)
    P = {r['knot']: r for r in csv.DictReader(open(PAIRS))}
    refined = sorted((k for k, r in P.items() if int(r['crossings']) <= 14
                      and not (r['sc_K'] == r['s_Q'] == r['minus_sc_mK'])), key=lambda k: (int(P[k]['crossings']), k))
    lines = {}
    for f in ('knots_le12.txt', 'knots_13.txt', 'knots_14_fields.txt'):
        for line in open(f'{IND}/{f}'):
            if '=' in line: lines[line.split('=')[0].strip()] = line.strip()
    refined = [k for k in refined if k in lines]          # only knots of the stage-3 sets (<= 13, and 14_fields)
    kn = [k for k in lines if int(P[k]['crossings']) <= 12] + [k for k in refined if int(P[k]['crossings']) >= 13]
    assert all(k in lines for k in kn)
    open(f'{out}/data/knots_stage4.txt', 'w').write('\n'.join(lines[k] for k in kn) + '\n')
    key = {'refined_knots': refined, 'links': {}}
    T = {}
    full = lambda n: [i for _ in range(n) for i in range(1, n)]
    for nm, n, rev, desc in (('TL2', 2, [1], 'T(2,2)_{1,1}'), ('TL4', 4, [0, 1], 'T(4,4)_{2,2}'),
                             ('TP2', 2, [], 'T(2,2)_{2,0}'), ('TU3', 3, [0], 'T(3,3)_{2,1}')):
        cr, comps = braid_closure(full(n), n)
        if rev: cr, comps = reverse(cr, comps, rev)
        for suf, (c2, p2) in (('_a', (cr, comps)), ('_b', mirror(cr, comps))):
            w, lk = validate(c2, p2); T[nm + suf] = (c2, p2)
            key['links'][nm + suf] = (f"{desc} {'from the positive full twist' if suf == '_a' else '(mirror of _a)'}; "
                                      f"writhe {w}, linking matrix {lk}")
    L_out = []
    for nm, (cr, comps) in T.items():
        for ci, c in enumerate(comps): L_out.append(fmt(f'{nm}#{ci}', cr, comps, c[0]))
    ctrl = random.Random(11).sample(sorted(k for k, r in P.items() if int(r['crossings']) <= 12 and k not in refined), 100)
    key['controls'] = ctrl
    for k in refined + ctrl:
        K = knot(k); validate(*K)
        for h in ('TL2_a', 'TL2_b'):
            cr, comps = disjoint(K, T[h]); validate(cr, comps)
            L_out.append(fmt(f'{k}+{h}', cr, comps, comps[0][0]))
    for k in [x for x in refined if int(P[x]['crossings']) <= 12][:30]:
        cr, comps = disjoint(knot(k), T['TL2_a']); validate(cr, comps)
        L_out.append(fmt(f'{k}+TL2_a#hopf', cr, comps, comps[1][0]))
    for k in refined[:20]:
        for h in ('TU3_a', 'TU3_b'):
            cr, comps = disjoint(knot(k), T[h]); validate(cr, comps)
            L_out.append(fmt(f'{k}+{h}', cr, comps, comps[0][0]))
    for a, b in (('K3a1', 'K3a1'), ('K3a1', 'K4a1'), ('K8n3', 'K3a1'), ('K8n3', 'K4a1'), ('K5a2', 'K8n3'),
                 ('K9n4', 'K3a1'), ('K9n4', 'K4a1'), ('K10n21', 'K3a1'), ('K8n3', 'K5a1'), ('K6a3', 'K7a7')):
        cr, comps = disjoint(knot(a), knot(b)); validate(cr, comps)
        L_out.append(fmt(f'{a}+{b}', cr, comps, comps[0][0]))
    open(f'{out}/data/links_stage4.txt', 'w').write('\n'.join(L_out) + '\n')
    json.dump(key, open(f'{out}/../stage4_key.json', 'w'), indent=1)
    print(len(kn), 'knots,', len(L_out), 'link lines;', len(refined), 'refined knots,', len(ctrl), 'controls')
    for nm in sorted(key['links']): print(' ', nm, key['links'][nm])


if __name__ == '__main__':
    main()
