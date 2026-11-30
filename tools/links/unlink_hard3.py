"""The three orientations left open by unlink_upper2.py (30 Nov 2026, user's go): L13n1987_o, L13n2337_o, L13n6141_o1
(our lower bound 1, best surface so far genus 2). Deeper search (KMAX=5) on SnapPy's diagram, then KMAX=4 on a few
alternative diagrams of the same oriented link from random Reidemeister moves (spherogram backtrack, then basic
simplification). Same construction and genus count as unlink_upper2.search_cr."""
import json, os, sys, random
import sympy
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.expanduser('~/spc4-lab/tools/scan'))
import snappy
from link_explore import to_cr
from stage4_data import reverse, validate
from unlink_upper2 import search_cr

TARGETS = {'L13n1987_o': 1, 'L13n2337_o': 1, 'L13n6141_o1': 1}
T = sympy.symbols('t')


def oriented_invariants(cr):
    """Orientation-sensitive check that two diagrams show the same oriented link: the sorted linking numbers and the
    one-variable Alexander polynomial det(V - t V^T), normalized up to sign and powers of t."""
    L = snappy.Link([tuple(x[:4]) for x in cr])
    lk = L.linking_matrix(); n = len(lk)
    V = sympy.Matrix(L.seifert_matrix())
    p = sympy.Poly(sympy.expand((V - T * V.T).det()), T)
    cs = [c for c in p.all_coeffs()]
    while cs and cs[-1] == 0:
        cs.pop()
    if cs and cs[0] < 0:
        cs = [-c for c in cs]
    return sorted(lk[i][j] for i in range(n) for j in range(i + 1, n)), cs


J = os.path.join(HERE, 'unlink_hard3.json')
found = json.load(open(J)) if os.path.exists(J) else {}
if len(sys.argv) > 1:
    TARGETS = {a: 1 for a in sys.argv[1:]}
for o, low in TARGETS.items():
    name, suf = o.rsplit('_o', 1); flip = [int(ch) for ch in suf]
    cr, comps = to_cr(snappy.Link(name))
    if flip:
        cr, comps = reverse(cr, comps, flip)
    validate(cr, comps)
    best, ops = search_cr(cr, comps, 5, None, pure=True, name=o)
    print(o, 'SnapPy diagram, up to 5 operations: genus', best, ops, flush=True)
    inv0 = oriented_invariants(cr)
    random.seed(1)
    for trial in range(int(os.environ.get('TRIALS', 0)) or (20 if o == 'L13n2337_o' else 6)):
        if best is not None and best <= low:
            break
        L = snappy.Link([tuple(x[:4]) for x in cr])
        L.backtrack(steps=random.randint(4, 10))
        L.simplify('basic')
        if len(L.crossings) > 17:
            continue
        cr2, comps2 = to_cr(L); validate(cr2, comps2)
        b2, ops2 = search_cr(cr2, comps2, 4, best, pure=True, name=o)
        print(f'   alternative diagram {trial} ({len(cr2)} crossings): genus', b2 if ops2 else '(nothing better)', flush=True)
        if ops2:
            same = oriented_invariants(cr2) == inv0
            print('      same oriented link (linking numbers, Alexander polynomial):', same, flush=True)
            if same:
                best = b2
                found[o] = dict(genus=b2, pd=[list(x[:4]) for x in cr2], components=comps2, ops={str(i): ('switch' if t == 1 else 'band') for i, t in ops2.items()})
    if o not in found and ops:
        found[o] = dict(genus=best, pd=[list(x[:4]) for x in cr], components=comps, ops={str(i): ('switch' if t == 1 else 'band') for i, t in ops.items()})
    print(o, 'result: lower bound', low, 'best surface genus', best, '->', 'SETTLED' if best == low else 'still open', flush=True)
json.dump(found, open(J, 'w'), indent=1)
