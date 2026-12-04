"""Check of the surfaces found on second diagrams (4 Dec 2026; replaces the linking-number/Alexander test, which is
necessary but not sufficient: review REVIEW_links_v1.md, issue S3). For each entry of unlink_hard3.json and
unlink_l14.json: (1) the second diagram shows the same oriented link as SnapPy's diagram with that orientation, up to
global reversal: SnapPy finds an isometry of the exteriors that extends to the links, preserves orientation (every cusp
map has determinant +1) and sends every meridian to +meridian (or every one to -meridian); (2) the surface itself:
the operations give the unlink (a crossingless diagram after simplification) and the genus of Lemma 8.2 is the stored
one. Usage: alt_check.py"""
import json, os, sys
from collections import Counter
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.expanduser('~/spc4-lab/tools/scan'))
import snappy
from link_explore import to_cr
from stage4_data import reverse, validate
from unlink_upper2 import final_pd_is_unlink


def same_oriented(pd1, pd2):
    E1, E2 = snappy.Link(pd1).exterior(), snappy.Link(pd2).exterior()
    verdicts = Counter()
    for iso in E1.is_isometric_to(E2, return_isometries=True):
        if not iso.extends_to_link():
            verdicts['does not extend'] += 1; continue
        maps = iso.cusp_maps()
        if {int(round(m.det())) for m in maps} != {1}:
            verdicts['orientation-reversing'] += 1; continue
        signs = [int(m[0, 0]) for m in maps]
        verdicts['same' if all(s == 1 for s in signs) else 'global reversal' if all(s == -1 for s in signs) else 'components reversed'] += 1
    return verdicts


def genus_of(cr, comps, ops):
    mu = len(comps); comp = {e: i for i, cm in enumerate(comps) for e in cm}
    succ = {e: cm[(t + 1) % len(cm)] for cm in comps for t, e in enumerate(cm)}
    for i, t in ops.items():
        if t == 2:
            a, b, c, d, oi = cr[i]; oo = d if oi == b else b; succ[a] = oo; succ[oi] = c
    seen, m = set(), 0
    for e in succ:
        if e not in seen:
            m += 1; g = e
            while g not in seen:
                seen.add(g); g = succ[g]
    par = list(range(mu))
    def f(u):
        while par[u] != u:
            u = par[u]
        return u
    for i in ops:
        a, b, c, d, oi = cr[i]
        if comp[a] != comp[oi]:
            par[f(comp[a])] = f(comp[oi])
    cF = len({f(u) for u in range(mu)}); nS = sum(1 for t in ops.values() if t == 1); nT = len(ops) - nS
    tg = 2 * cF - mu - m + 2 * nS + nT
    assert tg % 2 == 0
    return tg // 2


def parse_ops(v):
    if isinstance(v, dict):
        return {int(i): (1 if t == 'switch' else 2) for i, t in v.items()}
    return {int(tok[:-1]): (1 if tok[-1] == 's' else 2) for tok in v.split()}


ok = 0; entries = []
for fn in ('unlink_hard3.json', 'unlink_l14.json'):
    for o, J in json.load(open(os.path.join(HERE, fn))).items():
        if 'pd' in J:
            entries.append((fn, o, J))
for fn, o, J in entries:
    name, suf = o.rsplit('_o', 1); flip = [int(ch) for ch in suf]
    cr, comps = to_cr(snappy.Link(name))
    if flip:
        cr, comps = reverse(cr, comps, flip)
    validate(cr, comps)
    pd_alt = [tuple(x) for x in J['pd']]
    v = same_oriented([tuple(x[:4]) for x in cr], pd_alt)
    cr2, comps2 = to_cr(snappy.Link(pd_alt)); validate(cr2, comps2)
    ops = parse_ops(J['ops'])
    # the stored operations refer to the stored diagram's crossing order: rebuild that order from the stored PD
    order = {tuple(x[:4]): i for i, x in enumerate(cr2)}
    same_order = [tuple(x[:4]) for x in cr2] == pd_alt
    unl = final_pd_is_unlink(cr2, ops) if same_order else None
    g = genus_of(cr2, comps2, ops) if same_order else None
    good = (v['same'] + v['global reversal'] > 0) and unl and g == J['genus']
    ok += bool(good)
    print(f"{o:16} {fn:18} isometries {dict(v)} | diagram order kept {same_order} | unlink {unl} | genus {g} (stored {J['genus']}) -> {'OK' if good else 'CHECK'}")
print(f'{ok} of {len(entries)} second-diagram surfaces verified')
