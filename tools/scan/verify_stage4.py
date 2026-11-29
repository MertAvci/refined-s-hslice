"""Private verification of the stage-4 delivery (independent/VERIFY_stage4.md, checks V1-V9). 28 Nov 2026.
Reads only the delivered JSONL outputs (as data), our key (independent/stage4_key.json) and our KnotJob table
(tools/scan/thm9_small_pairs.csv). Never sent to the other computer.
Usage: python -I verify_stage4.py DELIVERY_DIR"""
import csv, json, os, sys
from collections import Counter, defaultdict

LAB = os.path.expanduser('~/spc4-lab')
D = sys.argv[1]
K = {j['knot']: j for j in map(json.loads, open(f'{D}/out_knots.jsonl'))}
L = {j['name']: j for j in map(json.loads, open(f'{D}/out_links.jsonl'))}
key = json.load(open(f'{LAB}/independent/stage4_key.json'))
P = {r['knot']: r for r in csv.DictReader(open(f'{LAB}/tools/scan/thm9_small_pairs.csv'))}
out = []
say = lambda *a: (print(*a), out.append(' '.join(map(str, a))))

# V8: knots unchanged (against our KnotJob table) -------------------------------------------------------------
bad8 = [k for k, j in K.items() if (j['sc_K'], -j['sc_mirror']) != (int(P[k]['sc_K']), int(P[k]['minus_sc_mK']))
        or j['s']['0'] != int(P[k]['s_Q'])]
say(f'V8 knots: {len(K)} knots; pairs (sc_K, -sc_mirror) and s over Q equal to our KnotJob table on '
    f'{len(K) - len(bad8)}; mismatches: {bad8[:10]}')

# V1: Proposition 1 (blind) ------------------------------------------------------------------------------------
bad1 = [k for k, j in K.items() if not (j['scp_K'] == -j['sc_mirror'] and j['scp_mirror'] == -j['sc_K'])]
refined = [k for k, j in K.items() if j['scp_K'] != j['sc_K'] or j['scp_mirror'] != j['sc_mirror']]
say(f'V1 Prop 1: scp(K) = -sc(K-bar) and scp(K-bar) = -sc(K) on {len(K) - len(bad1)} of {len(K)} knots '
    f'(non-trivial, i.e. scp != sc on some side, on {len(refined)}); failures: {bad1[:10]}')

# V2: scp in {rz, rz+2} -----------------------------------------------------------------------------------------
trip = [(k, j['rz_K'], j['scp_K']) for k, j in K.items()] + [(k + '~', j['rz_mirror'], j['scp_mirror']) for k, j in K.items()]
trip += [(n, j['rz'], j['scp']) for n, j in L.items()] + [(n + '~', j['rz_mirror'], j['scp_mirror']) for n, j in L.items()]
bad2 = [t for t in trip if t[2] - t[1] not in (0, 2)]
say(f'V2 Lemma 2: scp - rz in {{0, 2}} on {len(trip) - len(bad2)} of {len(trip)} triples; failures: {bad2[:10]}')

# V3: Proposition 6 -------------------------------------------------------------------------------------------
for nm, bound in (('TL2_a', -1), ('TL4_a', -3)):
    vals = {n: L[n]['scp'] for n in sorted(L) if n.startswith(nm + '#')}
    say(f'V3 Prop 6: {nm} ({key["links"][nm][:45]}...): scp per basepoint {vals}; bound <= {bound}: '
        f'{"PASS" if all(v <= bound for v in vals.values()) else "FAIL"}; sharp: {all(v == bound for v in vals.values())}')

# V4: (c+_K) for p = 1 ------------------------------------------------------------------------------------------
res4 = Counter(); diffs_a, diffs_b, bad4 = Counter(), Counter(), []
for k in key['refined_knots'] + key['controls']:
    a, b = L.get(f'{k}+TL2_a'), L.get(f'{k}+TL2_b')
    if not a or not b or k not in K:
        res4['missing'] += 1; continue
    da = a['scp'] - K[k]['scp_K']                       # K + T: must be <= -2
    db = b['scp_mirror'] - K[k]['scp_mirror']           # mirror of K + TL2_b = K-bar + T: must be <= -2
    diffs_a[da] += 1; diffs_b[db] += 1
    ok = da <= -2 and db <= -2
    res4['pass' if ok else 'FAIL'] += 1
    if not ok: bad4.append((k, da, db))
say(f'V4 (c+_K), p = 1: {dict(res4)} over {len(key["refined_knots"])} refined + {len(key["controls"])} controls; '
    f'scp(K+TL2_a) - scp(K): {dict(diffs_a)}; scp_mirror(K+TL2_b) - scp_mirror(K): {dict(diffs_b)}; failures: {bad4[:10]}')
ref4 = Counter((L[f'{k}+TL2_a']['scp'] - K[k]['scp_K'], K[k]['scp_K'] != K[k]['sc_K']) for k in key['refined_knots'])
say(f'    refined knots only, (difference, scp_K != sc_K): {dict(ref4)}')

# V5: Kunneth for split unions (odd reduced and even reduced), over Z --------------------------------------------
def hom(j, field):
    H = defaultdict(lambda: [0, []])
    for t, q, r in j[field]: H[(t, q)][0] += r
    for t, q, o, m in j.get(field + '_torsion', []): H[(t, q)][1] += [o] * m
    return H

def primes(n):
    f, p = [], 2
    while p * p <= n:
        e = 1
        while n % p == 0: n //= p; e *= p
        if e > 1: f.append(e)
        p += 1
    if n > 1: f.append(n)
    return f

def canon(H):
    return {k: (v[0], tuple(sorted(x for o in v[1] for x in primes(o)))) for k, v in H.items() if v[0] or any(o > 1 for o in v[1])}

def kunneth(A, B):
    from math import gcd
    R = defaultdict(lambda: [0, []])
    for (t1, q1), (r1, T1) in A.items():
        for (t2, q2), (r2, T2) in B.items():
            c = R[(t1 + t2, q1 + q2)]; c[0] += r1 * r2
            c[1] += [o for o in T1 for _ in range(r2)] + [o for o in T2 for _ in range(r1)]
            c[1] += [gcd(m, n) for m in T1 for n in T2]
            if T1 and T2:
                R[(t1 + t2 - 1, q1 + q2)][1] += [gcd(m, n) for m in T1 for n in T2]   # Tor term, cohomological
    return R

def unred_from_red(H):            # [ORS]: unreduced odd = reduced{+1} + reduced{-1}
    R = defaultdict(lambda: [0, []])
    for (t, q), (r, T) in H.items():
        for s in (1, -1):
            R[(t, q + s)][0] += r; R[(t, q + s)][1] += list(T)
    return R

piece = {nm: L[nm + '#0'] for nm in ('TL2_a', 'TL2_b', 'TU3_a', 'TU3_b')}
res5 = Counter(); bad5 = []
for n, j in L.items():
    if '+' not in n or '#hopf' in n: continue
    k1, k2 = n.split('+')
    for fr, fu, kind in (('okh_reduced', 'okh_unreduced', 'odd'), ('kh_reduced', 'kh_unreduced', 'even')):
        A = hom(K[k1], fr)
        if k2 in piece: B = hom(piece[k2], fu)
        elif kind == 'odd': B = unred_from_red(hom(K[k2], fr))
        else: B = hom(K[k2], fu)
        ok = canon(kunneth(A, B)) == canon(hom(j, fr))
        res5[(kind, j['route'], ok)] += 1
        if not ok: bad5.append((n, kind))
say(f'V5 Kunneth (integral, Tor term in t-1): {dict(res5)}; failures: {bad5[:8]}')

# V6: two diagrams of the same oriented link --------------------------------------------------------------------
F = ('sc', 'scp', 'rz', 'sc_mirror', 'scp_mirror', 'rz_mirror')
for x, y in (('TL2_a', 'TP2_b'), ('TL2_b', 'TP2_a')):
    vx = {tuple(L[n][f] for f in F) for n in L if n.startswith(x + '#')}
    vy = {tuple(L[n][f] for f in F) for n in L if n.startswith(y + '#')}
    hx = {json.dumps([L[n][f] for f in ('okh_reduced', 'kh_reduced', 'kh_unreduced')]) for n in L if n.startswith(x + '#')}
    hy = {json.dumps([L[n][f] for f in ('okh_reduced', 'kh_reduced', 'kh_unreduced')]) for n in L if n.startswith(y + '#')}
    say(f'V6 {x} vs {y} (same oriented link): numbers {vx} vs {vy}: {"equal" if vx == vy else "DIFFER"}; '
        f'homologies {"equal" if hx == hy else "DIFFER"}')

# V7: data only -------------------------------------------------------------------------------------------------
d7 = Counter()
for k in key['refined_knots'] + key['controls']:
    b = L[f'{k}+TL2_b']; d7[(b['scp'] - K[k]['scp_K'], b['sc'] - K[k]['sc_K'])] += 1
say(f'V7 K+TL2_b (no prediction): (scp - scp_K, sc - sc_K) counts {dict(d7)}')
h7 = Counter(tuple(L[n][f] - L[n.replace("#hopf", "")][f] for f in F) for n in L if n.endswith('#hopf'))
say(f'V7 base on the Hopf piece minus base on K (sc, scp, rz, and mirror): {dict(h7)}')
u7 = Counter()
for n, j in L.items():
    if '+TU3_' in n:
        k = n.split('+')[0]; s = n[-1]
        u7[(s, j['sc'] - K[k]['sc_K'], j['scp'] - K[k]['scp_K'], j['sc_mirror'] - K[k]['sc_mirror'],
            j['scp_mirror'] - K[k]['scp_mirror'], K[k]['sc_K'] != K[k]['scp_K'] or K[k]['sc_mirror'] != K[k]['scp_mirror'])] += 1
say(f'V7 K+TU3 (side, dsc, dscp, dsc_mirror, dscp_mirror, K refined): {dict(u7)}')
say(f'V9: link lines carry no s field, so the [BW08] split-union check cannot be run on this output.')
say(f'Flags: xy_agree all true: {all(j["xy_agree"] for j in L.values())}; routes {dict(Counter(j["route"] for j in L.values()))}; '
    f'placements_agree false: {[n for n, j in L.items() if j.get("placements_agree") is False]}; '
    f'cube_agree false: {[n for n, j in L.items() if j.get("cube_agree") is False]}')
open(f'{LAB}/independent/VERIFY_stage4_result.txt', 'w').write('\n'.join(out) + '\n')
