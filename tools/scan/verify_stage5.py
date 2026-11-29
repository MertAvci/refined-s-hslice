"""Private verification of the stage-5 delivery (independent/VERIFY_stage5.md, checks W1-W7). 28 Nov 2026.
Reads only the delivered JSONL outputs (as data), our key (independent/stage5_key.json) and the stage-4 delivery's
outputs. Never sent to the other computer.
Usage: python -I verify_stage5.py STAGE5_DIR STAGE4_DIR"""
import hashlib, json, os, re, sys
from collections import Counter, defaultdict
from math import gcd

LAB = os.path.expanduser('~/spc4-lab')
D5, D4 = sys.argv[1], sys.argv[2]
key = json.load(open(f'{LAB}/independent/stage5_key.json'))
K = {j['knot']: j for j in map(json.loads, open(f'{D4}/out_knots.jsonl'))}
L4 = {j['name']: j for j in map(json.loads, open(f'{D4}/out_links.jsonl'))}
L5 = {j['name']: j for j in map(json.loads, open(f'{D5}/out_links_stage5.jsonl'))}
R4 = {j['name']: j for j in map(json.loads, open(f'{D5}/out_stage4_rerun.jsonl'))}
out = []
say = lambda *a: (print(*a), out.append(' '.join(map(str, a))))
F = ('sc', 'scp', 'rz', 'sc_mirror', 'scp_mirror', 'rz_mirror')
knots = key['refined_knots'] + key['controls']
refined = set(key['refined_knots'])

# W1: (c+_K) at p = 2 --------------------------------------------------------------------------------------------
c1, da1, db1, bad1 = Counter(), Counter(), Counter(), []
for k in knots:
    a, b = L5.get(f'{k}+TL4_a'), L5.get(f'{k}+TL4_b')
    if not a or not b:
        c1['missing'] += 1; continue
    da = a['scp'] - K[k]['scp_K']                      # K + T(4,4)_{2,2}: must be <= -4
    db = b['scp_mirror'] - K[k]['scp_mirror']          # mirror of K + TL4_b = K-bar + T(4,4)_{2,2}: must be <= -4
    da1[(da, k in refined)] += 1; db1[(db, k in refined)] += 1
    ok = da <= -4 and db <= -4
    c1['pass' if ok else 'FAIL'] += 1
    if not ok: bad1.append((k, da, db))
say(f'W1 (c+_K) at p = 2, {len(knots)} knots: {dict(c1)}; failures: {bad1[:10]}')
say(f'    scp(K+TL4_a) - scp(K), (difference, refined): {dict(da1)}')
say(f'    scp_mirror(K+TL4_b) - scp_mirror(K), (difference, refined): {dict(db1)}')

# W2: the lemma applied twice -------------------------------------------------------------------------------------
c2, d2, bad2 = Counter(), Counter(), []
def chk(tag, val, ref, bound, k):
    if val is None or ref is None:
        c2[(tag, 'no reference')] += 1; return
    d = val - ref; d2[(tag, d)] += 1
    ok = d <= bound; c2[(tag, 'pass' if ok else 'FAIL')] += 1
    if not ok: bad2.append((tag, k, d))
for k, sfx in [(k, '') for k in knots] + [(k, '#small') for k in key['small']]:
    g = lambda n: L5.get(n + sfx)
    a4, b4 = L4.get(f'{k}+TL2_a'), L4.get(f'{k}+TL2_b')
    aa, a4l, ba = g(f'{k}+TL2_a+TL2_a'), g(f'{k}+TL2_a+TL4_a'), g(f'{k}+TL2_b+TL2_a')
    if aa:
        chk('aa vs K+TL2_a', aa['scp'], a4 and a4['scp'], -2, k)
        chk('aa vs K', aa['scp'], K[k]['scp_K'], -4, k)
    if a4l:
        chk('a+TL4 vs K+TL2_a', a4l['scp'], a4 and a4['scp'], -4, k)
        chk('a+TL4 vs K', a4l['scp'], K[k]['scp_K'], -6, k)
    if ba:
        chk('ba vs K+TL2_b', ba['scp'], b4 and b4['scp'], -2, k)
        chk('ba mirror vs (K+TL2_a) mirror', ba['scp_mirror'], a4 and a4['scp_mirror'], -2, k)
say(f'W2 lemma twice: {dict(sorted(c2.items()))}; failures: {bad2[:10]}')
say(f'    differences: {dict(sorted(d2.items()))}')

# W3 (data): basepoint on the TL4 piece against basepoint on K ------------------------------------------------------
d3 = Counter(tuple(j[f] - L5[n.replace('#t', '')][f] for f in F) for n, j in L5.items() if n.endswith('#t'))
say(f'W3 base on TL4_a minus base on K (sc, scp, rz, mirror): {dict(d3)}')

# W4: Kunneth over Z, odd and even, reduced and unreduced; three pieces iterated ---------------------------------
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
    return {k: (v[0], tuple(sorted(x for o in v[1] for x in primes(o)))) for k, v in H.items()
            if v[0] or any(o > 1 for o in v[1])}
def kunneth(A, B):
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
piece_u = {nm: L4[nm + '#0'] for nm in ('TL2_a', 'TL2_b', 'TL4_a', 'TL4_b')}
def unred(name, kind):
    if name in piece_u:
        return hom(piece_u[name], 'okh_unreduced' if kind == 'odd' else 'kh_unreduced')
    return unred_from_red(hom(K[name], 'okh_reduced')) if kind == 'odd' else hom(K[name], 'kh_unreduced')
c4, bad4 = Counter(), []
for n, j in L5.items():
    base, tag = (n.split('#') + [''])[:2]
    parts = base.split('+')
    for kind, fr, fu in (('odd', 'okh_reduced', 'okh_unreduced'), ('even', 'kh_reduced', 'kh_unreduced')):
        # unreduced: product of all unreduced pieces
        U = unred(parts[0], kind)
        for p in parts[1:]: U = kunneth(U, unred(p, kind))
        oku = canon(U) == canon(hom(j, fu))
        # reduced: reduced at the marked piece, unreduced others
        if tag == 't':                                        # marked on the TL4_a piece: try each stage-4 basepoint
            others = [p for p in parts if p != 'TL4_a']
            okr = False
            for b in range(4):
                A = hom(L4[f'TL4_a#{b}'], fr)
                for p in others: A = kunneth(A, unred(p, kind))
                okr = okr or canon(A) == canon(hom(j, fr))
        else:
            A = hom(K[parts[0]], fr)
            for p in parts[1:]: A = kunneth(A, unred(p, kind))
            okr = canon(A) == canon(hom(j, fr))
        c4[(kind, okr, oku)] += 1
        if not (okr and oku): bad4.append((n, kind, okr, oku))
say(f'W4 Kunneth over Z (kind, reduced ok, unreduced ok): {dict(c4)}; failures: {bad4[:8]}')

# W5: scp - rz in {0, 2} ------------------------------------------------------------------------------------------
trip = [(n, j['rz'], j['scp']) for n, j in L5.items()] + [(n + '~', j['rz_mirror'], j['scp_mirror']) for n, j in L5.items()]
bad5 = [t for t in trip if t[2] - t[1] not in (0, 2)]
say(f'W5 scp - rz in {{0, 2}} on {len(trip) - len(bad5)} of {len(trip)}; '
    f'distribution {dict(Counter(t[2] - t[1] for t in trip))}; failures: {bad5[:10]}')

# W6 --------------------------------------------------------------------------------------------------------------
say(f'W6: s_link {"present" if any("s_link" in j for j in L5.values()) else "not delivered"}; the [BW08] check cannot be run.')

# W7: their rerun of the stage-4 lines against our stage-4 delivery -------------------------------------------------
fields = sorted(set().union(*[set(j) for j in L4.values()]) - {'route', 'cube_agree', 'placements_agree', 'xy_agree'})
c7, bad7 = Counter(), []
for n, j in L4.items():
    r = R4.get(n)
    if r is None:
        c7['missing in rerun'] += 1; continue
    diff = [f for f in fields if f in j and j.get(f) != r.get(f)]
    c7['equal' if not diff else 'DIFFER'] += 1
    if diff: bad7.append((n, diff[:4]))
say(f'W7 stage-4 lines rerun vs our stage-4 delivery ({len(L4)} lines, {len(fields)} fields): {dict(c7)}; '
    f'differences: {bad7[:8]}')

# Flags and code identity -----------------------------------------------------------------------------------------
say(f'Flags: xy_agree all true: {all(j["xy_agree"] for j in L5.values())}; placements_agree all true: '
    f'{all(j.get("placements_agree") for j in L5.values())}; cube_agree: {dict(Counter(j.get("cube_agree") for j in L5.values()))}; '
    f'routes {dict(Counter(j["route"] for j in L5.values()))}')
sha4 = hashlib.sha256(open(f'{D4}/khi.jar', 'rb').read()).hexdigest()
notes = open(f'{D5}/NOTES.md').read()
claimed = set(re.findall(r'\b[0-9a-f]{64}\b', notes))
say(f'Code: SHA-256 of the stage-4 khi.jar {sha4[:16]}...; 64-hex strings in NOTES.md: {len(claimed)}; '
    f'stage-4 jar hash among them: {sha4 in claimed}')
open(f'{LAB}/independent/VERIFY_stage5_result.txt', 'w').write('\n'.join(out) + '\n')
