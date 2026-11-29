"""Report for thm9_slice_hunt.csv: certificates, violations, and how much of the Theorem 9 test is already decided by sigma.

sigma(K3a1) = +2 here (spherogram's Seifert matrix), the sign of s.  Changing a positive crossing to negative changes sigma
by 0 or -2; negative to positive by 0 or +2.  A slice result needs sigma = 0, so a danger-side change can reach a slice
knot only if sigma_K is in {0, 2} for a (-2, 0) knot (positive changes) or in {-2, 0} for a (0, 2) knot (negative
changes).  Otherwise the knot is 'sigma-blocked': no crossing change on its danger side can give a slice knot, whatever
s~c says, so its tests cannot fail.  The other knots are 'sigma-open'.
Usage: thm9_slice_hunt_report.py [HUNT.csv] [OLD_TEST.csv]"""
import csv, os, sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
hunt = sys.argv[1] if len(sys.argv) > 1 else f'{HERE}/thm9_slice_hunt.csv'
old_test = sys.argv[2] if len(sys.argv) > 2 else f'{HERE}/thm9_small_test_upto15.csv'
CERT = ('UNKNOT', 'RIBBON', 'KI-slice')

H = list(csv.DictReader(open(hunt)))
K = {}
for r in H: K.setdefault(r['knot'], r)


def sigma_open(r):
    a, sK = int(r['sc_K']), int(r['sigma_K'])
    return sK in ((0, 2) if a < 0 else (-2, 0))


print(f'{len(K)} knots, {len(H)} crossing changes')
print('\nKnots by pair and sigma(K):')
for (a, b, s), n in sorted(Counter((r['sc_K'], r['minus_sc_mK'], r['sigma_K']) for r in K.values()).items()):
    lab = 'sigma-open' if int(s) in ((0, 2) if int(a) < 0 else (-2, 0)) else 'sigma-blocked'
    print(f'   pair ({a},{b})  sigma {s:>3}: {n:5d}  {lab}')
opn = {k for k, r in K.items() if sigma_open(r)}
print(f'sigma-open knots: {len(opn)} of {len(K)}')

print('\nVerdicts by side and knot class:')
T = Counter((r['side'], 'open' if r['knot'] in opn else 'blocked', r['verdict']) for r in H)
for side in ('danger', 'safe'):
    for cls in ('blocked', 'open'):
        row = {v: n for (s, c, v), n in T.items() if s == side and c == cls}
        if row: print(f'   {side:6s} {cls:7s}: ' + ', '.join(f'{v}={n}' for v, n in sorted(row.items(), key=lambda x: -x[1])))

viol = [r for r in H if r['side'] == 'danger' and r['verdict'] in CERT]
print(f'\nVIOLATIONS (danger side, slice result): {len(viol)}')
for r in viol: print('   ', r['knot'], r['sc_K'], r['minus_sc_mK'], r['sigma_K'], r['sign'] + r['crossing'], r['verdict'], r['detail'])

real = [r for r in H if r['side'] == 'danger' and r['verdict'] not in ('sig', 'det', 'FM', 'HFK')]
print(f'\nDanger-side changes that pass every classical test (sigma, det, Fox-Milnor, tau, eps): {len(real)}')
for r in real[:40]: print('   ', r['knot'], (r['sc_K'], r['minus_sc_mK']), 'sigma', r['sigma_K'], r['sign'] + r['crossing'], r['verdict'], r['detail'][:120])

cert_knots = defaultdict(set)
for r in H:
    if r['side'] == 'safe' and r['verdict'] in CERT: cert_knots[r['knot']].add(r['verdict'])
unk = {k for k, v in cert_knots.items() if 'UNKNOT' in v}
print(f'\nSafe-side certificates (passing sharp tests): {len(cert_knots)} knots '
      f'({len(unk)} with an unknot result, {len(cert_knots) - len(unk)} new: only slice-knot results); '
      f'sigma-open among them: {len([k for k in cert_knots if k in opn])}')
print('   by verdict:', dict(Counter(r['verdict'] for r in H if r['side'] == 'safe' and r['verdict'] in CERT)))

if os.path.exists(old_test):
    old, sharp = set(), set()
    for r in csv.DictReader(open(old_test)):
        if r['s_Q'] != '0': continue
        for x in r['unknotting_crossings'].split(): old.add((r['knot'], x))
        if '(sharp)' in r['verdict']: sharp.add(r['knot'])
    old = {x for x in old if x[0] in K}; sharp &= set(K)
    new = {(r['knot'], r['sign'] + r['crossing']) for r in H if r['verdict'] == 'UNKNOT'}
    print(f'\nCheck against thm9_small: unknotting crossings old {len(old)}, here {len(new)}, '
          f'only old {len(old - new)}, only here {len(new - old)}')
    print(f'Old sharp tests: {len(sharp)} knots; sigma-open among them: {len(sharp & opn)}; '
          f'sigma-blocked: {len(sharp - opn)}')
print('\nOther verdicts:', dict(Counter(r['verdict'] for r in H if r['verdict'] in ('open', 'composite', 'KI-unknown', 'ERROR', 'T-s', 'T-pair', 'KI-g4'))))
