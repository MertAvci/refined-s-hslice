"""Report for thm9_twist_hunt.csv.  Usage: thm9_twist_hunt_report.py [CSV]"""
import csv, os, sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
R = list(csv.DictReader(open(sys.argv[1] if len(sys.argv) > 1 else f'{HERE}/thm9_twist_hunt.csv')))
CERT = ('UNKNOT', 'RIBBON', 'KI-slice')
NOT_SLICE = ('sig', 'det', 'FM', 'HFK', 'KI-g4', 'T-s', 'T-pair')
knots = {r['knot'] for r in R}
print(f'{len(knots)} knots, {len(R)} twists')
for side in ('True', 'False'):
    nm = '-2 side (danger)' if side == 'True' else '0 side (safe)'
    for k in ('2', '4'):
        t = Counter(r['verdict'] for r in R if r['danger'] == side and r['strands'] == k)
        print(f'{nm:17s} k={k}: {sum(t.values()):7d} twists: ' + ', '.join(f'{v}={n}' for v, n in t.most_common()))
viol = [r for r in R if r['danger'] == 'True' and r['verdict'] in CERT]
print(f'\nVIOLATIONS: {len(viol)}')
for r in viol: print('   ', r['knot'], r['sc_K'], r['minus_sc_mK'], r['side'], r['strands'], r['arc'], r['verdict'], r['detail'])
dopen = [r for r in R if r['danger'] == 'True' and r['verdict'] not in NOT_SLICE + CERT]
print(f'-2-side twists not decided (pass every classical test, not identified as non-slice): {len(dopen)} '
      f'on {len({r["knot"] for r in dopen})} knots')
print('   by verdict:', dict(Counter(r['verdict'] for r in dopen)))
classical = [r for r in R if r['danger'] == 'True' and r['verdict'] not in ('sig', 'det', 'FM', 'HFK')]
print(f'-2-side twists passing every classical test: {len(classical)} on {len({r["knot"] for r in classical})} knots; '
      'resolved: ' + ', '.join(f'{v}={n}' for v, n in Counter(r['verdict'] for r in classical).most_common()))
cert = defaultdict(set)
for r in R:
    if r['danger'] == 'False' and r['verdict'] in CERT: cert[r['knot']].add(r['verdict'])
print(f'\n0-side certificates (passing sharp tests): {len(cert)} of {len(knots)} knots; twists: ' +
      ', '.join(f'{v}={n}' for v, n in Counter(r['verdict'] for r in R if r['danger'] == 'False' and r['verdict'] in CERT).items()))
print('BUG/ERROR rows:', sum(r['verdict'] in ('BUG', 'ERROR') for r in R))
