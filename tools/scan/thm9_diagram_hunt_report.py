"""Report for thm9_diagram_hunt (counts + rows), and the input file for the KnotJob check of the -2-side results that
pass every classical test (all of them, identified or not: the check also tests the one-way rule on the twisted side).
Usage: thm9_diagram_hunt_report.py [PREFIX]  -> writes PREFIX_sc_input.csv (sc_check.py format)"""
import csv, os, re, sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
prefix = sys.argv[1] if len(sys.argv) > 1 else f'{HERE}/thm9_diagram_hunt'
CERT = ('UNKNOT', 'RIBBON', 'KI-slice')
C = list(csv.DictReader(open(prefix + '_counts.csv')))
R = list(csv.DictReader(open(prefix + '_rows.csv')))
dias = {(c['knot'], c['diagram']): (c['diagram_crossings'], c['mode']) for c in C}
per = Counter(k for k, _ in dias)
print(f'{len(per)} knots with new diagrams, {len(dias)} diagrams; per knot {dict(sorted(Counter(per.values()).items()))}; '
      f'modes {dict(Counter(m for _, m in dias.values()))}')
for dg, nm in (('True', '-2 side (2- and 4-strand)'), ('False', '0 side (2-strand)')):
    t = Counter()
    for c in C:
        if c['danger'] == dg: t[c['verdict']] += int(c['count'])
    print(f'{nm}: {sum(t.values())} twists: ' + ', '.join(f'{v}={n}' for v, n in t.most_common()))
viol = [r for r in R if r['danger'] == 'True' and r['verdict'] in CERT]
print(f'\nVIOLATIONS: {len(viol)}')
for r in viol: print('   ', r['knot'], r['diagram'], r['side'], r['strands'], r['arc'], r['verdict'], r['detail'])
dc = [r for r in R if r['danger'] == 'True' and r['verdict'] not in CERT + ('BUG', 'ERROR')]
idre = re.compile(r'(?:id=|/)(K\d+[an]\d+)')
ids = Counter(m.group(1) for r in dc if (m := idre.search(r['detail'])))
print(f'-2-side results passing every classical test: {len(dc)} on {len({r["knot"] for r in dc})} knots: '
      + ', '.join(f'{v}={n}' for v, n in Counter(r['verdict'] for r in dc).most_common())
      + f'; identified as {len(ids)} distinct table knots: {dict(ids.most_common(10))}')
cert = defaultdict(set)
for r in R:
    if r['danger'] == 'False' and r['verdict'] in CERT: cert[r['knot']].add(r['verdict'])
print(f'0-side certificates: {sum(1 for r in R if r["danger"] == "False" and r["verdict"] in CERT)} on {len(cert)} knots')
print('BUG/ERROR rows:', sum(r['verdict'] in ('BUG', 'ERROR') for r in R))
out = prefix + '_sc_input.csv'
with open(out, 'w', newline='') as fh:
    w = csv.writer(fh); w.writerow(['knot', 'side', 'arc', 'verdict', 'sc_minus2_side', 'hunt_verdict', 'twisted_PD'])
    for r in dc:
        w.writerow([r['knot'], r['side'], f"d{r['diagram']}:{r['strands']}:{r['arc']}", 'open', 'True', r['verdict'], r['twisted_PD']])
print(f'wrote {out}: {len(dc)} rows for sc_check.py')
