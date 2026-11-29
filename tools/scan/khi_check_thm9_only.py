"""Compare khi's output on the 147 'Theorem 9 only' knots of 14-15 crossings (runs/khi_thm9_only/out_147.jsonl) with
our KnotJob pairs (thm9_small_pairs.csv: sc_K = s~c(K), minus_sc_mK = -s~c(mirror)) and with s over Q.
khi fields: sc_K = s~c(K), sc_mirror = s~c(mirror), s = {"0": s over Q, ...}. Usage: khi_check_thm9_only.py"""
import csv, json, os
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
RUN = os.path.expanduser('~/spc4-lab/runs/khi_thm9_only/out_147.jsonl')
P = {r['knot']: r for r in csv.DictReader(open(f'{HERE}/thm9_small_pairs.csv'))}
O = {r['knot']: r for r in csv.DictReader(open(f'{HERE}/thm9_new_obstructions.csv'))}
want = [l.split('=')[0].strip() for l in open(RUN.replace('out_147.jsonl', 'knots_147.txt')) if '=' in l]
got = {}
for line in open(RUN):
    if line.strip():
        j = json.loads(line); got[j['knot']] = j
res, bad = Counter(), []
for k in want:
    j = got.get(k)
    if j is None: res['missing'] += 1; bad.append((k, 'missing')); continue
    if j.get('error'): res['error'] += 1; bad.append((k, 'error: ' + str(j['error'])[:100])); continue
    khi = (j['sc_K'], -j['sc_mirror'], j['s']['0'])
    ours = (int(P[k]['sc_K']), int(P[k]['minus_sc_mK']), int(P[k]['s_Q']))
    if khi == ours: res['agree'] += 1
    else: res['DISAGREE'] += 1; bad.append((k, f'khi {khi} vs ours {ours}'))
    if j.get('warnings'): res['with warnings'] += 1
print(f'{len(want)} knots: {dict(res)}')
print('by side (agreeing):', dict(Counter(O[k]['side'] for k in want if k in got and not got[k].get('error')
                                          and (got[k]['sc_K'], -got[k]['sc_mirror']) == (int(P[k]['sc_K']), int(P[k]['minus_sc_mK'])))))
for b in bad: print('  ', *b)
