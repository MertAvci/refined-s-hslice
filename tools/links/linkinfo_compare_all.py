"""LinkInfo comparison on ALL oriented links (29 Nov 2026, evening; user's go). As linkinfo_compare.py, but without the
connected-linking-graph filter, which is unnecessary: tubing the pieces of a surface together keeps its genus, so the
minimal genus over all surfaces equals that over connected surfaces, and our connected-surface bound applies.
Reuses khi's output in runs/linkinfo_compare/khi_out.jsonl (no new khi run). For every flagged row (SETTLED, NEW,
VIOLATION) it also computes the classical bound on LinkInfo's PD (s over Q, F2, F3 of L and of its mirror via KnotJob;
Levine-Tristram signatures with nullity), to tell whether our invariant is needed or LinkInfo just lacks the value.
Output tools/links/linkinfo_compare_all.csv."""
import ast, csv, json, os, re, sys
from collections import Counter
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.expanduser('~/spc4-lab/tools/scan'))
import snappy
from link_explore import to_cr
from link_explore2 import kj_values, sig_profile, pd_line, gen
from linkinfo_compare import SRC, RUN, interval, linked_graph_connected
from stage4_data import mirror, validate

csv.field_size_limit(10 ** 9)
meta = {}
for r in csv.DictReader(open(SRC, encoding='utf-8', errors='replace'), delimiter='|'):
    if not r['name'].startswith('L'):
        continue
    try:
        lk = ast.literal_eval(r['linking_matrix'].replace('{', '[').replace('}', ']'))
        mu, conn = len(lk), linked_graph_connected(lk)
    except Exception:
        continue
    meta['LI_' + re.sub(r'[^A-Za-z0-9]', '_', r['name'])] = dict(
        name=r['name'], pd=r['pd_notation_vector'], mu=mu, g4=r['smooth_four_genus'],
        interval=interval(r['smooth_four_genus']), connected=conn)
rows, c = [], Counter()
for l in open(f'{RUN}/khi_out.jsonl'):
    j = json.loads(l); m = meta.get(j.get('name'))
    if m is None or 'error' in j:
        c['khi error or unknown'] += 1; continue
    B = max(j['scp'], -j['sc'], j['scp_mirror'], -j['sc_mirror']); g = gen(B, m['mu']); iv = m['interval']
    st = ('LinkInfo value unparsed' if iv is None else 'VIOLATION' if g > iv[1] else
          ('SETTLED' if g == iv[1] else 'NEW') if g > iv[0] else 'consistent')
    c[(st, 'graph connected' if m['connected'] else 'graph disconnected')] += 1
    rows.append(dict(name=m['name'], tag=j['name'], mu=m['mu'], linking_graph_connected=m['connected'], LinkInfo_g4=m['g4'],
                     sc=j['sc'], scp=j['scp'], sc_m=j['sc_mirror'], scp_m=j['scp_mirror'], B=B, g_ref=g, status=st))
flag = [r for r in rows if r['status'] in ('SETTLED', 'NEW', 'VIOLATION')]
run = os.path.expanduser('~/spc4-lab/runs/linkinfo_compare_all'); os.makedirs(run, exist_ok=True)
L, LM, crs = [], [], {}
for r in flag:
    pd = [tuple(x) for x in ast.literal_eval(meta[r['tag']]['pd'].replace('{', '[').replace('}', ']'))]
    cr, comps = to_cr(snappy.Link(pd)); validate(cr, comps)
    assert len(comps) == r['mu'], r['name']
    crm, compsm = mirror(cr, comps); validate(crm, compsm)
    L.append(pd_line(r['tag'], cr)); LM.append(pd_line(r['tag'], crm)); crs[r['tag']] = cr
open(f'{run}/L.txt', 'w').write('\n'.join(L) + '\n'); open(f'{run}/M.txt', 'w').write('\n'.join(LM) + '\n')
names = {r['tag'] for r in flag}
S, SM = kj_values(run, 'L.txt', names), kj_values(run, 'M.txt', names)
for r in flag:
    s, sm = S.get(r['tag'], {}), SM.get(r['tag'], {}); sg = sig_profile([tuple(x[:4]) for x in crs[r['tag']]])
    vals = [abs(v) for v in list(s.values()) + list(sm.values())]
    if len(vals) < 6 or sg is None:
        r['g_classical'] = 'missing'; continue
    r.update(s=s[0], s_m=sm[0], sF2=s[2], sF3=s[3], sF2_m=sm[2], sF3_m=sm[3], sig_abs=sg[2],
             g_classical=gen(max(vals + [sg[2]]), r['mu']))
with open(f'{HERE}/linkinfo_compare_all.csv', 'w', newline='') as fh:
    keys = list(dict.fromkeys(k for r in rows for k in r))
    w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(rows)
print(f'{len(rows)} oriented links compared;', dict(c))
for r in sorted(flag, key=lambda r: (r['status'], r['name'])):
    gc = r['g_classical']
    print(f"{r['status']:9} {r['name']:18} mu {r['mu']} graph {'conn' if r['linking_graph_connected'] else 'DISC'} | LinkInfo {r['LinkInfo_g4']:6}"
          f" | ours g>={r['g_ref']} (sc {r['sc']} scp {r['scp']} sc_m {r['sc_m']} scp_m {r['scp_m']}) | classical g>={gc}"
          + ('  <- only our invariant' if gc != 'missing' and r['g_ref'] > gc else ''))
