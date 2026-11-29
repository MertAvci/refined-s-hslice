"""Our refined 4-ball genus bound against LinkInfo's smooth four-genus, for every oriented link in LinkInfo (29 Nov 2026).
LinkInfo data: database_knotinfo 2026.11.2 (downloads/database_knotinfo_2026-11-29; KnotInfo/LinkInfo by Livingston
and Moore), read as data only. For each oriented link, on LinkInfo's own PD (so orientation and chirality are theirs):
  s~c, s~c+ of L and of its mirror at component 0 (clean-room program khi.jar),
  refined bound B = max(s~c+(L), -s~c(L), s~c+(mirror), -s~c(mirror)) <= 1 - chi(F) for a connected surface F in B^4,
  genus bound g_ref = ceil((B - mu + 1)/2).
LinkInfo's four-genus for a link is "the minimum genus of a smooth surface embedded in the 4-ball with boundary the
link"; it does not say connected. We compare only where the linking graph (components joined when lk != 0) is
connected. (Correction, 29 Nov 2026 evening: the reason first given here, that then every such surface is
connected, is wrong: a surface can split along a set of components with total linking number zero. The filter
is not needed: tubing the pieces of a surface together keeps its genus, so the two notions agree for every link.)
Checks: VALIDATION g_ref <= LinkInfo's upper bound (a violation means a bug or a gap); NEW g_ref > LinkInfo's lower
bound; SETTLED g_ref == upper bound > lower bound.
Output tools/links/linkinfo_compare.csv. Usage: linkinfo_compare.py [THREADS=8]"""
import ast, csv, json, math, os, re, subprocess, sys
from collections import Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.expanduser('~/spc4-lab/tools/scan'))
import snappy
from link_explore import to_cr, JAVA, KHI, HERE
from stage4_data import validate, fmt

SRC = os.path.expanduser('~/spc4-lab/downloads/database_knotinfo_2026-11-29/unpacked/database_knotinfo/csv_data/'
                         'linkinfo_data_complete.csv')
RUN = os.path.expanduser('~/spc4-lab/runs/linkinfo_compare')


def interval(v):
    v = v.strip()
    if re.fullmatch(r'-?\d+', v):
        return int(v), int(v)
    m = re.fullmatch(r'\[\s*(\d+)\s*,\s*(\d+)\s*\]', v)
    return (int(m.group(1)), int(m.group(2))) if m else None


def linked_graph_connected(lk):
    n = len(lk); seen, stack = {0}, [0]
    while stack:
        i = stack.pop()
        for j in range(n):
            if j not in seen and lk[i][j] != 0:
                seen.add(j); stack.append(j)
    return len(seen) == n


if __name__ == '__main__':
    threads = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    os.makedirs(RUN, exist_ok=True)
    csv.field_size_limit(10 ** 9)
    rows = list(csv.DictReader(open(SRC, encoding='utf-8', errors='replace'), delimiter='|'))
    meta, lines, bad = {}, [], 0
    for r in rows:
        name = r['name']
        if not name.startswith('L'):
            continue
        try:
            pd = [tuple(x) for x in ast.literal_eval(r['pd_notation_vector'].replace('{', '[').replace('}', ']'))]
            cr, comps = to_cr(snappy.Link(pd)); validate(cr, comps)
            lk = ast.literal_eval(r['linking_matrix'].replace('{', '[').replace('}', ']'))
        except Exception as e:
            bad += 1; continue
        tag = 'LI_' + re.sub(r'[^A-Za-z0-9]', '_', name)
        meta[tag] = dict(name=name, mu=len(comps), g4=r['smooth_four_genus'], g4top=r['topological_four_genus'],
                         interval=interval(r['smooth_four_genus']), connected=linked_graph_connected(lk))
        lines.append(fmt(tag, cr, comps, comps[0][0]))
    print(f'{len(meta)} oriented links read, {bad} unreadable', flush=True)
    open(f'{RUN}/based.txt', 'w').write('\n'.join(lines) + '\n')
    with open(f'{RUN}/khi_out.jsonl', 'w') as fh:
        subprocess.run([JAVA, '-Xmx10g', '-jar', KHI, f'--threads={threads}', '--deep', '--no-cancel-max=10',
                        f'--log={RUN}/khi.log', 'based.txt'], cwd=RUN, stdout=fh, stderr=subprocess.DEVNULL)
    out, c = [], Counter()
    for l in open(f'{RUN}/khi_out.jsonl'):
        j = json.loads(l)
        m = meta.get(j.get('name'))
        if m is None or 'error' in j:
            c['khi error'] += 1; continue
        B = max(j['scp'], -j['sc'], j['scp_mirror'], -j['sc_mirror'])
        g = max(0, math.ceil((B - m['mu'] + 1) / 2))
        iv = m['interval']
        row = dict(m, sc=j['sc'], scp=j['scp'], sc_m=j['sc_mirror'], scp_m=j['scp_mirror'], B=B, g_ref=g)
        if iv is None:
            row['status'] = 'LinkInfo value unparsed'
        elif not m['connected']:
            row['status'] = 'linking graph disconnected (not compared)'
        elif g > iv[1]:
            row['status'] = 'VIOLATION: our bound exceeds LinkInfo upper bound'
        elif g > iv[0]:
            row['status'] = 'SETTLED: our bound equals the upper bound' if g == iv[1] else 'NEW: lower bound raised'
        else:
            row['status'] = 'consistent, nothing new'
        c[row['status']] += 1
        out.append(row)
    with open(f'{HERE}/linkinfo_compare.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
    print(dict(c))
    for r in out:
        if r['status'].startswith(('VIOLATION', 'SETTLED', 'NEW')):
            print(r['name'], r['mu'], 'LinkInfo', r['g4'], 'top', r['g4top'], '| sc', r['sc'], 'scp', r['scp'], 'sc_m', r['sc_m'],
                  'scp_m', r['scp_m'], '| g >=', r['g_ref'], '|', r['status'])
