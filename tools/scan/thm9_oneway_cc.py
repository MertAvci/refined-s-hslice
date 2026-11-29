"""One-way rule on crossing changes (item 2, user's go 27 Nov 2026).
For every -2-side crossing change in the slice hunt (thm9_slice_hunt.csv, side 'danger': 48,711 changes of the 7,148
knots up to 15 crossings with s = 0 and a non-constant pair) the one-way rule predicts that s~c does not rise: a
positive change of a knot with first entry a = -2 gives a knot K' with first entry a' <= a; a negative change of a knot
with second entry b = 2 gives b' >= b (the same statement for the mirrors). The slice hunt stopped almost all of these
changes with the signature, so their s~c was never computed.
Method: K' is rebuilt exactly as in the slice hunt (table diagram, same crossing; its signature must equal the hunt's),
identified with SnapPy, and its pair read from thm9_small_pairs.csv (every knot up to 15 crossings). SnapPy cannot tell
K' from its mirror, so the signature decides (mirroring flips its sign; sigma(K') != 0 for every change the signature
stopped). Rows this cannot settle (no table name, sigma = 0, errors) go to KnotJob, with a random sample of 300
table-settled rows as a check of the lookup: thm9_oneway_cc_knotjob.csv, for sc_check.py ... 2g 20 minus2 4.
Usage: thm9_oneway_cc.py scan WORKERS [LIMIT]   |   thm9_oneway_cc.py report"""
import csv, json, os, random, re, sys, time, multiprocessing as mp
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
PAIRS, HUNT = f'{HERE}/thm9_small_pairs.csv', f'{HERE}/thm9_slice_hunt.csv'
OUT, KJ = f'{HERE}/thm9_oneway_cc.csv', f'{HERE}/thm9_oneway_cc_knotjob.csv'
HT = re.compile(r'^K\d+[an]\d+$')
FIELDS = ['knot', 'crossings', 'sc_K', 'minus_sc_mK', 'crossing', 'sign', 'sigma_changed', 'regen', 'id', 'orient',
          's_changed', 'a_changed', 'b_changed', 'rule', 'method', 'changed_PD']
_G = {}


def init():
    import warnings; warnings.filterwarnings('ignore')
    _G['pairs'] = {r['knot']: (int(r['s_Q']), int(r['sc_K']), int(r['minus_sc_mK'])) for r in csv.DictReader(open(PAIRS))}
    _G['sig'] = {}


def sigma(pd):
    import spherogram
    from cc_scan import signature
    V = [list(map(int, row)) for row in spherogram.Link(pd).seifert_matrix()]
    return signature([[V[i][j] + V[j][i] for j in range(len(V))] for i in range(len(V))])


def table_sigma(name):
    if name not in _G['sig']:
        import snappy
        from cc_scan import consecutive_pd
        _G['sig'][name] = sigma(consecutive_pd(snappy.Link(name))[0])
    return _G['sig'][name]


def rule(sign, a, b, a2, b2):
    return 'holds' if (a2 <= a if sign == '+' else b2 >= b) else 'FAILS'


def one(job):
    import snappy, spherogram
    from cc_scan import consecutive_pd
    name, cr, a, b, rows = job
    pd, n2 = consecutive_pd(snappy.Link(name))
    pos = [(y - w) % n2 == 1 for x, y, z, w in pd]
    out = []
    for i, sign, hunt_sig in rows:
        x, y, z, w = pd[i]
        new = pd[:i] + [(w, x, y, z) if pos[i] else (y, z, w, x)] + pd[i + 1:]
        r = dict.fromkeys(FIELDS, '')
        r.update(knot=name, crossings=cr, sc_K=a, minus_sc_mK=b, crossing=i, sign=sign, changed_PD=json.dumps(new))
        try:
            s1 = sigma(new); r['sigma_changed'] = s1
            same_sign = ('+' if pos[i] else '-') == sign
            r['regen'] = 'ok' if same_sign and (hunt_sig is None or hunt_sig == s1) else 'MISMATCH'
            U = spherogram.Link(new); U.simplify('global')
            names = [m.name() for m in U.exterior().identify()] if len(U.crossings) else ['unknot']
            r['id'] = '/'.join(names) or '-'
            ht = [n for n in names if n == 'unknot' or (HT.match(n) and n in _G['pairs'])]
            if ht and r['regen'] == 'ok':
                T, o = ht[0], ''
                if T == 'unknot':
                    s2, a2, b2, o = 0, 0, 0, 'unknot'
                else:
                    sT = table_sigma(T); s, p, q = _G['pairs'][T]
                    if s1 != 0 and s1 == sT: s2, a2, b2, o = s, p, q, 'same'
                    elif s1 != 0 and s1 == -sT: s2, a2, b2, o = -s, -q, -p, 'mirror'
                    else: o = 'sigma 0' if s1 == 0 else f'sigma mismatch ({s1} vs {sT})'
                r['orient'] = o
                if o in ('same', 'mirror', 'unknot'):
                    r.update(s_changed=s2, a_changed=a2, b_changed=b2, rule=rule(sign, a, b, a2, b2), method='table')
        except Exception as e:
            r['id'] = f'error: {type(e).__name__}: {e}'[:80]
        if not r['method']: r['method'] = 'knotjob'
        out.append(r)
    return out


def scan(workers, limit):
    jobs, meta = defaultdict(list), {}
    for h in csv.DictReader(open(HUNT)):
        if h['side'] != 'danger': continue
        m = re.match(r'sigma=(-?\d+)', h['detail']) if h['verdict'] == 'sig' else None
        jobs[h['knot']].append((int(h['crossing']), h['sign'], int(m.group(1)) if m else None))
        meta[h['knot']] = (int(h['crossings']), int(h['sc_K']), int(h['minus_sc_mK']))
    J = sorted(((k, *meta[k], v) for k, v in jobs.items()), key=lambda j: (j[1], j[0]))
    J = J[:limit] if limit else J
    n = sum(len(j[4]) for j in J); t = Counter(); done = 0
    print(time.strftime('%H:%M:%S'), f'{len(J)} knots, {n} crossing changes, {workers} workers', flush=True)
    with open(OUT, 'w', newline='') as fh, mp.get_context('spawn').Pool(workers, initializer=init) as pool:
        w = csv.DictWriter(fh, fieldnames=FIELDS); w.writeheader()
        for rows in pool.imap_unordered(one, J, chunksize=4):
            for r in rows:
                w.writerow(r); t[f"{r['method']}:{r['rule'] or 'pending'}"] += 1
            fh.flush(); done += len(rows)
            if done % 2000 < len(rows) or done == n:
                print(time.strftime('%H:%M:%S'), f'{done}/{n}', dict(t), flush=True)
    R = list(csv.DictReader(open(OUT)))
    kj = [r for r in R if r['method'] == 'knotjob']
    sample = random.Random(1).sample([r for r in R if r['method'] == 'table'], min(300, sum(r['method'] == 'table' for r in R)))
    with open(KJ, 'w', newline='') as fh:
        w = csv.writer(fh); w.writerow(['knot', 'side', 'arc', 'verdict', 'sc_minus2_side', 'hunt_verdict', 'twisted_PD'])
        for r in kj + sample:
            w.writerow([r['knot'], r['sign'], f"c{r['crossing']}", 'open', 'True', r['method'], r['changed_PD']])
    print(time.strftime('%H:%M:%S'), f'scan done; {len(kj)} rows for KnotJob + {len(sample)} check rows -> {KJ}', flush=True)


def report():
    R = list(csv.DictReader(open(OUT)))
    res = KJ.replace('.csv', '_sc_minus2.csv')
    K = {(r['knot'], r['arc']): r for r in csv.DictReader(open(res))} if os.path.exists(res) else {}
    final, check = Counter(), Counter()
    for r in R:
        k = K.get((r['knot'], f"c{r['crossing']}"))
        a, b = int(r['sc_K']), int(r['minus_sc_mK'])
        if r['method'] == 'table':
            final[(r['rule'], 'informative' if r['s_changed'] == '0' else f"s(K')={r['s_changed']}")] += 1
            if k and k['sc_K'] != '':
                check['agrees' if (k['sc_K'], k['minus_sc_mK']) == (r['a_changed'], r['b_changed']) else 'DISAGREES'] += 1
        elif k and k['sc_K'] != '':
            final[(rule(r['sign'], a, b, int(k['sc_K']), int(k['minus_sc_mK'])), 'knotjob')] += 1
        else:
            final[('pending', k['verdict'] if k else 'not run')] += 1
    print('rows:', len(R), '| regen mismatches:', sum(r['regen'] == 'MISMATCH' for r in R),
          '| orientation:', dict(Counter(r['orient'] or '-' for r in R)))
    for key, v in sorted(final.items()): print('  ', key, v)
    print('KnotJob check of the table lookup:', dict(check))
    fails = [r for r in R if r['rule'] == 'FAILS']
    for r in fails[:20]: print('   FAILS:', r['knot'], r['crossing'], r['sign'], r['id'], r['orient'], r['a_changed'], r['b_changed'])


if __name__ == '__main__':
    sys.path.insert(0, HERE)
    if sys.argv[1] == 'scan':
        scan(int(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else None)
    else:
        report()
