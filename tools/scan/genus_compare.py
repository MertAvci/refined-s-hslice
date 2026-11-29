"""Which knots does the genus version of Theorem B obstruct that known invariants do not? (29 Nov 2026)

Genus version (our derivation, unchecked by an expert): if K bounds a null-homologous surface of genus g in a punctured
#^n CP^2, then s~c(K) >= -2g; in a punctured #^n CP^2-bar, s~c(mirror K) >= -2g. g = 0 is Theorem B.
Targets, from tools/scan/thm9_small_pairs.csv (KnotJob: s_Q, s~c(K), -s~c(mirror)):
  side CP2,    genus g >= 1: s = -2g and s~c(K) = s - 2       (s alone allows genus g; the genus version does not)
  side CP2bar, genus g >= 1: s = 2g  and s~c(mirror) = -s - 2
  and the 149 knots of thm9_every_n.csv (g = 0; side as there).
Known obstructions to such a surface for every n (only the n-independent side of each bound matters):
  - s over F2 and F3 [Ren24, Cor. 1.4, any field]: CP2 needs s_F >= -2g, CP2bar needs s_F <= 2g;
  - the even Sq^1 refinement [Ren25, Theorem: adjunction for s_+^{Sq1}]: CP2bar needs s_+(K) <= 2g; CP2 needs
    s_+(mirror) <= 2g, i.e. s_-(K) >= -2g. KnotJob -sqe prints (r_+, s_+, r_-, s_-) of K;
  - tau [Ozsvath-Szabo 2003]: CP2 needs tau >= -g, CP2bar needs tau <= g;
  - Levine-Tristram signatures (our reading, unchecked; standard convention sigma(RHT) = -2): CP2 needs sigma_w <= 2g,
    CP2bar needs sigma_w >= -2g, at every w that is not a root of the Alexander polynomial.
A knot is NEW if none of these rules out its side and genus.
Output tools/scan/genus_compare.csv. Usage: genus_compare.py [WORKERS=3]"""
import csv, os, re, subprocess, sys
import multiprocessing as mp
from collections import Counter
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from thm9_new_obstructions import lt_values
RUN = os.path.expanduser('~/spc4-lab/runs/genus_compare')
JAVA = '/opt/homebrew/opt/openjdk@25/bin/java'
KJ = os.path.expanduser('~/spc4-lab/tools/KnotJob/KnotJob.jar')
OUT = f'{HERE}/genus_compare.csv'


def targets():
    T = {}
    for r in csv.DictReader(open(f'{HERE}/thm9_small_pairs.csv')):
        s, a, b = int(r['s_Q']), int(r['sc_K']), -int(r['minus_sc_mK'])
        if s < 0 and s % 2 == 0 and a == s - 2:
            T[r['knot']] = ('CP2', -s // 2)
        elif s > 0 and s % 2 == 0 and b == -s - 2:
            T[r['knot']] = ('CP2bar', s // 2)
    for r in csv.DictReader(open(f'{HERE}/thm9_every_n.csv')):
        T[r['knot']] = (r['side'], 0)
    return T


def kj_batch(args):
    i, names = args
    import snappy
    f = f'batch{i}.txt'
    with open(f'{RUN}/{f}', 'w') as fh:
        for n in names:
            pd = snappy.Link(n).PD_code()
            fh.write(f'{n} = PD[' + ','.join('X[%d,%d,%d,%d]' % tuple(c) for c in pd) + ']\n')
    p = subprocess.run([JAVA, '-Xmx3g', '-jar', KJ, f, '-s0', '-s2', '-s3', '-sqe', '-nf'], cwd=RUN,
                       capture_output=True, text=True, timeout=7200)
    res, cur = {}, None
    for line in (p.stdout + p.stderr).splitlines():
        line = line.strip()
        if line in names:
            cur = line; res[cur] = {}
        elif cur and (m := re.match(r'S-Invariant mod (\d+)\s*:\s*(-?\d+)', line)):
            res[cur][f's{m.group(1)}'] = int(m.group(2))
        elif cur and (m := re.match(r'Even Sq\^1 Invariant\s*:\s*\((-?\d+),\s*(-?\d+),\s*(-?\d+),\s*(-?\d+)\)', line)):
            res[cur].update(r_plus=int(m.group(1)), s_plus=int(m.group(2)), r_minus=int(m.group(3)), s_minus=int(m.group(4)))
    out = {}
    for n in names:
        d = res.get(n, {})
        try:
            L = snappy.Link(n)
            _, vals, flags = lt_values(L.seifert_matrix())
            tau = L.knot_floer_homology()['tau']
        except Exception as e:
            vals, flags, tau = [], f'error {type(e).__name__}', None
        out[n] = dict(d, lt_min=min(vals) if vals else None, lt_max=max(vals) if vals else None, tau=tau, flags=flags)
    return out


def blocks(side, g, d):
    b = []
    if side == 'CP2':
        if any(d.get(k) is not None and d[k] < -2 * g for k in ('s2', 's3')): b.append('s_F')
        if d.get('s_minus') is not None and d['s_minus'] < -2 * g: b.append('Sq1')
        if d.get('tau') is not None and d['tau'] < -g: b.append('tau')
        if d.get('lt_max') is not None and d['lt_max'] > 2 * g: b.append('LT')
    else:
        if any(d.get(k) is not None and d[k] > 2 * g for k in ('s2', 's3')): b.append('s_F')
        if d.get('s_plus') is not None and d['s_plus'] > 2 * g: b.append('Sq1')
        if d.get('tau') is not None and d['tau'] > g: b.append('tau')
        if d.get('lt_min') is not None and d['lt_min'] < -2 * g: b.append('LT')
    return b


if __name__ == '__main__':
    os.makedirs(RUN, exist_ok=True)
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    T = targets()
    names = sorted(T)
    batches = [(i, names[i * 100:(i + 1) * 100]) for i in range((len(names) + 99) // 100)]
    print(f'{len(names)} knots in {len(batches)} batches; by (side, g): {dict(Counter(T.values()))}', flush=True)
    data = {}
    with mp.Pool(workers) as pool:
        for k, out in enumerate(pool.imap_unordered(kj_batch, batches), 1):
            data.update(out)
            print(f'batch {k}/{len(batches)} done', flush=True)
    rows, summary = [], Counter()
    for n in names:
        side, g = T[n]; d = data.get(n, {})
        b = blocks(side, g, d)
        missing = any(d.get(k) is None for k in ('s0', 's2', 's3', 's_plus', 's_minus', 'tau', 'lt_min', 'lt_max'))
        rows.append(dict(knot=n, side=side, g=g, **{k: d.get(k) for k in ('s0', 's2', 's3', 'r_plus', 's_plus', 'r_minus',
                    's_minus', 'tau', 'lt_min', 'lt_max', 'flags')}, blocked_by=';'.join(b),
                    NEW=(not b and not missing), missing=missing))
        summary[(side, g, 'total')] += 1
        summary[(side, g, 'NEW' if (not b and not missing) else ('missing' if missing else 'blocked'))] += 1
        for x in b: summary[(side, g, 'by ' + x)] += 1
    with open(OUT, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    for key in sorted(summary):
        print(key, summary[key])
