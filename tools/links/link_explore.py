"""Link exploration, question 1 (29 Nov 2026): how much do s~c and s~c+ of based links say about surfaces bounded by
links, beyond Rasmussen's s (Beliakova-Wehrli normalization, KnotJob -s0)?

Bounds (our derivation from Theorem 4.1 and the proof of Theorem 6.9; unchecked by an expert). For an oriented link L,
a marked component k and a connected surface F with boundary L:
  (B4)       F in B^4:                          chi(F) <= 1 - s~c+(L,k)  and  chi(F) <= 1 + s~c(L,k)
  (CP2bar)   F null-homologous in a punctured #^n CP2-bar (any n):   chi(F) <= 1 - s~c+(L,k)
  (CP2)      F null-homologous in a punctured #^n CP2 (any n):       chi(F) <= 1 - s~c+(mirror L, k)
  Classical counterparts: |s(L)| <= 1 - chi(F) in B^4 [Beliakova-Wehrli]; s(L) <= 1 - chi(F) in #^n CP2-bar and
  -s(L) <= 1 - chi(F) in #^n CP2 [Ren24, Cor. 1.4].
Since s~c <= s <= s~c+ (Lemma 3.3 for links), the refined bound is better by exactly 2 when s~c+(L,k) = s(L) + 2
(CP2bar side), s~c+(mirror,k) = -s(L) + 2 (CP2 side), or, in B^4 only, s~c(L,k) = s(L) - 2 or s~c(mirror,k) = -s(L) - 2.

Data: every prime link with 2 to 11 crossings in SnapPy's table (names L<c><a|n><i>), every orientation up to global
reversal, every marked component. s~c, s~c+ (and the mirror's) from the independent implementation (khi.jar, stage 4,
SHA-256 d39dfa11...), s from KnotJob. Output tools/links/link_explore.csv and a summary.
Usage: link_explore.py [MAXC=11] [THREADS=6]"""
import csv, itertools, json, os, re, subprocess, sys
from collections import Counter, defaultdict
sys.path.insert(0, os.path.expanduser('~/spc4-lab/tools/scan'))
import snappy
from stage4_data import relabel, reverse, validate, fmt

HERE = os.path.dirname(os.path.abspath(__file__))
RUN = os.path.expanduser('~/spc4-lab/runs/link_explore')
JAVA = '/opt/homebrew/opt/openjdk@25/bin/java'
KHI = os.path.expanduser('~/spc4-lab/independent/delivery_stage4_2026-11-28/khi.jar')
KJ = os.path.expanduser('~/spc4-lab/tools/KnotJob/KnotJob.jar')


def link_names(maxc):
    for c in range(2, maxc + 1):
        for t in 'an':
            i = 1
            while True:
                name = f'L{c}{t}{i}'
                try:
                    L = snappy.Link(name)
                except Exception:
                    break
                yield name, L
                i += 1


def to_cr(L):
    """SnapPy PD (edges numbered consecutively along each component) -> (crossings with incoming over-edge, comps)."""
    pd = [tuple(x) for x in L.PD_code()]
    lens = [len(c) for c in L.link_components]
    comps, start = [], 0
    for n in lens:
        comps.append(list(range(start, start + n))); start += n
    succ = {}
    for c in comps:
        for t, e in enumerate(c):
            succ[e] = c[(t + 1) % len(c)]
    comp_of = {e: i for i, c in enumerate(comps) for e in c}
    cr = []
    for (a, b, c, d) in pd:
        if succ[b] == d and succ[d] == b:
            # a component with two edges: the labels do not fix its direction (review REVIEW_links_v1.md, M4); take
            # it from a crossing where the component passes under (a -> c): the edge leaving there ends here
            ce = set(comps[comp_of[b]])
            oi = next((y[2] for y in pd if y[0] in ce and y[2] in (b, d)), b)
        else:
            oi = b if succ[b] == d else d
        cr.append([a, b, c, d, oi])
    cr, comps = relabel(cr, comps)
    check_signs(cr, comps)
    return cr, comps


def check_signs(cr, comps):
    """Guard (review M5): our crossing signs (positive iff the over-strand enters at slot 3) must match spherogram's
    reading of the same PD: equal writhe and equal linking numbers. Skipped for links with a two-edge component, where
    spherogram's label-based orientation is ambiguous."""
    if any(len(c) <= 2 for c in comps):
        return
    K = snappy.Link([tuple(x[:4]) for x in cr])
    comp_of = {e: i for i, c in enumerate(comps) for e in c}
    signs = [1 if x[4] == x[3] else -1 for x in cr]
    lk = {}
    for x, sg in zip(cr, signs):
        i, j = comp_of[x[0]], comp_of[x[4]]
        if i != j:
            lk[frozenset((i, j))] = lk.get(frozenset((i, j)), 0) + sg
    mine = sorted(v // 2 for v in lk.values() if v)
    M = K.linking_matrix(); n = len(M)
    theirs = sorted(M[i][j] for i in range(n) for j in range(i + 1, n) if M[i][j])
    assert sum(signs) == sum(c.sign for c in K.crossings) and mine == theirs, 'orientation mismatch with spherogram'


def lines_for(name, L):
    cr, comps = to_cr(L)
    validate(cr, comps)
    m = len(comps)
    out = []
    for r in range(m):
        for flip in itertools.combinations(range(1, m), r):
            cr2, comps2 = reverse(cr, comps, list(flip)) if flip else (cr, comps)
            validate(cr2, comps2)
            o = 'o' + ''.join(map(str, flip)) if flip else 'o'
            pdline = f"{name}_{o} = PD[{','.join('X[%d,%d,%d,%d]' % tuple(x[:4]) for x in cr2)}]"
            out.append(('s', f'{name}_{o}', pdline))
            for k in range(m):
                out.append(('khi', f'{name}_{o}_b{k}', fmt(f'{name}_{o}_b{k}', cr2, comps2, comps2[k][0])))
    return out


if __name__ == '__main__':
    maxc = int(sys.argv[1]) if len(sys.argv) > 1 else 11
    threads = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    os.makedirs(RUN, exist_ok=True)
    khi_lines, s_lines, comps_of = [], [], {}
    for name, L in link_names(maxc):
        for kind, key, line in lines_for(name, L):
            (khi_lines if kind == 'khi' else s_lines).append(line)
        comps_of[name] = len(L.link_components)
    print(f'{len(comps_of)} links, {len(s_lines)} oriented links, {len(khi_lines)} based oriented links', flush=True)
    open(f'{RUN}/links.txt', 'w').write('\n'.join(khi_lines) + '\n')
    open(f'{RUN}/oriented.txt', 'w').write('\n'.join(s_lines) + '\n')
    # s from KnotJob
    p = subprocess.run([JAVA, '-Xmx4g', '-jar', KJ, 'oriented.txt', '-s0', '-nf'], cwd=RUN, capture_output=True, text=True)
    s_of, cur = {}, None
    names = {l.split(' = ')[0] for l in s_lines}
    for line in (p.stdout + p.stderr).splitlines():
        line = line.strip()
        if line in names: cur = line
        elif cur and (m := re.match(r'S-Invariant mod 0\s*:\s*(-?\d+)', line)): s_of[cur] = int(m.group(1))
    print(f's computed for {len(s_of)} of {len(names)} oriented links', flush=True)
    # s~c, s~c+ from the independent implementation
    with open(f'{RUN}/out.jsonl', 'w') as fh:
        subprocess.run([JAVA, '-Xmx12g', '-jar', KHI, f'--threads={threads}', '--deep', '--no-cancel-max=10',
                        f'--log={RUN}/khi.log', 'links.txt'], cwd=RUN, stdout=fh, stderr=subprocess.DEVNULL)
    rows = []
    for l in open(f'{RUN}/out.jsonl'):
        j = json.loads(l)
        if 'error' in j:
            rows.append(dict(name=j.get('name'), error=j['error'])); continue
        base = j['name'].rsplit('_b', 1)[0]
        link = base.rsplit('_o', 1)[0]
        s = s_of.get(base)
        r = dict(name=j['name'], link=link, oriented=base, components=comps_of.get(link), crossings=j.get('crossings'),
                 s=s, sc=j['sc'], scp=j['scp'], rz=j['rz'], sc_m=j['sc_mirror'], scp_m=j['scp_mirror'],
                 rz_m=j['rz_mirror'], route=j.get('route'), xy_agree=j.get('xy_agree'))
        if s is not None:
            r['gain_CP2bar'] = r['scp'] - s          # 2 = refined bound better in #^n CP2-bar and B^4
            r['gain_CP2'] = r['scp_m'] + s           # 2 = better in #^n CP2 and B^4 (mirror of L)
            r['gain_B4_down'] = s - r['sc']          # 2 = s~c(L,k) gives a better B^4 bound from below
            r['gain_B4_down_m'] = -s - r['sc_m']
            r['sandwich_ok'] = r['sc'] <= s <= r['scp'] and r['sc_m'] <= -s <= r['scp_m']
        rows.append(r)
    keys = sorted({k for r in rows for k in r}, key=lambda k: list(rows[0]).index(k) if k in rows[0] else 99)
    with open(f'{HERE}/link_explore.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(rows)
    ok = [r for r in rows if 'error' not in r and r.get('s') is not None]
    print(f'{len(rows)} result rows, {len(ok)} usable, errors {sum("error" in r for r in rows)}; '
          f'sandwich s~c <= s <= s~c+ (both L and mirror) holds on {sum(r["sandwich_ok"] for r in ok)} of {len(ok)}')
    for side in ('gain_CP2bar', 'gain_CP2', 'gain_B4_down', 'gain_B4_down_m'):
        print(side, dict(Counter(r[side] for r in ok)))
    better = defaultdict(set)
    for r in ok:
        for side in ('gain_CP2bar', 'gain_CP2'):
            if r[side] > 0: better[side].add(r['oriented'])
        if r['gain_B4_down'] > 0 or r['gain_B4_down_m'] > 0: better['B4_down'].add(r['oriented'])
    for side, v in better.items():
        print(f'{side}: {len(v)} oriented links improved; first: {sorted(v)[:8]}')
    dep = Counter()
    by_oriented = defaultdict(list)
    for r in ok: by_oriented[r['oriented']].append(r)
    for o, rs in by_oriented.items():
        dep['scp depends on component' if len({r['scp'] for r in rs}) > 1 else 'scp same for all components'] += 1
        dep['sc depends on component' if len({r['sc'] for r in rs}) > 1 else 'sc same for all components'] += 1
    print(dict(dep))
