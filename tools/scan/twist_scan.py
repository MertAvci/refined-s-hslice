"""Generalized-twist scan for Conjecture A (H-slice in some #nCP^2 => s~c >= 0).

A ring around k strands of a knot J, half running each way (linking number 0), bounds a disk.  A right-handed full
twist of those strands turns J into J'.  If J' is slice, J is H-slice in CP^2 (blow-up trick, Nakamura Lemma 2.8).
A positive-to-negative crossing change is the 2-strand case.  On the side of a knot with s~c = -2, Conjecture A says
no such J' is slice.

Rings come from arcs in the diagram plane that cross k edges through distinct faces; the twist is the braid
(s1 s2 ... s_{k-1})^k inserted along the arc.  A right-handed twist keeps the signature or lowers it by 2 (spherogram's
Seifert-matrix convention, where the right-handed trefoil has sigma = +2); any other change is reported as BUG.

Results are saved after every knot; rerunning the same command resumes where it stopped.
Usage: python twist_scan.py OUT.csv [STRANDS=4] [WORKERS=6] [LIMIT]
       python twist_scan.py --calibrate"""
import bz2, csv, json, os, sys, time, multiprocessing as mp
from collections import Counter
from math import isqrt
import spherogram, sympy
from cc_scan import DATA, T, signature, det_int, fox_milnor_ok, consecutive_pd, alexander

HEADER = ['knot', 'CLS_red', 'side', 'sc_minus2_side', 'strands', 'arc', 'dsigma', 'verdict', 'detail', 'twisted_PD']


def sigma_of(L):
    V = [list(map(int, r)) for r in L.seifert_matrix()]
    return signature([[V[i][j] + V[j][i] for j in range(len(V))] for i in range(len(V))])


def structure(pd, n2):
    """Where each edge label leaves/arrives, and the faces on its left and right."""
    out_slot, in_slot = {}, {}
    for x, (a, b, c, d) in enumerate(pd):
        in_slot[a], out_slot[c] = (x, 0), (x, 2)
        if (b - d) % n2 == 1: in_slot[d], out_slot[b] = (x, 3), (x, 1)
        else: in_slot[b], out_slot[d] = (x, 1), (x, 3)
    partner = {}
    for lab in out_slot: partner[out_slot[lab]], partner[in_slot[lab]] = in_slot[lab], out_slot[lab]
    face_of, nf = {}, 0                       # corner (x, p) = sector between slots p and p+1 of crossing x
    for x in range(len(pd)):
        for p in range(4):
            cur = (x, p)
            if cur in face_of: continue
            while cur not in face_of:
                face_of[cur] = nf
                cur = partner[(cur[0], (cur[1] + 1) % 4)]
            nf += 1
    assert nf == len(pd) + 2, f'{nf} faces for {len(pd)} crossings'
    left = {lab: face_of[s] for lab, s in out_slot.items()}
    right = {lab: face_of[(s[0], (s[1] - 1) % 4)] for lab, s in out_slot.items()}
    return out_slot, in_slot, left, right, face_of, nf


def goeritz(pd, n2, eps=1):
    """(signature, determinant) from the Goeritz matrix: Gordon-Litherland, sigma = sign(G) - mu.
    eps fixes the incidence-sign convention; calibrated against spherogram's Seifert matrix."""
    _, _, left, right, face_of, nf = structure(pd, n2)
    nbr = [[] for _ in range(nf)]
    for lab in left: nbr[left[lab]].append(right[lab]); nbr[right[lab]].append(left[lab])
    color = [None] * nf; color[0] = 0; stack = [0]
    while stack:
        f = stack.pop()
        for g in nbr[f]:
            if color[g] is None: color[g] = 1 - color[f]; stack.append(g)
    white = [f for f in range(nf) if color[f] == 0]; idx = {f: i for i, f in enumerate(white)}
    m = len(white); G = [[0] * m for _ in range(m)]; mu = 0
    for x, (a, b, c, d) in enumerate(pd):
        odd = color[face_of[(x, 1)]] == 0                    # white corners sit at slots (1,2) and (3,0)
        eta = eps if odd else -eps
        i, j = idx[face_of[(x, 1 if odd else 0)]], idx[face_of[(x, 3 if odd else 2)]]
        if i != j: G[i][j] -= eta; G[j][i] -= eta
        if ((b - d) % n2 == 1) != odd: mu += eta             # type II crossing
    for i in range(m): G[i][i] = -sum(G[i][j] for j in range(m) if j != i)
    G = [row[1:] for row in G[1:]]
    return signature(G) - mu, abs(det_int(G))


def fast_classify(L, det):
    """For a twisted knot with sigma = 0: determinant, then knot Floer homology (unknot, Fox-Milnor, tau, epsilon)."""
    if isqrt(det) ** 2 != det: return 'det', f'det={det}'
    h = L.knot_floer_homology()
    if h['seifert_genus'] == 0: return 'UNKNOT', 'knot Floer homology of the unknot'
    r = h['ranks']; hi = max(a for a, _ in r); lo = min(a for a, _ in r)
    coef = [0] * (hi - lo + 1)
    for (a, mas), n in r.items(): coef[hi - a] += (-1) ** (mas % 2) * n
    while coef and coef[0] == 0: coef.pop(0)
    while coef and coef[-1] == 0: coef.pop()
    if coef[0] < 0: coef = [-c for c in coef]
    A = sympy.Poly(coef, T)
    if not fox_milnor_ok(A): return 'FM', str(A.as_expr())
    if h['tau'] != 0 or h['epsilon'] != 0: return 'HFK', f"tau={h['tau']} eps={h['epsilon']}"
    return 'open', f"det={det} alex={A.as_expr()} genus={h['seifert_genus']}"


def arcs(left, right, nf, k):
    """Balanced arcs crossing k edges through distinct faces, as lists of (edge label, crosses the arc right-to-left)."""
    adj = [[] for _ in range(nf)]
    for lab in left:
        if left[lab] != right[lab]:
            adj[left[lab]].append((lab, right[lab], True))
            adj[right[lab]].append((lab, left[lab], False))
    seen, res = set(), []

    def dfs(path, faces):
        if len(path) == k:
            labs = tuple(l for l, _ in path)
            key = min(labs, labs[::-1])
            if sum(1 if u else -1 for _, u in path) == 0 and key not in seen:
                seen.add(key); res.append(list(path))
            return
        for lab, F, up in adj[faces[-1]]:
            if F not in faces: dfs(path + [(lab, up)], faces + [F])

    for f in range(nf): dfs([], [f])
    return res


def twist(pd, n2, arc, out_slot, in_slot):
    """Insert a right-handed full twist of the strands crossing the arc (taken in order along it)."""
    k = len(arc); new = [list(q) for q in pd]; nxt = max(max(q) for q in pd) + 1
    cur, up, top = [], [], []
    for lab, goes_up in arc:                  # 'up' = crosses from the arc's right side (below) to its left (above)
        tail, head = out_slot[lab], in_slot[lab]
        low, high = (tail, head) if goes_up else (head, tail)
        new[low[0]][low[1]] = nxt; cur.append(nxt); nxt += 1
        top.append(high); up.append(goes_up)
    who = list(range(k))
    for j in [j for _ in range(k) for j in range(k - 1)]:
        bl, br, tl, tr = cur[j], cur[j + 1], nxt, nxt + 1; nxt += 2
        under = who[j + 1]                    # bottom-left -> top-right passes over: positive if both strands go up
        new.append([br, tr, tl, bl] if up[under] else [tl, bl, br, tr])
        cur[j], cur[j + 1] = tl, tr
        who[j], who[j + 1] = who[j + 1], who[j]
    assert who == list(range(k))
    for pos, (x, p) in enumerate(top): new[x][p] = cur[pos]
    return [tuple(q) for q in new]


def scan_side(pd, n2, k, keep_all_pd=False):
    L0 = spherogram.Link(pd); s0 = goeritz(pd, n2)[0]; w0 = sum(c.sign for c in L0.crossings)
    out_slot, in_slot, left, right, _, nf = structure(pd, n2)
    rows = []
    for arc in arcs(left, right, nf, k):
        new = twist(pd, n2, arc, out_slot, in_slot)
        ups = sum(u for _, u in arc); same = ups * (ups - 1) // 2 + (k - ups) * (k - ups - 1) // 2
        name = '-'.join(f"{l}{'u' if u else 'd'}" for l, u in arc)
        try:
            L = spherogram.Link(new)
            w = sum(c.sign for c in L.crossings)
            if len(L.link_components) != 1 or w != w0 + 2 * (same - ups * (k - ups)):
                rows.append((name, '', 'ERROR', f'components {len(L.link_components)} writhe {w0}->{w}', json.dumps(new))); continue
            s, dt = goeritz(*consecutive_pd(L)); ds = s - s0
            if ds not in (0, -2): v, det = 'BUG', f'sigma {s0} -> {s}'
            elif s != 0: v, det = 'sig', ''
            else: v, det = fast_classify(L, dt)
        except Exception as e:
            ds, v, det = '', 'ERROR', f'{type(e).__name__}: {e}'[:200]
        rows.append((name, ds, v, det, json.dumps(new) if keep_all_pd or v in ('open', 'UNKNOT', 'BUG', 'ERROR') else ''))
    return rows


def one(args):
    name, cls, pd_text, k = args
    K = spherogram.Link([tuple(x) for x in json.loads(pd_text)])
    sc_side = 'K' if cls == '(-2,0)' else 'mK'
    out = []
    for side, L in (('K', K), ('mK', K.mirror())):
        pd, n2 = consecutive_pd(L)
        out += [(name, cls, side, side == sc_side, k) + r for r in scan_side(pd, n2, k)]
    return name, out


def resume(out_path):
    """Knots already finished; drops rows of a knot that was cut off mid-write."""
    done = set(open(out_path + '.done').read().split()) if os.path.exists(out_path + '.done') else set()
    if os.path.exists(out_path):
        with open(out_path, newline='') as fh: rows = list(csv.reader(fh))
        tmp = out_path + '.tmp'
        with open(tmp, 'w', newline='') as fh:
            w = csv.writer(fh); w.writerow(HEADER); w.writerows(r for r in rows[1:] if r and r[0] in done)
        os.replace(tmp, out_path)
    return done


def summary(out_path):
    t, knots = Counter(), {}
    with open(out_path, newline='') as fh:
        for r in csv.DictReader(fh):
            t[(r['sc_minus2_side'], r['verdict'])] += 1
            if r['sc_minus2_side'] == 'True': knots.setdefault(r['knot'], 0); knots[r['knot']] += r['verdict'] != 'sig'
    for s, nm in (('True', 's~c = -2 side'), ('False', 's~c = 0 side')):
        print(f'{nm}: ' + ', '.join(f'{v}={n}' for (x, v), n in sorted(t.items()) if x == s))
    print(f'knots whose s~c = -2 side has a twist keeping sigma = 0: {sum(n > 0 for n in knots.values())} of {len(knots)}')


def calibrate():
    """Checks before trusting the scan: trefoils, and corner rings that must reproduce crossing changes."""
    T = spherogram.Link('3_1')
    for L in (T, T.mirror()):
        pd, n2 = consecutive_pd(L)
        w = sum(c.sign for c in spherogram.Link(pd).crossings)
        for k in (2, 4):
            rows = scan_side(pd, n2, k)
            print(f'trefoil writhe {w:+d}, {k} strands: {len(rows)} rings', dict(Counter(r[2] for r in rows)))

    def inv(pd):
        L = spherogram.Link(pd); h = L.knot_floer_homology()
        V = [list(map(int, r)) for r in L.seifert_matrix()]
        return sigma_of(L), str(alexander(V).as_expr()), h['tau'], h['total_rank']

    names = [r['name'] for r in csv.DictReader(open(os.path.join(DATA, 'sc_nonzero.csv')))][:3]
    with bz2.open(os.path.join(DATA, 'PD_codes.csv.bz2'), 'rt') as fh:
        pds = {r['name']: r['PD_code'] for r in csv.DictReader(fh) if r['name'] in names}
    ok = bad = 0
    for nm in names:
        K = spherogram.Link([tuple(x) for x in json.loads(pds[nm])])
        for L in (K, K.mirror()):
            pd, n2 = consecutive_pd(L)
            out_slot, in_slot, left, right, face_of, _ = structure(pd, n2)
            for x, (a, b, c, d) in enumerate(pd):
                if (b - d) % n2 != 1: continue
                changed = inv(pd[:x] + [(d, a, b, c)] + pd[x + 1:])
                for p in (0, 2):              # rings around the two corners where the crossing's strands run opposite ways
                    faces = [face_of[(x, (p - 1) % 4)], face_of[(x, p)], face_of[(x, p + 1)]]
                    if len(set(faces)) < 3: continue
                    arc = [(pd[x][p], left[pd[x][p]] == faces[0]), (pd[x][p + 1], left[pd[x][p + 1]] == faces[1])]
                    assert sum(1 if u else -1 for _, u in arc) == 0, 'corner ring not balanced'
                    same = inv(twist(pd, n2, arc, out_slot, in_slot)) == changed
                    ok += same; bad += not same
    print(f'corner rings reproducing the crossing change: {ok} match, {bad} differ')


if __name__ == '__main__':
    if sys.argv[1] == '--calibrate': calibrate(); sys.exit()
    out_path = sys.argv[1]; k = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else 6
    limit = int(sys.argv[4]) if len(sys.argv) > 4 else None
    knots = {r['name']: r['CLS_red'] for r in csv.DictReader(open(os.path.join(DATA, 'sc_nonzero.csv')))}
    jobs = []
    with bz2.open(os.path.join(DATA, 'PD_codes.csv.bz2'), 'rt') as fh:
        for r in csv.DictReader(fh):
            if r['name'] in knots: jobs.append((r['name'], knots[r['name']], r['PD_code'], k))
    jobs = jobs[:limit] if limit else jobs
    done = resume(out_path)
    todo = [j for j in jobs if j[0] not in done]
    print(f'{len(jobs)} knots, {len(done)} already done, {len(todo)} to go; {k} strands', flush=True)
    new_file = not os.path.exists(out_path)
    tally, t0 = Counter(), time.time()
    with open(out_path, 'a', newline='') as fh, open(out_path + '.done', 'a') as dfh, \
            mp.get_context('fork').Pool(workers) as pool:
        w = csv.writer(fh)
        if new_file: w.writerow(HEADER)
        for i, (name, rows) in enumerate(pool.imap_unordered(one, todo, chunksize=1), 1):
            w.writerows(rows); fh.flush(); os.fsync(fh.fileno())
            dfh.write(name + '\n'); dfh.flush(); os.fsync(dfh.fileno())
            for r in rows: tally[(r[7], r[3])] += 1
            if i % 25 == 0 or i == len(todo):
                print(f'{i}/{len(todo)} knots, {time.time() - t0:.0f}s: ' +
                      ', '.join(f'{v}{"*" if s else ""}={n}' for (v, s), n in sorted(tally.items())), flush=True)
    print('(* = on the s~c = -2 side)')
    summary(out_path)
