"""Sharp-window Whitehead tests, run 2 (28 Nov 2026): the companions drawn narrow.

Run 1 (whitehead_window.py) used snappy's braid words. A doubled n-strand braid closure is 4n strands wide, and
snappy's words for most 8-9 crossing knots have 3-8 strands, so KnotJob timed out (900 s) from about 36 crossings on.
Run 1 was stopped after 19 companions (whitehead_window.csv).

Run 2 draws every 2-bridge companion as an alternating 4-plat: a continued fraction with an odd number of positive
terms; cups (0,1),(2,3); twists on the middle pair and the left pair in turn; caps. Its double is 8 strands wide, like
the doubled 2-strand braids that ran in seconds. T(2,n) keeps snappy's 2-strand braid. The 3-bridge knots (doubles at
least 12 strands wide) are listed and left for a separate run.

Identification of each plat: its exterior is isometric to the exterior of snappy's diagram for the name, and the sign
of the cusp maps of the isometries fixes the chirality (+1: the same knot; only -1: the mirror, so the plat is
mirrored). tau of the plat must equal tau of snappy's diagram.
Window per companion: t* = first t with s(D) = 0, found by walking from 3 tau(K); then t*-1, and t = t*, t*+1, ...
until two consecutive pairs (0,0) (at most t*+10).
Checks on every double: det = |4t+1| (framing); knot Floer genus 1 and tau = Hedden's value (positive clasp,
chirality). Output tools/scan/whitehead_window_plats.csv. Usage: whitehead_window_plats.py [WORKERS=3]"""
import csv, itertools, os, re, sys, time
import multiprocessing as mp
import snappy

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from whitehead_double import Slices
from whitehead_family import hfk, knotjob
from whitehead_window import det_mod, P
from cc_scan import consecutive_pd

RUN = os.path.expanduser('~/spc4-lab/runs/whitehead_window_plats')
OUT = f'{HERE}/whitehead_window_plats.csv'
F = ['companion', 'diagram', 'tau_K', 't', 'crossings', 'det_ok', 'genus', 'tau', 'tau_expected', 's', 'pair',
     'refined', 'sharp', 'theorem9', 'note', 'seconds']
FLIP = {'BL': 'BR', 'BR': 'BL'}


def plat_moves(cf):
    mv = [('b', 0), ('b', 2)]
    for k, a in enumerate(cf):
        mv += [('x', 1, 'BL') if k % 2 == 0 else ('x', 0, 'BR')] * a
    return mv + [('d', 2), ('d', 0)]


def braid_moves(word, n):
    return ([('b', i) for i in range(n)] + [('x', abs(g) - 1, 'BL' if g > 0 else 'BR') for g in word]
            + [('d', i) for i in reversed(range(n))])


def mirror(mv):
    return [(m[0], m[1], FLIP[m[2]]) if m[0] == 'x' else m for m in mv]


def realize(mv):
    D = Slices()
    for m in mv:
        if m[0] == 'b':
            D.birth(m[1])
        elif m[0] == 'd':
            D.death(m[1])
        else:
            D.cross(m[1], m[2])
    pd, comps = D.pd()
    return snappy.Link(pd), comps


def double(mv, e, t):
    """Positive-clasped Whitehead double D+(K, t) of the diagram mv, whose blackboard framing is its writhe e.
    For braid moves this is exactly whitehead_twisted.double."""
    D, extra, started = Slices(), t - e, False
    for m in mv:
        if m[0] == 'b':
            D.birth(2 * m[1]); D.birth(2 * m[1] + 1)
            continue
        if not started:                                   # clasp and t - e full twists on band 0, after the cups
            started = True
            D.birth(1); D.cross(0, 'BL'); D.cross(2, 'BL'); D.death(1)
            for _ in range(2 * abs(extra)):
                D.cross(0, 'BL' if extra > 0 else 'BR')
        if m[0] == 'd':
            D.death(2 * m[1] + 1); D.death(2 * m[1])
        else:
            p = 2 * m[1]
            for i in (p + 1, p, p + 2, p + 1):
                D.cross(i, m[2])
    pd, comps = D.pd()
    return snappy.Link(pd), comps


def volume(M):
    try:
        return float(M.volume())
    except Exception:
        return 0.0


def companions():
    """Name -> (description, moves) for every 2-bridge knot up to 9 crossings, in snappy's chirality."""
    names = []
    for c in range(3, 10):
        for i in range(1, 200):
            try:
                L = snappy.Link(f'{c}_{i}')
            except Exception:
                break
            names.append((f'{c}_{i}', c, L))
    found, target = {}, {}
    for name, c, L in names:
        w = L.braid_word()
        if max(abs(x) for x in w) == 1:                   # T(2, n): snappy's own 2-strand braid
            found[name] = ('braid ' + ' '.join(map(str, w)), braid_moves(w, 2))
        else:
            M = L.exterior()
            target[name] = (c, M, volume(M))
    for c in range(3, 10):
        for cuts in itertools.product((0, 1), repeat=c - 1):
            cf, a = [], 1
            for cut in cuts:
                if cut:
                    cf.append(a); a = 1
                else:
                    a += 1
            cf.append(a)
            if len(cf) % 2 == 0:
                continue
            mv = plat_moves(cf)
            K, comps = realize(mv)
            if comps != 1:
                continue
            M = K.exterior(); v = volume(M)
            if v < 1:
                continue
            for name, (cn, T, vt) in target.items():
                if name in found or cn != c or abs(v - vt) > 1e-6:
                    continue
                try:
                    isos = M.is_isometric_to(T, return_isometries=True)
                except Exception:
                    continue
                dets = {int(round(float(m[0, 0] * m[1, 1] - m[0, 1] * m[1, 0]))) for i in isos for m in i.cusp_maps()}
                if dets:
                    found[name] = ('plat ' + ' '.join(map(str, cf)), mv if 1 in dets else mirror(mv))
                    break
    return found, [n for n, _, _ in names if n not in found], {n: L for n, _, L in names}


def one(job):
    label, desc, mv = job
    K, _ = realize(mv)
    e = sum(c.sign for c in K.crossings)
    tK = hfk(K)[1]
    rows, done = [], {}

    def ev(t):
        if t in done:
            return done[t]
        t0 = time.time()
        W, comps = double(mv, e, t)
        V = W.seifert_matrix()
        S = [[V[i][j] + V[j][i] for j in range(len(V))] for i in range(len(V))]
        det_ok = det_mod(S) in ((4 * t + 1) % P, (-(4 * t + 1)) % P)
        g, tau = hfk(W) if comps == 1 else (None, None)
        tau_exp = 1 if t < 2 * tK else 0
        row = dict(companion=label, diagram=desc, tau_K=tK, t=t, crossings=len(W.crossings), det_ok=det_ok,
                   genus=g, tau=tau, tau_expected=tau_exp, note='')
        if comps == 1 and det_ok and g == 1 and tau == tau_exp:
            pd, _ = consecutive_pd(W)
            path = f"{RUN}/{re.sub(r'[^A-Za-z0-9]', '_', label)}_t{t}.txt"
            with open(path, 'w') as f:
                f.write('W = PD[' + ','.join('X[%d,%d,%d,%d]' % tuple(x) for x in pd) + ']\n')
            s, pair, note = knotjob(path, 900, '3g')
            row.update(s=s, pair=pair, note=note)
            if pair is not None and s is not None:
                row.update(refined=pair != (s, s), sharp=(s == 0 and pair != (0, 0)),
                           theorem9='pass' if pair[0] >= 0 else 'FAIL')
        else:
            row['note'] = 'CHECK FAILED'
        row['seconds'] = round(time.time() - t0)
        rows.append(row)
        done[t] = (row.get('s'), row.get('pair'))
        return done[t]

    t = 3 * tK
    s = ev(t)[0]
    if s is None:
        return rows
    step, moved = (1 if s == 2 else -1), False
    for _ in range(12):                                   # walk to the drop of s from 2 to 0
        s2 = ev(t + step)[0]
        if s2 is None:
            return rows
        if s2 != s:
            moved = True
            break
        t += step
    if not moved:
        rows[-1]['note'] = 'NO TRANSITION within 12 steps'
        return rows
    tstar = t + 1 if step == 1 else t                     # first t with s = 0
    ev(tstar - 1)
    zeros = 0
    for t in range(tstar, tstar + 11):
        s2, pair = ev(t)
        if s2 is None:
            break
        zeros = zeros + 1 if pair == (0, 0) else 0
        if zeros == 2:
            break
    return rows


def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    os.makedirs(RUN, exist_ok=True)
    found, rest, snl = companions()
    bad = [n for n, (d, mv) in found.items() if hfk(realize(mv)[0])[1] != hfk(snl[n])[1]]
    print(len(found), '2-bridge knots drawn; tau mismatch:', bad or 'none', flush=True)
    print('not 2-bridge (left for a separate run):', len(rest), ' '.join(rest), flush=True)
    jobs = []
    for n, (d, mv) in found.items():
        if n not in bad:
            jobs += [(n, d, mv), (n + 'm', d + ' mirrored', mirror(mv))]
    jobs.sort(key=lambda j: sum(m[0] == 'x' for m in j[2]))
    print(len(jobs), 'companions', flush=True)
    with open(OUT, 'w', newline='') as f:
        csv.DictWriter(f, F).writeheader()
    with mp.Pool(workers) as pool:
        for rows in pool.imap_unordered(one, jobs):
            with open(OUT, 'a', newline='') as f:
                csv.DictWriter(f, F).writerows(rows)
            sh = [r for r in rows if r.get('sharp')]
            flag = ('FAIL' if any(r.get('theorem9') == 'FAIL' for r in rows)
                    else 'CHECK' if any(r['note'] for r in rows) else 'ok')
            print(rows[0]['companion'], len(rows), 'doubles; sharp', len(sh), ';', flag, flush=True)


if __name__ == '__main__':
    main()
