"""Sharp-window tests of Theorem 9 on twisted positive Whitehead doubles, companions = all knots up to 9 crossings in
both chiralities (28 Nov 2026).
Every D+(K, t) is H-slice in CP^2 (changing one positive clasp crossing to negative gives the unknot), so Theorem 9
requires the first KnotJob number s~c(D) >= 0 for every K and t. The test is sharp where s(D) = 0 and s~c is refined
(the -2 could then have landed on the forbidden side, pair (-2, 0)). Calibration (whitehead_twisted.csv): refined
doubles sit at the twist t* where s(D) drops from 2 to 0, so for each companion we locate t* (starting at 3 tau(K))
and test t*-1 .. t*+2.
Checks: det(D) = |4t+1| on every double (mod a large prime); knot Floer genus 1 and tau as Hedden predicts on the
first double of each companion. Output: tools/scan/whitehead_window.csv. Usage: whitehead_window.py [WORKERS=2]"""
import csv, os, re, sys, time
import multiprocessing as mp
import snappy

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
RUN = os.path.expanduser('~/spc4-lab/runs/whitehead_window')
OUT = f'{HERE}/whitehead_window.csv'
F = ['companion', 'word', 'strands', 'tau_K', 't', 'crossings', 'det_ok', 'genus', 'tau', 'tau_expected', 's', 'pair',
     'refined', 'sharp', 'theorem9', 'note', 'seconds']
P = 1_000_003


def det_mod(M):
    M = [[x % P for x in row] for row in M]; n = len(M); d = 1
    for c in range(n):
        piv = next((r for r in range(c, n) if M[r][c]), None)
        if piv is None: return 0
        if piv != c: M[c], M[piv] = M[piv], M[c]; d = -d
        d = d * M[c][c] % P; inv = pow(M[c][c], P - 2, P)
        for r in range(c + 1, n):
            f = M[r][c] * inv % P
            if f: M[r] = [(a - f * b) % P for a, b in zip(M[r], M[c])]
    return d % P


def one(job):
    from whitehead_twisted import double
    from whitehead_family import closure, hfk, knotjob
    from cc_scan import consecutive_pd
    label, word, n = job
    rows, done = [], {}
    try:
        tK = hfk(closure(word, n))[1]
    except Exception as e:
        return [dict(companion=label, note=f'companion error {e}')]

    def ev(t, full):
        if t in done: return done[t]
        t0 = time.time()
        W, comps = double(word, n, t)
        V = W.seifert_matrix(); S = [[V[i][j] + V[j][i] for j in range(len(V))] for i in range(len(V))]
        d = det_mod(S); det_ok = d in ((4 * t + 1) % P, (-(4 * t + 1)) % P)
        g = tau = None
        if full: g, tau = hfk(W)
        tau_exp = 1 if t < 2 * tK else 0
        row = dict(companion=label, word=' '.join(map(str, word)), strands=n, tau_K=tK, t=t, crossings=len(W.crossings),
                   det_ok=det_ok, genus=g, tau=tau, tau_expected=tau_exp, note='')
        ok = comps == 1 and det_ok and (not full or (g == 1 and tau == tau_exp))
        if ok:
            pd, _ = consecutive_pd(W)
            path = f"{RUN}/{re.sub(r'[^A-Za-z0-9]', '_', label)}_t{t}.txt"
            open(path, 'w').write('W = PD[' + ','.join('X[%d,%d,%d,%d]' % tuple(x) for x in pd) + ']\n')
            s, pair, note = knotjob(path, 900, '3g')
            row.update(s=s, pair=pair, note=note)
            if pair is not None and s is not None:
                row.update(refined=pair != (s, s), sharp=(s == 0 and pair != (0, 0)),
                           theorem9='pass' if pair[0] >= 0 else 'FAIL')
        else:
            row['note'] = 'CHECK FAILED'
        row['seconds'] = round(time.time() - t0)
        rows.append(row); done[t] = row.get('s')
        return done[t]

    t, s = 3 * tK, ev(3 * tK, True)
    if s is None: return rows
    step = 1 if s == 2 else -1
    for _ in range(8):                                   # walk to the drop of s from 2 to 0
        t2 = t + step; s2 = ev(t2, False)
        if s2 is None: return rows
        if s2 != s: break
        t, s = t2, s2
    tstar = max(t, t + step) if step == 1 else t         # first t with s = 0
    if step == -1: tstar = t
    for tt in range(tstar - 1, tstar + 3):
        ev(tt, False)
    return rows


def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    os.makedirs(RUN, exist_ok=True)
    jobs = []
    for c in range(3, 10):
        for i in range(1, 200):
            name = f'{c}_{i}'
            try:
                w = snappy.Link(name).braid_word()
            except Exception:
                break
            n = max(abs(x) for x in w) + 1
            jobs += [(name, w, n), (name + 'm', [-x for x in w], n)]
    print(len(jobs), 'companions (both chiralities)', flush=True)
    with open(OUT, 'w', newline='') as f:
        csv.DictWriter(f, F).writeheader()
    with mp.Pool(workers) as pool:
        for rows in pool.imap_unordered(one, sorted(jobs, key=lambda j: len(j[1]) * j[2])):
            with open(OUT, 'a', newline='') as f:
                csv.DictWriter(f, F).writerows(rows)
            sh = [r for r in rows if r.get('sharp')]
            print(rows[0]['companion'], len(rows), 'doubles;', 'sharp', len(sh), ';',
                  'FAIL' if any(r.get('theorem9') == 'FAIL' for r in rows) else 'ok', flush=True)


if __name__ == '__main__':
    main()
