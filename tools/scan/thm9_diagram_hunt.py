"""Theorem 9 hunt on other diagrams of the 397 sigma-open knots (s = 0, non-constant pair, sigma = 0).

thm9_twist_hunt.py used only the table diagram.  Here every knot gets up to WANT new diagrams: random Reidemeister moves
(spherogram backtrack) followed by simplify in mode 'global', 'level' or 'basic'; at most 2 crossings more than the table
diagram; distinct up to relabelling, orientation reversal and turning the diagram over (canon); each one checked to be
the same knot (SnapPy identify gives the table name; Reidemeister moves keep the chirality).  On each new diagram, of K
and of its mirror, every balanced 2- and 4-strand ring gets a right-handed full twist (twist_scan.scan_side: the 2-strand
corner rings are the crossing changes), and classically open results are identified (thm9_twist_hunt.resolve).
To save time the 0 side (the control) gets 2-strand rings only; the -2 side gets 2- and 4-strand rings.
Sides as in thm9_twist_hunt.py: a slice result on the -2 side ('danger') is a VIOLATION of Theorem 9.
Output (resumable per knot):
  OUT_counts.csv  knot, diagram, crossings, mode, side, danger, strands, verdict, count
  OUT_rows.csv    every -2-side result that passes all classical tests (with its PD code, for a KnotJob check), every
                  0-side slice certificate (without PD), every BUG/ERROR
Usage: thm9_diagram_hunt.py OUT_PREFIX [WORKERS=6] [WANT=6] [LIMIT]"""
import csv, hashlib, json, os, random, sys, time, multiprocessing as mp
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
CERT = ('UNKNOT', 'RIBBON', 'KI-slice')
CLASSICAL = ('sig', 'det', 'FM', 'HFK')
ROWS = ['knot', 'sc_K', 'minus_sc_mK', 'diagram', 'diagram_crossings', 'mode', 'side', 'danger', 'strands', 'arc',
        'dsigma', 'verdict', 'detail', 'twisted_PD']
COUNTS = ['knot', 'diagram', 'diagram_crossings', 'mode', 'side', 'danger', 'strands', 'verdict', 'count']


def canon0(pd):
    n2 = 2 * len(pd); best = None
    for s in range(n2):
        for dr in (1, -1):
            f = lambda l: (dr * (l - s)) % n2
            key = tuple(sorted(((f(a), f(b), f(c), f(d)) if dr == 1 else (f(c), f(d), f(a), f(b)))
                               for a, b, c, d in pd))
            if best is None or key < best: best = key
    return best


def flip(pd):
    """The same diagram seen from the other side of the plane (same knot, same crossing signs)."""
    n2 = 2 * len(pd)
    return [(d, c, b, a) if (b - d) % n2 == 1 else (b, a, d, c) for a, b, c, d in pd]


def canon(pd):
    return min(canon0(pd), canon0(flip(pd)))


def diagrams(name, pd0, want):
    import spherogram, snappy
    from cc_scan import consecutive_pd
    random.seed(int(hashlib.md5(name.encode()).hexdigest()[:8], 16))
    n0, base, found = len(pd0), canon(pd0), {}
    for mode, tries in (('global', 40), ('level', 60), ('basic', 80)):
        for _ in range(tries):
            L = spherogram.Link(pd0); L.backtrack(random.randint(4, 25)); L.simplify(mode)
            n = len(L.crossings)
            if n > n0 + 2 or len(L.link_components) != 1: continue
            try:
                pd, _ = consecutive_pd(L)
            except AssertionError:
                continue
            k = canon(pd)
            if k != base and k not in found: found[k] = (n, mode, pd)
    pick = sorted(found.values(), key=lambda x: (x[0], ('global', 'level', 'basic').index(x[1])))
    out = []
    for n, mode, pd in pick:
        try:
            ids = [m.name() for m in spherogram.Link(pd).exterior().identify()]
        except Exception:
            ids = []
        if name in ids: out.append((n, mode, pd))
        if len(out) == want: break
    return out, len(found)


def one(job):
    import spherogram, snappy
    from cc_scan import consecutive_pd
    from twist_scan import scan_side
    from thm9_twist_hunt import resolve
    name, cr, a, b, want = job
    pd0, _ = consecutive_pd(snappy.Link(name))
    danger_side = 'K' if a < 0 else 'mK'
    dias, nfound = diagrams(name, pd0, want)
    rows, counts = [], Counter()
    for di, (n, mode, pdd) in enumerate(dias, 1):
        for side in ('K', 'mK'):
            L = spherogram.Link(pdd) if side == 'K' else spherogram.Link(pdd).mirror()
            pd, n2 = consecutive_pd(L)
            dg = side == danger_side
            for k in ((2, 4) if dg else (2,)):            # 0 side (control): 2-strand rings only
                for arc, ds, v, det, pdj in scan_side(pd, n2, k, keep_all_pd=dg):
                    if v == 'open':
                        try:
                            v, d2 = resolve([tuple(x) for x in json.loads(pdj)]); det = det + ' | ' + d2
                        except Exception as e:
                            det = det + f' | resolve failed: {type(e).__name__}'
                    counts[(di, n, mode, side, dg, k, v)] += 1
                    if (dg and v not in CLASSICAL) or (not dg and v in CERT) or v in ('BUG', 'ERROR'):
                        rows.append([name, a, b, di, n, mode, side, dg, k, arc, ds, v, det,
                                     pdj if (dg and v not in CLASSICAL) or v in ('BUG', 'ERROR') else ''])
    cnt = [[name, di, n, mode, side, dg, k, v, c] for (di, n, mode, side, dg, k, v), c in sorted(counts.items())]
    return name, len(dias), nfound, rows, cnt


def main():
    prefix = sys.argv[1]; workers = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    want = int(sys.argv[3]) if len(sys.argv) > 3 else 6
    limit = int(sys.argv[4]) if len(sys.argv) > 4 else None
    seen, jobs = set(), []
    for r in csv.DictReader(open(f'{HERE}/thm9_slice_hunt.csv')):
        if r['knot'] in seen: continue
        seen.add(r['knot'])
        a, b, sK = int(r['sc_K']), int(r['minus_sc_mK']), int(r['sigma_K'])
        if sK in ((0, 2) if a < 0 else (-2, 0)): jobs.append((r['knot'], int(r['crossings']), a, b, want))
    jobs.sort(key=lambda j: (j[1], j[0]))
    jobs = jobs[:limit] if limit else jobs
    done_path = prefix + '.done'
    done = set(open(done_path).read().split()) if os.path.exists(done_path) else set()
    todo = [j for j in jobs if j[0] not in done]
    print(time.strftime('%H:%M:%S'), f'{len(jobs)} knots, {len(done)} done, {len(todo)} to run, up to {want} new '
          f'diagrams each', flush=True)
    newr, newc = not os.path.exists(prefix + '_rows.csv'), not os.path.exists(prefix + '_counts.csv')
    tally, ndia, t0 = Counter(), Counter(), time.time()
    with open(prefix + '_rows.csv', 'a', newline='') as fr, open(prefix + '_counts.csv', 'a', newline='') as fc, \
            open(done_path, 'a') as fd, mp.get_context('spawn').Pool(workers, initializer=init) as pool:
        wr, wc = csv.writer(fr), csv.writer(fc)
        if newr: wr.writerow(ROWS)
        if newc: wc.writerow(COUNTS)
        for i, (name, nd, nf, rows, cnt) in enumerate(pool.imap_unordered(one, todo, chunksize=1), 1):
            wr.writerows(rows); wc.writerows(cnt); fr.flush(); fc.flush()
            fd.write(name + '\n'); fd.flush()
            ndia[nd] += 1
            for c in cnt: tally[('danger' if c[5] else 'safe', c[7])] += c[8]
            for r in rows:
                if r[7] and r[11] in CERT: print('   VIOLATION?', r[:13], flush=True)
                if r[11] in ('BUG', 'ERROR'): print('   ', r[11], r[:13], flush=True)
            if i % 20 == 0 or i == len(todo):
                print(time.strftime('%H:%M:%S'), f'{i}/{len(todo)} knots ({time.time() - t0:.0f} s), diagrams per knot '
                      f'{dict(sorted(ndia.items()))}: ' + ', '.join(f'{s}:{v}={n}' for (s, v), n in sorted(tally.items())),
                      flush=True)
    print('done', flush=True)


def init():
    sys.path.insert(0, HERE)
    import thm9_twist_hunt
    thm9_twist_hunt.init()


if __name__ == '__main__':
    sys.path.insert(0, HERE)
    main()
