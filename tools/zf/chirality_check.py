"""Exotic #^n CP^2 funnel, stage 3 (28 Nov 2026): correct the friends' chirality, then match sides.
For each candidate friend whose base knot passed the one-sign test (base_one_sign.csv) in some orientation:
  - check the 0-surgeries Z_K and Z_K' are isometric;
  - compare Chern-Simons invariants (mod 1/2; they change sign under orientation reversal): equal -> the friend is
    stored in the chirality matching the base knot; opposite -> stored mirrored, so its s changes sign;
    CS near 0 or 1/4 (mod 1/2) -> ambiguous;
  - corrected obstruction side: s(K') < 0 blocks #^n CP^2, s(K') > 0 blocks #^n CP^2-bar (MMSW/KnotJob convention);
  - TRUE CANDIDATE if the base knot is H-slice (one-sign) in the orientation that the friend's obstruction blocks.
Output tools/zf/chirality_check.csv. Usage: chirality_check.py [PROCS=6]"""
import ast, csv, math, os, sys
import multiprocessing as mp
import snappy
csv.field_size_limit(sys.maxsize)
HERE = os.path.dirname(os.path.abspath(__file__))


def spectrum(Z, cutoff=1.3):
    """Complex lengths (length, twist in (-pi, pi]) of closed geodesics up to `cutoff`."""
    out = []
    for g in Z.length_spectrum(cutoff):
        L = g.length; re_, im = float(L.real()), float(L.imag())
        im = (im + math.pi) % (2 * math.pi) - math.pi
        for _ in range(int(g.multiplicity)):
            out.append((round(re_, 5), round(im, 5)))
    return sorted(out)


def conj(sp):
    return sorted((a, round(-b, 5) if abs(abs(b) - math.pi) > 1e-4 else b) for a, b in sp)


def check(args):
    c, base_pd, pos_hit, neg_hit = args
    out = dict(base_knot=c['base_knot'], row=c['row'], s_2=c['s_2'], s_3=c['s_3'], stored_side=c['side'],
               base_pos=bool(pos_hit), base_neg=bool(neg_hit))
    try:
        K = snappy.Link([tuple(x) for x in ast.literal_eval(base_pd)])
        Kp = snappy.Link([tuple(x) for x in ast.literal_eval(c['PD_code'])])
        Z = K.exterior(); Z.dehn_fill((0, 1)); Zp = Kp.exterior(); Zp.dehn_fill((0, 1))
        out['isometric'] = None
        for attempt in range(6):
            try:
                out['isometric'] = bool(Z.is_isometric_to(Zp)); break
            except RuntimeError:
                Z.randomize(); Zp.randomize()
        same = opp = False
        for cutoff in (1.3, 2.2, 3.0):              # longer spectra break symmetric (ambiguous) cases
            a = b = None
            for attempt in range(10):               # the Dirichlet construction fails at random; vary and retry
                try:
                    X, Xp = (Z, Zp) if attempt < 8 else (snappy.ManifoldHP(Z), snappy.ManifoldHP(Zp))
                    a, b = spectrum(X, cutoff + 0.01 * (attempt % 3)), spectrum(Xp, cutoff + 0.01 * (attempt % 3))
                    break
                except RuntimeError:
                    Z.randomize(); Zp.randomize()
            if a is None:
                raise RuntimeError('length spectrum failed after retries')
            out['n_geodesics'], out['cutoff'] = len(a), cutoff
            same, opp = (a == b), (a == conj(b))
            if same != opp:
                break
        if same and opp:
            out['orientation'] = 'ambiguous'
        elif same:
            out['orientation'] = 'same'
        elif opp:
            out['orientation'] = 'mirrored'
        else:
            out['orientation'] = 'SPECTRUM MISMATCH'
    except Exception as e:
        out['orientation'] = f'ERROR {type(e).__name__}'
        return out
    if c['side'] == 'refined':                      # DLS: (r(K), s(K), -r(Kbar), -s(Kbar)); calibrated on K9n4
        sides = set()
        for vec in ast.literal_eval(c['vectors']).values():
            v = ast.literal_eval(vec)
            if any(x < 0 for x in v[len(v) // 2:]):
                sides.add('CP2')
            if any(x > 0 for x in v[:len(v) // 2]):
                sides.add('CP2bar')
        if out['orientation'] == 'mirrored':
            sides = {'CP2': 'CP2bar', 'CP2bar': 'CP2'}.__getitem__ and {{'CP2': 'CP2bar', 'CP2bar': 'CP2'}[x] for x in sides}
        decided = out['orientation'] in ('same', 'mirrored')
        out['true_side'] = '+'.join(sorted(sides)) if decided else 'undecided'
        out['TRUE_CANDIDATE'] = bool(decided and (('CP2' in sides and pos_hit) or ('CP2bar' in sides and neg_hit)))
        return out
    svals = [float(v) for v in (c['s_2'], c['s_3']) if v not in ('', None)]
    s_stored = min(svals) if any(v < 0 for v in svals) else max(svals) if svals else 0
    flip = -1 if out['orientation'] == 'mirrored' else 1
    s_true = s_stored * flip if out['orientation'] in ('same', 'mirrored') else None
    out['s_true'] = s_true
    side = None if not s_true else ('CP2' if s_true < 0 else 'CP2bar')
    out['true_side'] = side or ('refined/unknown' if c['side'] == 'refined' or s_true is None else '')
    out['TRUE_CANDIDATE'] = bool((side == 'CP2' and pos_hit) or (side == 'CP2bar' and neg_hit))
    return out


if __name__ == '__main__':
    procs = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    base = {r['name']: r['PD_code'] for r in csv.DictReader(open(f'{HERE}/base_pds.csv'))}
    scan = {r['name']: r for r in csv.DictReader(open(f'{HERE}/base_one_sign.csv'))}
    only = sys.argv[2] if len(sys.argv) > 2 else None
    jobs = [(c, base[c['base_knot']], scan[c['base_knot']]['pos_hit'], scan[c['base_knot']]['neg_hit'])
            for c in csv.DictReader(open(f'{HERE}/candidates.csv'))
            if c['base_knot'] in scan and (scan[c['base_knot']]['pos_hit'] or scan[c['base_knot']]['neg_hit'])
            and (only is None or c['base_knot'] == only)]
    print(len(jobs), 'pairs to check', flush=True)
    with mp.Pool(procs) as p:
        res = p.map(check, jobs)
    with open(f'{HERE}/chirality_check.csv' if not only else f'{HERE}/chirality_check_{only}.csv', 'w', newline='') as f:
        keys = list(dict.fromkeys(k for r in res for k in r))
        w = csv.DictWriter(f, keys, restval=''); w.writeheader(); w.writerows(res)
    import collections
    print('orientation:', collections.Counter(r['orientation'] for r in res))
    print('TRUE CANDIDATES:', sum(bool(r.get('TRUE_CANDIDATE')) for r in res), [(r['base_knot'], r['row'], r['true_side']) for r in res if r.get('TRUE_CANDIDATE')][:20])
