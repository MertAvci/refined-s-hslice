"""A table of the smooth 4-ball genus of oriented prime links with up to 13 crossings (30 Nov 2026, user's go).
LinkInfo stops at 11 crossings; this table extends it to 12 and 13 from our own computations.
Lower bounds (connected surfaces in B^4; by tubing they hold for all surfaces), from tools/links/link_explore2_*.csv:
  s-type: |s| over Q, F2, F3 of L and of its mirror [Beliakova-Wehrli; Ren24 Cor. 1.4 for every field];
  signature: |sigma| + nullity at prime-power roots of unity [Kauffman-Tristram; form quoted from a secondary source];
  Arf: genus >= 1 when L is proper with Arf(L) = 1 [Robertello; paper Lemma lem:arf; arf.csv, added 4 Dec 2026 after
  the review REVIEW_links_v1.md];
  refined: max(s~c+, -s~c) of L and of its mirror at component 0 [paper Prop. prop:links; values from khi.jar,
  certified for the cases that matter in tools/exact_links*].
Upper bounds: explicit surfaces from crossing changes and band moves at crossings (unlink_upper*.csv,
unlink_hard3.json; for the orientations those runs skipped, this script runs the same search, up to 3 operations,
and caches it in unlink_rest.csv).
Per oriented link: lower = max of the three, the invariants that reach it, upper = best surface, exact if equal.
CONFLICT if a surface goes below any lower bound (would show an error in a bound or in the construction).
Output tools/links/genus_table.csv. Usage: genus_table.py [WORKERS=6]"""
import csv, json, math, os, sys, time
import multiprocessing as mp
from collections import Counter, defaultdict
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.expanduser('~/spc4-lab/tools/scan'))
import snappy
from link_explore import to_cr
from stage4_data import reverse, validate
from unlink_upper2 import search_cr

EXPLORE = ['link_explore2_2_11.csv', 'link_explore2_12_12.csv', 'link_explore2_13_13.csv']
gen = lambda B, mu: max(0, math.ceil((B - mu + 1) / 2))
iv = lambda x: int(x) if x not in ('', 'None', None) else None


def rest_job(o):
    name, suf = o.rsplit('_o', 1); flip = [int(ch) for ch in suf]
    cr, comps = to_cr(snappy.Link(name))
    if flip:
        cr, comps = reverse(cr, comps, flip)
    validate(cr, comps)
    best, ops = search_cr(cr, comps, 3, None, pure=True, name=o)
    return o, best, ' '.join(f"{i}{'s' if t == 1 else 'b'}" for i, t in sorted(ops.items())) if ops else ''


if __name__ == '__main__':
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    arf = {r['oriented']: (r['proper'] == 'True', iv(r['arf'])) for r in csv.DictReader(open(os.path.join(HERE, 'arf.csv')))}
    rows = {}
    for fn in EXPLORE:
        for r in csv.DictReader(open(os.path.join(HERE, fn))):
            if r.get('missing') == 'True':
                continue
            mu = int(r['mu'])
            st = [abs(v) for v in (iv(r[k]) for k in ('s', 's_m', 'sF2', 'sF3', 'sF2_m', 'sF3_m')) if v is not None]
            g_s, g_sig = gen(max(st), mu), gen(int(r['sig_abs']), mu)
            g_ref = gen(max(int(r['scp']), -int(r['sc']), int(r['scp_m']), -int(r['sc_m'])), mu)
            rows[r['oriented']] = dict(oriented=r['oriented'], link=r['link'], crossings=int(r['crossings']), mu=mu,
                                       g_s=g_s, g_sig=g_sig, g_arf=1 if arf.get(r['oriented'], (False, None)) == (True, 1) else 0,
                                       g_ref=g_ref, upper=None, surface='')
    def take(o, g, how):
        if o in rows and g is not None and (rows[o]['upper'] is None or g < rows[o]['upper']):
            rows[o]['upper'], rows[o]['surface'] = g, how
    for fn in ('unlink_upper.csv', 'unlink_upper2_all.csv', 'unlink_upper2_refined.csv'):
        for r in csv.DictReader(open(os.path.join(HERE, fn))):
            g = iv(r.get('g_upper'))
            how = (f"ops {r['ops']}" if r.get('ops') else f"switch {r['switched']}" if r.get('switched') else '') + ' (SnapPy diagram)'
            take(r['oriented'], g, how)
    for o, v in json.load(open(os.path.join(HERE, 'unlink_hard3.json'))).items():
        take(o, v['genus'], 'see unlink_hard3.json (another diagram)')
    rest_file = os.path.join(HERE, 'unlink_rest.csv')
    done = {r['oriented']: r for r in csv.DictReader(open(rest_file))} if os.path.exists(rest_file) else {}
    todo = [o for o, r in rows.items() if r['upper'] is None and o not in done]
    print(time.strftime('%H:%M'), f'{len(rows)} oriented links; {len(todo)} still to search', flush=True)
    if todo:
        with mp.Pool(workers) as pool:
            for o, best, ops in pool.imap_unordered(rest_job, todo, chunksize=8):
                done[o] = dict(oriented=o, g_upper=best, ops=ops)
        with open(rest_file, 'w', newline='') as fh:
            w = csv.DictWriter(fh, fieldnames=['oriented', 'g_upper', 'ops']); w.writeheader(); w.writerows(done.values())
    for o, r in done.items():
        take(o, iv(r['g_upper']), f"ops {r['ops']} (SnapPy diagram)")
    summ, conflicts = defaultdict(Counter), []
    for r in rows.values():
        low = max(r['g_s'], r['g_sig'], r['g_arf'], r['g_ref'])
        r['lower'] = low
        r['lower_from'] = '+'.join(n for n, g in (('s', r['g_s']), ('signature', r['g_sig']), ('Arf', r['g_arf']), ('refined', r['g_ref'])) if g == low)
        u = r['upper']
        r['status'] = 'no surface found' if u is None else 'CONFLICT' if u < low else 'exact' if u == low else 'range'
        if r['status'] == 'CONFLICT':
            conflicts.append(r)
        c = summ[r['crossings']]; c['orientations'] += 1; c[r['status']] += 1
        if r['status'] == 'exact' and r['lower_from'] == 'refined':
            c['exact, only refined gives the lower bound'] += 1
        if r['status'] == 'exact' and r['lower_from'] == 'signature':
            c['exact, only the signature gives the lower bound'] += 1
        if r['status'] == 'exact' and r['lower_from'] == 'Arf':
            c['exact, only Arf gives the lower bound'] += 1
    keys = ['oriented', 'link', 'crossings', 'mu', 'lower', 'upper', 'status', 'lower_from', 'g_s', 'g_sig', 'g_arf', 'g_ref', 'surface']
    with open(os.path.join(HERE, 'genus_table.csv'), 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader()
        w.writerows(sorted(rows.values(), key=lambda r: (r['crossings'], r['oriented'])))
    print(time.strftime('%H:%M'), 'CONFLICTS:', len(conflicts), [(r['oriented'], r['lower'], r['lower_from'], r['upper']) for r in conflicts[:10]])
    for c in sorted(summ):
        print(f'{c:2d} crossings:', dict(summ[c]))
