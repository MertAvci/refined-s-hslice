"""Transfer signs r for the refined pairs (28 Nov 2026), plus Dunfield-Gong's 40 RBG pairs as validation.
r is computed in the base knot's frame (the frame of tools/zf/chirality_check.py) with rbg_search.find_r (up to 3
RBG links per pair). Output tools/zf/rbg_r.csv."""
import ast, csv, os, sys, time
import multiprocessing as mp
import snappy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rbg_search import find_r
csv.field_size_limit(sys.maxsize)
ZF = os.path.expanduser('~/spc4-lab/tools/zf')
DG = os.path.expanduser('~/spc4-lab/data/dg_dataverse/plausibly_slice_V1/data/unknown_with_0-friend_final.csv')


def one(job):
    kind, key, base_pd, friend = job
    t0 = time.time()
    try:
        EK = snappy.Link([tuple(x) for x in ast.literal_eval(base_pd)]).exterior()
        EKp = snappy.Manifold(friend) if not friend.startswith('[') else \
            snappy.Link([tuple(x) for x in ast.literal_eval(friend)]).exterior()
        rs = find_r(EK, EKp, limit=3)
        err = ''
    except Exception as e:
        rs, err = [], f'{type(e).__name__}: {str(e)[:80]}'
    return dict(kind=kind, key=key, r_found=' '.join(map(str, rs)), error=err, seconds=round(time.time() - t0))


if __name__ == '__main__':
    base = {r['name']: r['PD_code'] for r in csv.DictReader(open(f'{ZF}/base_pds.csv'))}
    cand = {(c['base_knot'], c['row']): c for c in csv.DictReader(open(f'{ZF}/candidates.csv'))}
    jobs = []
    for d in csv.DictReader(open(DG)):
        if d['base_knot'] in base:
            jobs.append(('validation', f"{d['name']}|DG r={d['framing'].split('),(')[0].strip('[(').split(',')[0]}",
                         base[d['base_knot']], d['tri']))
    for r in csv.DictReader(open(f'{ZF}/chirality_check.csv')):
        if r['stored_side'] == 'refined':
            jobs.append(('refined', f"{r['base_knot']}|row {r['row']}|friend -2 side {r['true_side']}|base "
                         f"{'#nCP2' if r['base_pos'] == 'True' else '#nCP2bar'}",
                         base[r['base_knot']], cand[(r['base_knot'], r['row'])]['PD_code']))
    print(len(jobs), 'jobs', flush=True)
    with mp.Pool(8, maxtasksperchild=4) as p, open(f'{ZF}/rbg_r.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, ['kind', 'key', 'r_found', 'error', 'seconds']); w.writeheader()
        for res in p.imap_unordered(one, jobs):
            w.writerow(res); f.flush()
    print('done', flush=True)
