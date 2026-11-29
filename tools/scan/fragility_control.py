"""Control for the signature pattern: is 'every positive->negative crossing change lowers sigma' (a fragile side)
special to knots with s~c != 0?  Same move and the same diagrams (Dunfield-Gong's), for the 890 knots with s~c != 0
and a random sample of their knots with s~c = (0,0).
Usage: python fragility_control.py [SAMPLE=600] [WORKERS=6]"""
import bz2, csv, json, os, random, sys, multiprocessing as mp
from collections import Counter
import spherogram
from cc_scan import DATA, consecutive_pd
from twist_scan import goeritz


def sides(args):
    name, pd_text = args
    K = spherogram.Link([tuple(x) for x in json.loads(pd_text)])
    out = []
    for L in (K, K.mirror()):
        pd, n2 = consecutive_pd(L)
        s0 = goeritz(pd, n2)[0]
        pos = [i for i, (a, b, c, d) in enumerate(pd) if (b - d) % n2 == 1]
        kept = sum(goeritz(pd[:i] + [(pd[i][3],) + pd[i][:3]] + pd[i + 1:], n2)[0] == s0 for i in pos)
        out.append((len(pos), kept, s0))
    return name, out


if __name__ == '__main__':
    sample = int(sys.argv[1]) if len(sys.argv) > 1 else 600
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    info = {}
    with bz2.open(os.path.join(DATA, 'plausibly_slice.csv.bz2'), 'rt') as fh:
        for r in csv.DictReader(fh): info[r['name']] = (r['CLS_red'], r['slice'], r['s_0'])
    print('CLS_red values:', Counter(v[0] for v in info.values()).most_common(6))
    nonzero = {n for n, v in info.items() if v[0] in ('(-2,0)', '(0,2)')}
    zero = sorted(n for n, v in info.items() if v[0] == '(0,0)' and v[2] == '0')
    ctrl = set(random.Random(0).sample(zero, min(sample, len(zero))))
    jobs = []
    with bz2.open(os.path.join(DATA, 'PD_codes.csv.bz2'), 'rt') as fh:
        for r in csv.DictReader(fh):
            if r['name'] in nonzero or r['name'] in ctrl: jobs.append((r['name'], r['PD_code']))
    with mp.get_context('fork').Pool(workers) as pool: res = dict(pool.imap_unordered(sides, jobs, chunksize=4))
    for label, group in (('s~c != 0', nonzero), ('s~c = (0,0)', ctrl)):
        t = Counter(); sig_nonzero = 0
        for n in group & res.keys():
            (pK, kK, sK), (pM, kM, sM) = res[n]
            sig_nonzero += sK != 0
            fK, fM = pK > 0 and kK == 0, pM > 0 and kM == 0
            t['both sides fragile' if fK and fM else 'one side fragile' if fK or fM else 'no side fragile'] += 1
            if label == 's~c != 0' and (fK or fM) and not (fK and fM):
                t['  ...and it is the s~c = -2 side'] += (fK and info[n][0] == '(-2,0)') or (fM and info[n][0] == '(0,2)')
            if label == 's~c = (0,0)': t[f'  slice column = {info[n][1] or "blank"}'] += 1
        print(f'\n{label}: {len(group & res.keys())} knots (sigma != 0: {sig_nonzero})')
        for k, v in sorted(t.items(), key=lambda kv: kv[0].startswith(' ')): print(f'  {k}: {v}')
