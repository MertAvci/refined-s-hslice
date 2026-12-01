"""Link exploration, round 2 (29 Nov 2026): links with MINC..MAXC crossings, and signatures on every side.
For each prime link in SnapPy's table and each orientation up to global reversal (marked component 0 only; round 1
found no component dependence up to 11 crossings):
  - s, s over F2 and F3 of L and of its mirror (KnotJob; s of the mirror computed directly);
  - s~c, s~c+ of L and of its mirror at component 0 (clean-room program khi.jar; NOT the phase-1 KnotJob extension);
  - Levine-Tristram signature and nullity of L at the prime-power roots of unity of order <= 64.
Bounds for a connected surface F with boundary L (B = a lower bound for 1 - chi(F) = 2g + mu - 1):
  B^4:          classical max(|s|, |s_F|, of L and mirror; |sigma| + eta)   refined max(s~c+, -s~c, of L and mirror)
  #^n CP2-bar:  classical max(s(L), s_F(L); -sigma + eta)                    refined s~c+(L)
  #^n CP2:      classical max(s(mirror), s_F(mirror); sigma + eta)          refined s~c+(mirror)
  The signature bounds with nullity: B^4 as quoted from a secondary source (Kauffman-Tristram); the one-sided #^n
  versions are our own extension of the knot windows and include the nullity, i.e. they are taken as strong as
  plausible, so the NEW counts are conservative.
A genus gain means ceil((B_refined - mu + 1)/2) > ceil((B_classical - mu + 1)/2) (both clipped at 0).
Output tools/links/link_explore2_<MINC>_<MAXC>.csv and a summary per crossing number.
Usage: link_explore2.py MINC MAXC [THREADS=8] [WORKERS=6]; environment STRIDE=k keeps every k-th link of the table
(a sample; output and run directory get the suffix _s<k>)."""
import csv, itertools, json, math, os, re, subprocess, sys, time
import multiprocessing as mp
from collections import Counter, defaultdict
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.expanduser('~/spc4-lab/tools/scan'))
import snappy
from stage4_data import reverse, mirror, validate, fmt
from link_explore import to_cr, JAVA, KJ, KHI, HERE

PRIME_POWERS = [q for q in range(2, 65)
                if len({p for p in range(2, q + 1) if q % p == 0 and all(p % r for r in range(2, p))}) == 1]
OMEGAS = [np.exp(2j * np.pi * a / q) for q in PRIME_POWERS for a in range(1, q) if math.gcd(a, q) == 1]


STRIDE = int(os.environ.get('STRIDE', '1'))
SUF = f'_s{STRIDE}' if STRIDE > 1 else ''


def names_in(minc, maxc):
    for c in range(minc, maxc + 1):
        for t in 'an':
            i = 1
            while True:
                if (i - 1) % STRIDE:
                    i += 1
                    continue
                name = f'L{c}{t}{i}'
                try:
                    L = snappy.Link(name)
                except Exception:
                    break
                yield c, name, L
                i += 1


def pd_line(tag, cr):
    return f"{tag} = PD[{','.join('X[%d,%d,%d,%d]' % tuple(x[:4]) for x in cr)}]"


def sig_profile(pd):
    """max over the prime-power roots of (sigma + eta), (-sigma + eta), (|sigma| + eta); standard sign."""
    try:
        V = np.array(snappy.Link(pd).seifert_matrix(), dtype=float)
    except Exception:
        return None
    if V.size == 0:
        return (0, 0, 0)
    a = b = c = -10 ** 9
    for w in OMEGAS:
        lam = np.linalg.eigvalsh((1 - w) * V + (1 - np.conj(w)) * V.T)
        tol = 1e-8 * max(1.0, float(np.abs(lam).max()))
        eta = int((np.abs(lam) < tol).sum())
        sig = -(int((lam > tol).sum()) - int((lam < -tol).sum()))
        a, b, c = max(a, sig + eta), max(b, -sig + eta), max(c, abs(sig) + eta)
    return (a, b, c)


def kj_values(run, fname, names):
    p = subprocess.run([JAVA, '-Xmx4g', '-jar', KJ, fname, '-s0', '-s2', '-s3', '-nf'], cwd=run, capture_output=True, text=True)
    out, cur = defaultdict(dict), None
    for line in (p.stdout + p.stderr).splitlines():
        line = line.strip()
        if line in names: cur = line
        elif cur and (m := re.match(r'S-Invariant mod (\d)\s*:\s*(-?\d+)', line)): out[cur][int(m.group(1))] = int(m.group(2))
    return out


def gen(B, mu):
    return max(0, math.ceil((B - mu + 1) / 2))


if __name__ == '__main__':
    minc, maxc = int(sys.argv[1]), int(sys.argv[2])
    threads = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    workers = int(sys.argv[4]) if len(sys.argv) > 4 else 6
    run = os.path.expanduser(f'~/spc4-lab/runs/link_explore2_{minc}_{maxc}{SUF}')
    os.makedirs(run, exist_ok=True)
    info, khi_lines, s_lines, sm_lines = {}, [], [], []
    for c, name, L in names_in(minc, maxc):
        cr, comps = to_cr(L); validate(cr, comps)
        m = len(comps)
        for r in range(m):
            for flip in itertools.combinations(range(1, m), r):
                cr2, comps2 = reverse(cr, comps, list(flip)) if flip else (cr, comps)
                crm, compsm = mirror(cr2, comps2); validate(crm, compsm)
                o = f"{name}_{'o' + ''.join(map(str, flip)) if flip else 'o'}"
                info[o] = dict(oriented=o, link=name, crossings=c, mu=m, pd=[tuple(x[:4]) for x in cr2])
                s_lines.append(pd_line(o, cr2)); sm_lines.append(pd_line(o, crm))
                khi_lines.append(fmt(o, cr2, comps2, comps2[0][0]))
    print(time.strftime('%H:%M'), f'{len({v["link"] for v in info.values()})} links, {len(info)} oriented links', flush=True)
    for f, lines in (('oriented.txt', s_lines), ('oriented_mirror.txt', sm_lines), ('based.txt', khi_lines)):
        open(f'{run}/{f}', 'w').write('\n'.join(lines) + '\n')
    names = set(info)
    S = kj_values(run, 'oriented.txt', names); print(time.strftime('%H:%M'), 'KnotJob on L done', flush=True)
    SM = kj_values(run, 'oriented_mirror.txt', names); print(time.strftime('%H:%M'), 'KnotJob on mirrors done', flush=True)
    with open(f'{run}/khi_out.jsonl', 'w') as fh:
        subprocess.run([JAVA, '-Xmx6g', '-jar', KHI, f'--threads={threads}', '--deep', '--no-cancel-max=10',
                        f'--log={run}/khi.log', 'based.txt'], cwd=run, stdout=fh, stderr=subprocess.DEVNULL)
    K = {}
    for l in open(f'{run}/khi_out.jsonl'):
        j = json.loads(l)
        if 'error' not in j: K[j['name']] = j
    print(time.strftime('%H:%M'), f'khi done: {len(K)} of {len(names)}', flush=True)
    order = sorted(info)
    with mp.Pool(workers) as pool:
        sigs = dict(zip(order, pool.map(sig_profile, [info[o]['pd'] for o in order], chunksize=50)))
    print(time.strftime('%H:%M'), 'signatures done', flush=True)
    rows, summ = [], Counter()
    for o in order:
        d, s_, sm, k, sg = info[o], S.get(o, {}), SM.get(o, {}), K.get(o), sigs.get(o)
        if k is None or 0 not in s_ or 0 not in sm or sg is None:
            rows.append(dict(oriented=o, link=d['link'], crossings=d['crossings'], mu=d['mu'], missing=True)); continue
        s, smv = s_[0], sm[0]
        sF = [v for v in (s_.get(2), s_.get(3)) if v is not None]; sFm = [v for v in (sm.get(2), sm.get(3)) if v is not None]
        sc, scp, scm, scpm = k['sc'], k['scp'], k['sc_mirror'], k['scp_mirror']
        mu = d['mu']
        side = {
            'B4': (max([abs(s), abs(smv)] + [abs(v) for v in sF + sFm]), max([abs(s), abs(smv)] + [abs(v) for v in sF + sFm] + [sg[2]]),
                   max(scp, -sc, scpm, -scm)),
            'CP2bar': (max([s] + sF), max([s] + sF + [sg[1]]), scp),
            'CP2': (max([smv] + sFm), max([smv] + sFm + [sg[0]]), scpm),
        }
        row = dict(oriented=o, link=d['link'], crossings=d['crossings'], mu=mu, s=s, s_m=smv, sF2=s_.get(2), sF3=s_.get(3),
                   sF2_m=sm.get(2), sF3_m=sm.get(3), sc=sc, scp=scp, sc_m=scm, scp_m=scpm, sig_plus=sg[0], sig_minus=sg[1],
                   sig_abs=sg[2], sandwich_ok=(sc <= s <= scp and scm <= smv <= scpm), missing=False)
        for nm, (cl_s, cl_all, ref) in side.items():
            row[f'gain_{nm}_vs_s'] = gen(ref, mu) > gen(cl_s, mu)
            row[f'gain_{nm}_vs_all'] = gen(ref, mu) > gen(cl_all, mu)
            row[f'g_{nm}'] = f'{gen(cl_all, mu)}->{gen(ref, mu)}'
            for kind in ('vs_s', 'vs_all'):
                if row[f'gain_{nm}_{kind}']: summ[(d['crossings'], nm, kind)] += 1
        rows.append(row)
    out = f'{HERE}/link_explore2_{minc}_{maxc}{SUF}.csv'
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(rows)
    ok = [r for r in rows if not r['missing']]
    print(f'rows {len(rows)}, usable {len(ok)}, sandwich ok {sum(r["sandwich_ok"] for r in ok)}')
    for c in range(minc, maxc + 1):
        n_or = sum(1 for r in ok if r['crossings'] == c)
        print(f'{c} crossings ({n_or} oriented links): ' + '; '.join(
            f'{nm}: vs s {summ[(c, nm, "vs_s")]}, vs all {summ[(c, nm, "vs_all")]}' for nm in ('B4', 'CP2bar', 'CP2')))
    for nm in ('B4', 'CP2bar', 'CP2'):
        links = sorted({r['link'] for r in ok if r[f'gain_{nm}_vs_all']})
        print(f'{nm} NEW vs all compared (oriented links {sum(r[f"gain_{nm}_vs_all"] for r in ok)}, links {len(links)}): {links[:15]}')
