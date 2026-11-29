"""Which link improvements from link_explore are new against known obstructions? (29 Nov 2026)

Known bounds for a connected surface F with boundary the oriented link L (mu components):
  - s over Q, F2, F3 (Beliakova-Wehrli; Ren24 Cor. 1.4 for every field): in B^4, |s_F(L)| <= 1 - chi(F) and the same
    for the mirror; in #^n CP2-bar (F null-homologous), s_F(L) <= 1 - chi(F); in #^n CP2, s_F(mirror L) <= 1 - chi(F).
  - Levine-Tristram signatures with nullity, for F in B^4 (Murasugi, Tristram; Kauffman for connected F and
    prime-power roots of unity; form as quoted in a secondary source, not checked against the primary):
    |sigma_L(w)| + eta_L(w) <= 1 - chi(F), with eta_L(w) the nullity of (1-w)V + (1-conj w)V^T for a connected Seifert
    matrix V, at w = exp(2 pi i a/q), q a prime power. Standard sign (spherogram's sign flipped, as in
    tools/scan/thm9_new_obstructions.py).
  - Not compared: Ren's Sq^1-refinement (no program computes it for links); signature bounds in #^n CP2(-bar).
Refined (ours): B^4: 1 - chi(F) >= max(s~c+(L,k), -s~c(L,k), s~c+(mirror,k), -s~c(mirror,k));
  #^n CP2-bar: >= s~c+(L,k); #^n CP2: >= s~c+(mirror,k).
Reads link_explore_full.csv and the oriented (mirror) diagrams in runs/link_explore; writes link_compare.csv.
Usage: link_compare.py"""
import csv, math, os, re, subprocess, sys
from collections import Counter, defaultdict
import numpy as np
import snappy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from link_explore import RUN, JAVA, KJ, HERE

PRIME_POWERS = [q for q in range(2, 65) if len({p for p in range(2, q + 1) if q % p == 0 and all(p % r for r in range(2, p))}) == 1]


def sig_null(V):
    """max over prime-power roots w != 1 of |sigma_w| + eta_w (standard sign), and the max |sigma_w| alone."""
    V = np.array(V, dtype=float)
    if V.size == 0:
        return 0, 0
    best, best_sig = 0, 0
    for q in PRIME_POWERS:
        for a in range(1, q):
            if math.gcd(a, q) != 1: continue
            w = np.exp(2j * np.pi * a / q)
            M = (1 - w) * V + (1 - np.conj(w)) * V.T
            lam = np.linalg.eigvalsh(M)
            tol = 1e-8 * max(1.0, float(np.abs(lam).max()))
            eta = int((np.abs(lam) < tol).sum())
            sig = -(int((lam > tol).sum()) - int((lam < -tol).sum()))
            best = max(best, abs(sig) + eta); best_sig = max(best_sig, abs(sig))
    return best, best_sig


def kj_fields(fname, names):
    p = subprocess.run([JAVA, '-Xmx4g', '-jar', KJ, fname, '-s2', '-s3', '-nf'], cwd=RUN, capture_output=True, text=True)
    out, cur = defaultdict(dict), None
    for line in (p.stdout + p.stderr).splitlines():
        line = line.strip()
        if line in names: cur = line
        elif cur and (m := re.match(r'S-Invariant mod (\d)\s*:\s*(-?\d+)', line)): out[cur][f's{m.group(1)}'] = int(m.group(2))
    return out


if __name__ == '__main__':
    rows = list(csv.DictReader(open(f'{HERE}/link_explore_full.csv')))
    by_or = defaultdict(list)
    for r in rows: by_or[r['oriented']].append(r)
    names = set(by_or)
    F = kj_fields('oriented.txt', names)
    Fm = kj_fields('oriented_mirror.txt', names)
    pd_of = {l.split(' = ')[0]: [tuple(map(int, t)) for t in re.findall(r'X\[(\d+),(\d+),(\d+),(\d+)\]', l)]
             for l in open(f'{RUN}/oriented.txt')}
    # orientation sanity: spherogram reads our PDs with the intended orientation (Hopf: s = -1 <-> sigma = +1)
    out, summary, new = [], Counter(), defaultdict(set)
    for o, rs in by_or.items():
        r0 = rs[0]
        s, sm = int(r0['s']), int(r0['s_m'])
        try:
            V = snappy.Link(pd_of[o]).seifert_matrix()
            signull, sigmax = sig_null(V)
        except Exception as e:
            signull, sigmax = None, None
        f, fm = F.get(o, {}), Fm.get(o, {})
        cl_B4 = max([abs(s), abs(sm)] + [abs(v) for v in (f.get('s2'), f.get('s3'), fm.get('s2'), fm.get('s3')) if v is not None]
                    + ([signull] if signull is not None else []))
        cl_bar = max([s] + [v for v in (f.get('s2'), f.get('s3')) if v is not None])
        cl_cp = max([sm] + [v for v in (fm.get('s2'), fm.get('s3')) if v is not None])
        ref_B4 = max(max(int(r['scp']), -int(r['sc']), int(r['scp_m']), -int(r['sc_m'])) for r in rs)
        ref_bar = max(int(r['scp']) for r in rs)
        ref_cp = max(int(r['scp_m']) for r in rs)
        row = dict(oriented=o, link=r0['link'], components=r0['components'], s=s, s_m=sm, sF2=f.get('s2'), sF3=f.get('s3'),
                   sF2_m=fm.get('s2'), sF3_m=fm.get('s3'), sig_null=signull, sig_max=sigmax,
                   classical_B4=cl_B4, refined_B4=ref_B4, classical_CP2bar=cl_bar, refined_CP2bar=ref_bar,
                   classical_CP2=cl_cp, refined_CP2=ref_cp)
        for side, c, rf in (('B4', cl_B4, ref_B4), ('CP2bar', cl_bar, ref_bar), ('CP2', cl_cp, ref_cp)):
            row[f'NEW_{side}'] = rf > c
            if rf > c: new[side].add(r0['link'])
            summary[(side, 'refined > s', ref_B4 > max(abs(s), abs(sm)) if side == 'B4' else rf > (s if side == 'CP2bar' else sm))] += 1
        out.append(row)
    with open(f'{HERE}/link_compare.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
    hopf = [r for r in out if r['link'] == 'L2a1']
    print('Hopf check (s, max|sigma|):', [(r['oriented'], r['s'], r['sig_max']) for r in hopf])
    print('s_F2 or s_F3 differs from s (L or mirror):',
          sum(1 for r in out if any(v is not None and v != t for v, t in ((r['sF2'], r['s']), (r['sF3'], r['s']), (r['sF2_m'], r['s_m']), (r['sF3_m'], r['s_m'])))))
    for side in ('B4', 'CP2bar', 'CP2'):
        n_or = sum(r[f'NEW_{side}'] for r in out)
        print(f'{side}: refined bound beats every compared classical bound on {n_or} oriented links, {len(new[side])} links; '
              f'examples {sorted(new[side])[:10]}')
