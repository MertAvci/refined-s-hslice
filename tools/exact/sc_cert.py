"""Exact certificate for s~c of a KnotJob -scr dump (pass 1, reduced, mirror=false) when the integral anchor is 0.
Covers both outcomes, s~c = 0 and s~c = -2, with certificates that check_cert.py verifies with plain integers.

Model (as in dgm_certificate.py): levels 1, 2, 3 of the dump = homological degrees -1, 0, 1; even (Bar-Natan, h = 1)
entries a + b, filtration F_q = span of generators with q-degree >= q; odd entries a - b between generators of equal q;
the two agree mod 2 on the q-preserving part (f = identity on generators).

Always (s~c >= -2 at least):   z cycle of the even complex in F_0, phi o d_{-1} = 0, phi(z) = +-1.
  H^0 of the reduced complex at h = 1 is Z for a knot, so phi is an isomorphism H^0 -> Z and z generates.  Then q = -2 is
  completely full with w = 0 (z lies in F_0, so its part in degree -2 is zero).
Outcome 0 (lifting test passes at q = 0):
  ac integral odd cocycle on the q = 0 generators with ac = z2 (mod 2) there, z2 = z + d(w) still in F_0 (q = 0 full);
  psi rational on degree 1 with psi o d_0 = phi on the generators with q >= 2 (no cycle of F_2 generates: q = 2 not full).
Outcome -2 (lifting test fails at q = 0): lam in {0,1}^G0 (G0 = degree-0 generators with q = 0) and
  (b) ub integral on G0, ub = lam (mod 2), ub = rb . Od with rb rational (Od = odd d_0 on the q = 0 block): so lam kills
      every integral odd cocycle at q = 0 mod 2 (and hence every mod-2 boundary);
  (a) lam kills the mod-2 boundaries d_{-1} directly (redundant with (b), checked anyway);
  (c) uc integral on F_0, uc = lam - phi (mod 2) on F_0 (lam extended by 0 above q = 0), uc = rc . d_0|F_0 with rc
      rational: so lam(part of z' at q = 0) = phi(z') (mod 2) for every cycle z' in F_0.
  Then a cycle z' in F_0 whose q = 0 part is an odd cocycle plus a boundary mod 2 has phi(z') even, so no such z'
  generates: q = 0 is not completely full, and neither is any q >= 0.  s~c = -2.
Usage: sc_cert.py DUMP OUT.json"""
import json, sys, time
sys.path.insert(0, '.')
from dgm_load import load, matrices
from snappy import pari

pari.allocatemem(4 * 10**9)
T0 = time.time()
def log(*a): print(f'[{round(time.time() - T0)} s]', *a, flush=True)


def pm(D, rows, cols):
    ri = {r: i for i, r in enumerate(rows)}; ci = {c: j for j, c in enumerate(cols)}
    A = [[0] * len(cols) for _ in rows]
    for (r, c), v in D.items():
        if r in ri and c in ci: A[ri[r]][ci[c]] = v
    return pari.matrix(len(rows), len(cols), [x for row in A for x in row]) if rows and cols else None


def cols(M):
    r, c = [int(x) for x in pari.matsize(M)]
    return [[int(M[i, j]) for i in range(r)] for j in range(c)]


def kerint(M, n):
    """Z-basis (list of vectors of length n) of the integer kernel of M (n columns); M None means no rows."""
    if M is None: return [[int(i == j) for i in range(n)] for j in range(n)]
    K = pari.matkerint(M)
    return cols(K) if int(pari.matsize(K)[1]) else []


def xgcd_vec(v):
    """(g, a) with sum a_i v_i = g = gcd(v) >= 0."""
    g, a = 0, [0] * len(v)
    for i, x in enumerate(v):
        if x == 0: continue
        if g == 0:
            g, a[i] = abs(x), (1 if x > 0 else -1); continue
        r0, r1, s0, s1, t0, t1 = g, x, 1, 0, 0, 1
        while r1:
            qq = r0 // r1
            r0, r1, s0, s1, t0, t1 = r1, r0 - qq * r1, s1, s0 - qq * s1, t1, t0 - qq * t1
        if r0 < 0: r0, s0, t0 = -r0, -s0, -t0
        a = [s0 * y for y in a]; a[i] += t0; g = r0
    return g, a


def f2_solve(gens, target, n):
    """Coefficients c in F2 with sum c_i gens_i = target (mod 2), or None."""
    basis = {}
    for i, v in enumerate(gens):
        vec, comb = sum(1 << t for t in range(n) if v[t] % 2), 1 << i
        for b in sorted(basis, reverse=True):
            if vec >> b & 1: vec ^= basis[b][0]; comb ^= basis[b][1]
        if vec: basis[vec.bit_length() - 1] = (vec, comb)
    tv, comb = sum(1 << t for t in range(n) if target[t] % 2), 0
    for b in sorted(basis, reverse=True):
        if tv >> b & 1: tv ^= basis[b][0]; comb ^= basis[b][1]
    return None if tv else [i for i in range(len(gens)) if comb >> i & 1]


def f2_annihilator(gens, n):
    """Basis of {lam in F2^n : lam . g = 0 for all g in gens}."""
    rows = []
    for v in gens:
        vec = sum(1 << t for t in range(n) if v[t] % 2)
        for r in rows:
            if vec >> (r.bit_length() - 1) & 1: vec ^= r
        if vec:
            p = vec.bit_length() - 1
            rows = [r ^ vec if r >> p & 1 else r for r in rows] + [vec]
    piv = {r.bit_length() - 1: r for r in rows}
    out = []
    for fcol in range(n):
        if fcol in piv: continue
        lam = [0] * n; lam[fcol] = 1
        for p, r in piv.items():
            if r >> fcol & 1: lam[p] = 1
        out.append(lam)
    return out


def lift_to_rowspace(D, ncols, target):
    """Integral u with u = target (mod 2) and u in the rational row space of D (u kills ker_Z D), and rational r with
    r . D = u.  D is a PARI matrix (rows x ncols) or None.  Returns (u, r) or None."""
    K = kerint(D, ncols)
    if K:
        Kt = pari.matrix(len(K), ncols, [x for v in K for x in v])
        M = kerint(Kt, ncols)                       # lattice of integral u with u . k = 0 for every k in ker D
    else:
        M = [[int(i == j) for i in range(ncols)] for j in range(ncols)]
    sel = f2_solve(M, target, ncols)
    if sel is None: return None
    u = [sum(M[i][t] for i in sel) for t in range(ncols)]
    if D is None:
        assert all(x == 0 for x in u); return u, []
    nrows = int(pari.matsize(D)[0])
    r = pari.matinverseimage(pari.mattranspose(D), pari.matrix(ncols, 1, u))
    assert int(pari.matsize(r)[1]) == 1
    return u, [(int(pari.numerator(r[i, 0])), int(pari.denominator(r[i, 0]))) for i in range(nrows)]


def main():
    dump, out = sys.argv[1], sys.argv[2]
    head, L = load(dump)
    assert 'mirror=false' in head and 'reduce=true' in head, head
    qm1 = [g[1] for g in L[1]]; q0 = [g[1] for g in L[2]]; q1 = [g[1] for g in L[3]]
    n_m1, n0, n1 = len(qm1), len(q0), len(q1)
    D0 = matrices(L, 3); Dm = matrices(L, 2); Do = matrices(L, 3, odd=True)
    F0 = [c for c in range(n0) if q0[c] >= 0]; F2 = [c for c in range(n0) if q0[c] >= 2]
    G0 = [r for r in range(n0) if q0[r] == 0]; G1 = [r for r in range(n1) if q1[r] == 0]
    low_m1 = [c for c in range(n_m1) if qm1[c] < 0]; low0 = [r for r in range(n0) if q0[r] < 0]
    log(f'degrees -1/0/1: {n_m1}/{n0}/{n1}; F0 {len(F0)}, F2 {len(F2)}, q = 0 in degree 0/1: {len(G0)}/{len(G1)}')

    # z and phi: Ann(B^0) from the Smith transform of d_{-1}; cycles of F_0 from the integer kernel
    Mm = pm(Dm, range(n0), range(n_m1))
    U = pari.matsnf(Mm, 1)[0]; UM = U * Mm
    A = [[int(U[i, t]) for t in range(n0)] for i in range(n0) if all(UM[i, j] == 0 for j in range(n_m1))]
    ZF = kerint(pm(D0, range(n1), F0), len(F0))
    zs = [[0] * n0 for _ in ZF]
    for i, v in enumerate(ZF):
        for j, c in enumerate(F0): zs[i][c] = v[j]
    log(f'Ann(B^0) rank {len(A)}, cycles of F_0 rank {len(zs)}')
    # On cycles, Ann(B^0) factors through H^0 = Z: Phi[j][i] = A_j(z_i) = sgn * c_j * k_i (rank one).  k_i = class of
    # z_i, c_j = A_j(generator).  gcd(k) = 1 iff the cycles of F_0 generate H^0 (anchor >= 0); a combination of the A_j
    # with value +-1 on the generator is an isomorphism H^0 -> Z.
    Phi = [[sum(a[c] * z[c] for c in F0) for z in zs] for a in A]
    j0 = next((j for j, row in enumerate(Phi) if any(row)), None)
    if j0 is None:
        print('RESULT: anchor < 0 (no cycle of F_0 has a nonzero class); not covered by this script'); return
    i0 = next(i for i, x in enumerate(Phi[j0]) if x)
    gk, _ = xgcd_vec(Phi[j0]); k = [x // gk for x in Phi[j0]]
    gc, _ = xgcd_vec([row[i0] for row in Phi]); c = [row[i0] // gc for row in Phi]
    sgn = 1 if Phi[j0][i0] * c[j0] * k[i0] > 0 else -1
    assert all(Phi[j][i] == sgn * c[j] * k[i] for j in range(len(A)) for i in range(len(zs))), 'Phi is not rank one'
    g1, alpha = xgcd_vec(k); g2, beta = xgcd_vec(c)
    log('gcd of the classes of the cycles of F_0:', g1, '| gcd of the functional values:', g2)
    if g1 != 1:
        print(f'RESULT: anchor < 0 (the cycles of F_0 reach only {g1} times the generator); not covered'); return
    assert g2 == 1
    z = [sum(alpha[i] * zs[i][t] for i in range(len(zs))) for t in range(n0)]
    phi = [sum(beta[j] * A[j][t] for j in range(len(A))) for t in range(n0)]
    pz = sum(p * x for p, x in zip(phi, z)); assert abs(pz) == 1
    log('z in F_0 with phi(z) =', pz)

    # lifting test at q = 0 (as in dgm_certificate.py): x0 in R + W over F2 ?
    Od = pm(Do, G1, G0)
    ZO = kerint(Od, len(G0))
    KQ = kerint(pm(Dm, low0, low_m1), len(low_m1)) if low_m1 else []
    W = [[sum(Dm.get((r, low_m1[t]), 0) * w[t] for t in range(len(low_m1))) for r in G0] for w in KQ]
    x0 = [z[r] for r in G0]
    sel = f2_solve(ZO + W, x0, len(G0))
    cert = {'dump': dump, 'z': [str(x) for x in z], 'phi': [str(x) for x in phi], 'G0': G0, 'F0': F0, 'F2': F2}
    if sel is not None:
        ai = [i for i in sel if i < len(ZO)]; bj = [i - len(ZO) for i in sel if i >= len(ZO)]
        ac = [sum(ZO[i][t] for i in ai) for t in range(len(G0))]
        w = [0] * n_m1
        for j in bj:
            for t, c in enumerate(low_m1): w[c] += KQ[j][t]
        z2 = [z[r] + sum(Dm.get((r, c), 0) * w[c] for c in low_m1) for r in range(n0)]
        if F2:
            M2T = pari.mattranspose(pm(D0, range(n1), F2))
            ps = pari.matinverseimage(M2T, pari.matrix(len(F2), 1, [phi[c] for c in F2]))
            if int(pari.matsize(ps)[1]) == 0:
                print('RESULT: a cycle of F_2 generates (anchor >= 2); not covered'); return
            psi = [(int(pari.numerator(ps[i, 0])), int(pari.denominator(ps[i, 0]))) for i in range(n1)]
        else:
            psi = [(0, 1)] * n1
        cert.update(outcome='0', z=[str(x) for x in z2], ac=[str(x) for x in ac],
                    psi_num=[str(a) for a, _ in psi], psi_den=[str(b) for _, b in psi])
        json.dump(cert, open(out, 'w'))
        print('RESULT: s~c = 0 (certificate written)'); return

    # outcome -2: lam kills R + W, lam(x0) = 1
    ann = f2_annihilator(ZO + W, len(G0))
    lam = next((l for l in ann if sum(a * b for a, b in zip(l, x0)) % 2), None)
    if lam is None:
        for a_ in ann:
            for b_ in ann:
                l2 = [(x + y) % 2 for x, y in zip(a_, b_)]
                if sum(a * b for a, b in zip(l2, x0)) % 2: lam = l2; break
            if lam: break
    assert lam is not None, 'x0 not in R + W, so some annihilator must detect it'
    log('lifting test fails; lam found')
    rb = lift_to_rowspace(Od, len(G0), lam)
    assert rb is not None, '(b) failed: lam does not kill the integral odd cocycles mod 2'
    lamF = {c: 0 for c in F0}
    for t, r in enumerate(G0): lamF[r] = lam[t]
    target = [(lamF[c] - phi[c]) % 2 for c in F0]
    rc = lift_to_rowspace(pm(D0, range(n1), F0), len(F0), target)
    assert rc is not None, '(c) failed: lam(part at q = 0) differs from phi mod 2 on some cycle of F_0'
    cert.update(outcome='-2', lam=lam, ub=[str(x) for x in rb[0]], rb_num=[str(a) for a, _ in rb[1]],
                rb_den=[str(b) for _, b in rb[1]], G1=G1, uc=[str(x) for x in rc[0]],
                rc_num=[str(a) for a, _ in rc[1]], rc_den=[str(b) for _, b in rc[1]])
    json.dump(cert, open(out, 'w'))
    print('RESULT: s~c = -2 (certificate written)')


if __name__ == '__main__':
    main()
