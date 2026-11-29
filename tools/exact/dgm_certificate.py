"""Exact last step for a KnotJob -scr dump (pass 1): decide whether q = 0 is completely reduced-full, with an
integral certificate that plain integer arithmetic can check.  Model: the dumped unified complex (reduce=true);
levels 1, 2, 3 are homological degrees -1, 0, 1; even entries a + b at h = 1 (filtration F_q = span of generators with
q-degree >= q); odd entries a - b between generators of equal q; mod 2 the two agree (f = identity on generators).

Certificate for "s~c = 0" (anchor 0 and the lifting test passes):
  z    integral cocycle of the even complex, zero on generators with q < 0          (z in F_0, d z = 0)
  phi  integral functional on degree 0 with phi o d_{-1} = 0 and phi(z) = +-1       ([z] generates H^0 = Z)
  psi  rational functional on degree 1 with psi o d_0 = phi on generators q >= 2    (nothing in F_2 has a class)
  ac   integral odd cocycle on the q = 0 generators of degree 0, ac = z (mod 2) there
If the lifting test fails, the script prints an F2 functional lam that proves it (then s~c = -2).
Usage: dgm_certificate.py DUMP OUT.json"""
import json, sys, time
sys.path.insert(0, '.')
from dgm_load import load, matrices
from snappy import pari

pari.allocatemem(10 * 10**9)
T0 = time.time()
def log(*a): print(f'[{round(time.time() - T0)} s]', *a, flush=True)

def pm(D, rows, cols):
    ri = {r: i for i, r in enumerate(rows)}; ci = {c: j for j, c in enumerate(cols)}
    A = [[0] * len(cols) for _ in rows]
    for (r, c), v in D.items():
        if r in ri and c in ci: A[ri[r]][ci[c]] = v
    return pari.matrix(len(rows), len(cols), [x for row in A for x in row])

def cols(M):
    r, c = [int(x) for x in pari.matsize(M)]
    return [[int(M[i, j]) for i in range(r)] for j in range(c)]

def xgcd_vec(v):
    """coefficients a with sum a_i v_i = gcd(v) (>= 0)."""
    g, a = 0, [0] * len(v)
    for i, x in enumerate(v):
        if x == 0: continue
        if g == 0:
            g, a[i] = abs(x), (1 if x > 0 else -1); continue
        # extended gcd of g and x
        r0, r1, s0, s1, t0, t1 = g, x, 1, 0, 0, 1
        while r1:
            qq = r0 // r1
            r0, r1, s0, s1, t0, t1 = r1, r0 - qq * r1, s1, s0 - qq * s1, t1, t0 - qq * t1
        if r0 < 0: r0, s0, t0 = -r0, -s0, -t0
        a = [s0 * y for y in a]; a[i] += t0; g = r0
    return g, a

def main():
    dump, out = sys.argv[1], sys.argv[2]
    head, L = load(dump)
    qm1 = [g[1] for g in L[1]]; q0 = [g[1] for g in L[2]]; q1 = [g[1] for g in L[3]]
    n_m1, n0, n1 = len(qm1), len(q0), len(q1)
    D0 = matrices(L, 3); Dm = matrices(L, 2); Do = matrices(L, 3, odd=True)
    F0 = [c for c in range(n0) if q0[c] >= 0]; F2 = [c for c in range(n0) if q0[c] >= 2]
    low_m1 = [c for c in range(n_m1) if qm1[c] < 0]; low0 = [r for r in range(n0) if q0[r] < 0]
    G0 = [r for r in range(n0) if q0[r] == 0]; G1 = [r for r in range(n1) if q1[r] == 0]
    log(f'degrees -1/0/1: {n_m1}/{n0}/{n1} generators; F0 {len(F0)}, F2 {len(F2)}, q=0 in degree 0/1: {len(G0)}/{len(G1)}')

    # H^0 is torsion-free iff all elementary divisors of d_{-1} are 1
    Mm = pm(Dm, range(n0), range(n_m1))
    snf = [abs(int(x)) for x in pari.matsnf(Mm) if int(x) != 0]
    log('d_{-1}: rank', len(snf), 'elementary divisors != 1:', [x for x in snf if x != 1])
    Mfull = pm(D0, range(n1), range(n0))
    r0 = int(pari.matrank(Mfull)); log('rank d_0:', r0, '=> dim H^0 =', n0 - r0 - len(snf))

    # 1. Z-basis of the cocycles in F0, and of the functionals vanishing on B^0
    import os
    if os.path.exists(out + '.zphi.json'):
        zc = json.load(open(out + '.zphi.json')); z = [int(x) for x in zc['z']]; phi = [int(x) for x in zc['phi']]
        log('z, phi from cache; phi(z) =', sum(p * x for p, x in zip(phi, z)))
        return finish(z, phi, out, dump, D0, Dm, Do, F2, low_m1, low0, G0, G1, n_m1, n0, n1)
    cache = out + '.KZ.json'
    if os.path.exists(cache):
        Z = [[int(x) for x in v] for v in json.load(open(cache))]; log('Z-basis of Z^0(F0) from cache:', len(Z))
    else:
        KZ = pari.matrixqz(pari.matker(pm(D0, range(n1), F0)), -2); log('Z-basis of Z^0(F0):', pari.matsize(KZ))
        Z = cols(KZ); json.dump([[str(x) for x in v] for v in Z], open(cache, 'w'))
    # Z-basis of Ann(B^0) = the rows of U (unimodular, U d_{-1} V = Smith form) whose product with d_{-1} is zero
    U = pari.matsnf(Mm, 1)[0]; UM = U * Mm
    nr = int(pari.matsize(U)[0]); nc = int(pari.matsize(Mm)[1])
    A = [[int(U[i, t]) for t in range(n0)] for i in range(nr) if all(UM[i, j] == 0 for j in range(nc))]
    log('Z-basis of Ann(B^0) from the Smith transform:', len(A))
    zs = [[0] * n0 for _ in Z]
    for i, v in enumerate(Z):
        for j, c in enumerate(F0): zs[i][c] = v[j]
    Phi = [[sum(a[c] * z[c] for c in F0) for z in zs] for a in A]      # Phi[j][i] = phi_j(z_i) = c_j k_i
    j0 = next(j for j, row in enumerate(Phi) if any(row)); i0 = next(i for i, x in enumerate(Phi[j0]) if x)
    gk, _ = xgcd_vec(Phi[j0]); k = [x // gk for x in Phi[j0]]
    gc, _ = xgcd_vec([row[i0] for row in Phi]); c = [row[i0] // gc for row in Phi]
    sgn = 1 if Phi[j0][i0] * c[j0] * k[i0] > 0 else -1
    assert all(Phi[j][i] == sgn * c[j] * k[i] for j in range(len(A)) for i in range(len(zs))), 'Phi is not rank one'
    g1, alpha = xgcd_vec(k); g2, beta = xgcd_vec(c)
    log('gcd of classes of cocycles in F0:', g1, '| gcd of functional values:', g2)
    if g1 != 1:
        print('RESULT: anchor < 0 (no cocycle in F0 generates H^0)'); return
    z = [sum(alpha[i] * zs[i][t] for i in range(len(zs))) for t in range(n0)]
    phi = [sum(beta[j] * A[j][t] for j in range(len(A))) for t in range(n0)]
    val = sum(p * x for p, x in zip(phi, z)); log('phi(z) =', val)
    assert abs(val) == 1
    json.dump({'z': [str(x) for x in z], 'phi': [str(x) for x in phi]}, open(out + '.zphi.json', 'w'))
    return finish(z, phi, out, dump, D0, Dm, Do, F2, low_m1, low0, G0, G1, n_m1, n0, n1)


def finish(z, phi, out, dump, D0, Dm, Do, F2, low_m1, low0, G0, G1, n_m1, n0, n1):

    # 2. psi: psi o d_0 = phi on F2 (then every cocycle in F2 has phi = 0, so the class is 0)
    M2T = pari.mattranspose(pm(D0, range(n1), F2))
    psi = pari.matinverseimage(M2T, pari.vector(len(F2), [phi[c] for c in F2]).mattranspose())
    log('psi type', psi.type(), 'size', pari.matsize(psi) if psi.type() == 't_MAT' else len(psi))
    if psi.type() == 't_MAT':
        if int(pari.matsize(psi)[1]) == 0:
            print('RESULT: some cocycle in F2 has a nonzero class: anchor >= 2'); return
        ent = [psi[i, 0] for i in range(n1)]
    else:
        if len(psi) == 0:
            print('RESULT: some cocycle in F2 has a nonzero class: anchor >= 2'); return
        ent = [psi[i] for i in range(n1)]
    psi = [int(pari.numerator(x)) for x in ent], [int(pari.denominator(x)) for x in ent]
    log('psi found')

    # 3. lifting test at q = 0
    Od = pm(Do, G1, G0)                                               # odd d: q=0 part of degree 0 -> degree 1
    ZO = cols(pari.matrixqz(pari.matker(Od), -2)); log('integral odd cocycles at q=0: rank', len(ZO))
    dQ = pm(Dm, low0, low_m1); KQ = cols(pari.matrixqz(pari.matker(dQ), -2))
    E = [[Dm.get((r, cc), 0) for cc in low_m1] for r in G0]
    W = [[sum(E[r][t] * w[t] for t in range(len(low_m1))) for r in range(len(G0))] for w in KQ]
    x0 = [z[r] % 2 for r in G0]
    # solve x0 = sum a_i ZO_i + sum b_j W_j over F2
    gens = [[x % 2 for x in v] for v in ZO] + [[x % 2 for x in w] for w in W]
    n = len(G0); rows = [(sum(1 << t for t in range(n) if v[t]), 1 << i) for i, v in enumerate(gens)]
    basis = {}                                                         # pivot bit -> (vector, combination)
    for vec, comb in rows:
        for b in sorted(basis, reverse=True):
            if vec >> b & 1: vec ^= basis[b][0]; comb ^= basis[b][1]
        if vec: basis[vec.bit_length() - 1] = (vec, comb)
    target, comb = sum(1 << t for t in range(n) if x0[t]), 0
    for b in sorted(basis, reverse=True):
        if target >> b & 1: target ^= basis[b][0]; comb ^= basis[b][1]
    if target:
        print('RESULT: lifting test FAILS at q = 0: s~c = -2 (x0 is not in R + W over F2)'); return
    ai = [i for i in range(len(ZO)) if comb >> i & 1]; bj = [j for j in range(len(W)) if comb >> (len(ZO) + j) & 1]
    ac = [sum(ZO[i][t] for i in ai) for t in range(n)]
    wlow = [sum(KQ[j][t] for j in bj) for t in range(len(low_m1))]
    w = [0] * n_m1
    for t, cc in enumerate(low_m1): w[cc] = wlow[t]
    dz = [sum(Dm.get((r, cc), 0) * w[cc] for cc in low_m1) for r in range(n0)]
    z2 = [z[r] + dz[r] for r in range(n0)]
    json.dump({'dump': dump, 'z': [str(x) for x in z2], 'phi': [str(x) for x in phi],
               'psi_num': [str(x) for x in psi[0]], 'psi_den': [str(x) for x in psi[1]],
               'ac': [str(x) for x in ac], 'G0': G0, 'F2': F2}, open(out, 'w'))
    log('certificate written to', out)
    print('RESULT: q = 0 is completely reduced-full (certificate found): s~c = 0')

if __name__ == '__main__':
    main()
