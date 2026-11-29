"""Independent check of a certificate from sc_cert.py, with plain Python integers and fractions (no PARI, own parser).
On the dumped complex (levels 1, 2, 3 = degrees -1, 0, 1; even entries a + b; odd entries a - b between generators of
equal q):
  1. z is a cycle of the even complex in F_0 (z = 0 where q < 0); phi o d_{-1} = 0; phi(z) = +-1.
     [H^0 = Z for a knot, so phi is an isomorphism H^0 -> Z and z generates; q = -2 is completely full with w = 0.]
  outcome 0:
  2. psi o d_0 = phi on the generators with q >= 2 (every cycle of F_2 has phi = 0: q = 2 is not full);
  3. ac is an odd cocycle on the q = 0 generators and ac = z (mod 2) there (q = 0 is completely full).
  outcome -2:
  2. (b) ub = rb . Od exactly (Od = odd d_0 from the q = 0 generators of degree 0 to those of degree 1), ub integral,
     ub = lam (mod 2): lam kills every integral odd cocycle at q = 0 mod 2;
     (a) lam kills the q-preserving part of d_{-1} at q = 0 mod 2 (the mod-2 boundaries);
  3. (c) uc = rc . d_0|F_0 exactly, uc integral, uc = lam - phi (mod 2) on F_0 (lam extended by 0 above q = 0):
     lam(part at q = 0 of z') = phi(z') (mod 2) for every cycle z' of F_0.
     So no cycle of F_0 whose q = 0 part is an odd cocycle plus a boundary mod 2 generates H^0: q = 0 is not full.
Usage: check_cert.py DUMP CERT.json"""
import json, sys
from fractions import Fraction


def parse(path):
    f = open(path); head = f.readline().split()
    assert head[0] == 'KJDUMP' and 'reduce=true' in head and 'mirror=false' in head, head
    levels = []
    for k in range(int(head[4].split('=')[1])):
        n = int(f.readline().split()[2]); gens = []
        for j in range(n):
            g = f.readline().split(); arr = []
            for i in range(int(g[3])):
                a = f.readline().split(); arr.append((int(a[1]), int(a[2], 16), int(a[3], 16)))
            gens.append((int(g[1]), int(g[2]), arr))
        levels.append(gens)
    assert f.readline().strip() == 'END'
    return levels


def main():
    L = parse(sys.argv[1]); C = json.load(open(sys.argv[2]))
    Lm1, L0, L1 = L[1], L[2], L[3]
    assert {g[0] for g in Lm1} <= {-1} and {g[0] for g in L0} <= {0} and {g[0] for g in L1} <= {1}
    F0 = [i for i, g in enumerate(L0) if g[1] >= 0]; G0 = [i for i, g in enumerate(L0) if g[1] == 0]
    F2 = [i for i, g in enumerate(L0) if g[1] >= 2]; assert F0 == C['F0'] and G0 == C['G0'] and F2 == C['F2']
    z = [int(x) for x in C['z']]; phi = [int(x) for x in C['phi']]
    ok = True
    c1a = all(z[i] == 0 for i, g in enumerate(L0) if g[1] < 0)
    c1b = all(sum((a + b) * z[c] for (c, a, b) in g[2]) == 0 for g in L1)
    col = [0] * len(Lm1)
    for r, g in enumerate(L0):
        for (c, a, b) in g[2]: col[c] += phi[r] * (a + b)
    c1c = all(x == 0 for x in col); v = sum(p * x for p, x in zip(phi, z))
    print('1. z in F_0:', c1a, '| d_0 z = 0:', c1b, '| phi o d_{-1} = 0:', c1c, '| phi(z) =', v)
    ok &= c1a and c1b and c1c and abs(v) == 1
    if C['outcome'] == '0':
        num = [int(x) for x in C['psi_num']]; den = [int(x) for x in C['psi_den']]
        psi = [Fraction(n, d) for n, d in zip(num, den)]
        acc = {c: Fraction(0) for c in F2}
        for r, g in enumerate(L1):
            if psi[r] == 0: continue
            for (c, a, b) in g[2]:
                if c in acc: acc[c] += psi[r] * (a + b)
        c2 = all(acc[c] == phi[c] for c in F2)
        print('2. psi o d_0 = phi on q >= 2:', c2, f'({len(F2)} generators)'); ok &= c2
        ac = {G0[t]: int(x) for t, x in enumerate(C['ac'])}
        c3a = all(sum((a - b) * ac[c] for (c, a, b) in g[2] if c in ac) == 0 for g in L1 if g[1] == 0)
        c3b = all((ac[i] - z[i]) % 2 == 0 for i in G0)
        print('3. ac odd cocycle at q = 0:', c3a, '| ac = z mod 2 at q = 0:', c3b); ok &= c3a and c3b
        print('CERTIFICATE VALID: s~c = 0 for this dump' if ok else 'CERTIFICATE INVALID'); return
    assert C['outcome'] == '-2'
    lam = {G0[t]: int(x) for t, x in enumerate(C['lam'])}; assert set(lam.values()) <= {0, 1}
    G1 = C['G1']; assert G1 == [i for i, g in enumerate(L1) if g[1] == 0]
    ub = {G0[t]: int(x) for t, x in enumerate(C['ub'])}
    rb = {G1[t]: Fraction(int(n), int(d)) for t, (n, d) in enumerate(zip(C['rb_num'], C['rb_den']))}
    accb = {c: Fraction(0) for c in G0}
    for r in G1:
        for (c, a, b) in L1[r][2]:
            if c in accb: accb[c] += rb[r] * (a - b)
    c2b = all(accb[c] == ub[c] for c in G0) and all((ub[c] - lam[c]) % 2 == 0 for c in G0)
    colm = {}
    for r in G0:
        for (c, a, b) in L0[r][2]:
            if Lm1[c][1] == 0: colm[c] = colm.get(c, 0) + lam[r] * (a + b)
    c2a = all(x % 2 == 0 for x in colm.values())
    print('2. (b) ub = rb . Od, ub = lam mod 2:', c2b, '| (a) lam kills mod-2 boundaries at q = 0:', c2a)
    ok &= c2b and c2a
    uc = {F0[t]: int(x) for t, x in enumerate(C['uc'])}
    rc = [Fraction(int(n), int(d)) for n, d in zip(C['rc_num'], C['rc_den'])]
    accc = {c: Fraction(0) for c in F0}
    for r, g in enumerate(L1):
        if rc[r] == 0: continue
        for (c, a, b) in g[2]:
            if c in accc: accc[c] += rc[r] * (a + b)
    c3 = all(accc[c] == uc[c] for c in F0) and all((uc[c] - (lam.get(c, 0) - phi[c])) % 2 == 0 for c in F0)
    print('3. (c) uc = rc . d_0|F_0, uc = lam - phi mod 2 on F_0:', c3); ok &= c3
    print('CERTIFICATE VALID: s~c = -2 for this dump' if ok else 'CERTIFICATE INVALID')


if __name__ == '__main__':
    main()
