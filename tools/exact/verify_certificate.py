"""Independent check of a certificate from dgm_certificate.py, with plain Python integers (no PARI, own parser).
Checks, on the dumped complex (levels 1, 2, 3 = degrees -1, 0, 1):
  1. z is a cocycle of the even complex at h = 1 (entries a + b), and z = 0 on every generator with q < 0 (z in F_0);
  2. phi kills the image of d_{-1} (phi o d_{-1} = 0) and phi(z) = +-1, so [z] generates H^0 (which is Z);
  3. psi o d_0 = phi on every generator with q >= 2, so every cocycle in F_2 has phi = 0, i.e. class 0 (anchor < 2);
  4. ac is a cocycle of the odd complex on the q = 0 generators (entries a - b, equal q) and ac = z mod 2 there.
Together: q = 0 is completely reduced-full and q = 2 is not, so s~c = 0 for the dumped complex.
Usage: verify_certificate.py DUMP CERT.json"""
import json, sys
from fractions import Fraction
from math import lcm

def parse(path):
    f = open(path); head = f.readline().split(); assert head[0] == 'KJDUMP' and head[3] == 'reduce=true'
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
    z = [int(x) for x in C['z']]; phi = [int(x) for x in C['phi']]; ac = [int(x) for x in C['ac']]
    num = [int(x) for x in C['psi_num']]; den = [int(x) for x in C['psi_den']]
    Lm1, L0, L1 = L[1], L[2], L[3]
    assert [g[0] for g in Lm1] == [-1] * len(Lm1) and [g[0] for g in L0] == [0] * len(L0)
    assert [g[0] for g in L1] == [1] * len(L1)
    ok = True
    # 1
    low = [i for i, g in enumerate(L0) if g[1] < 0]
    c1a = all(z[i] == 0 for i in low)
    c1b = all(sum((a + b) * z[c] for (c, a, b) in g[2]) == 0 for g in L1)
    print('1. z in F_0:', c1a, '| d_0 z = 0:', c1b); ok &= c1a and c1b
    # 2
    col = [0] * len(Lm1)
    for r, g in enumerate(L0):
        for (c, a, b) in g[2]: col[c] += phi[r] * (a + b)
    c2a = all(x == 0 for x in col); v = sum(p * x for p, x in zip(phi, z))
    print('2. phi o d_{-1} = 0:', c2a, '| phi(z) =', v); ok &= c2a and abs(v) == 1
    # 3
    F2 = [i for i, g in enumerate(L0) if g[1] >= 2]; assert F2 == C['F2']
    D = lcm(*den); w = [n * (D // d) for n, d in zip(num, den)]
    acc = {c: 0 for c in F2}; F2s = set(F2)
    for r, g in enumerate(L1):
        if w[r] == 0: continue
        for (c, a, b) in g[2]:
            if c in F2s: acc[c] += w[r] * (a + b)
    c3 = all(acc[c] == D * phi[c] for c in F2)
    print('3. psi o d_0 = phi on q >= 2:', c3); ok &= c3
    # 4
    G0 = [i for i, g in enumerate(L0) if g[1] == 0]; assert G0 == C['G0']
    acv = {G0[t]: ac[t] for t in range(len(G0))}
    c4a = all(sum((a - b) * acv[c] for (c, a, b) in g[2] if L0[c][1] == 0) == 0 for g in L1 if g[1] == 0)
    c4b = all((acv[i] - z[i]) % 2 == 0 for i in G0)
    print('4. odd cocycle at q = 0:', c4a, '| ac = z mod 2 at q = 0:', c4b); ok &= c4a and c4b
    print('CERTIFICATE VALID: s~c = 0 for this dump' if ok else 'CERTIFICATE INVALID')

if __name__ == '__main__':
    main()
