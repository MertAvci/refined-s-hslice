"""Dual of a KnotJob dump (KJDUMP format, as written by KnotJob_dump.jar and by DGm's Dump.java): the same complex read
backwards, which should be the complex of the mirror image. Output level k = input level L-1-k (degree t -> -t),
q -> -q, and an arrow c -> g with entry (a, b) becomes g* -> c* with the same (a, b): the transpose, for the even
entries a + b and the odd entries a - b alike. Generator order inside a level is kept.
Purpose: certify s~c of a knot from the saved complex of its mirror (P1's friend from DGm's pass 1, 27 Nov 2026).
My derivation, unchecked by an expert: that KnotJob's reduced pass-1 complex of the mirror, dualized this way, is a
valid input for the knot itself. validate_dual.py tests it where both sides are known.
Usage: dual_dump.py IN OUT"""
import os, sys


def dualize(src, dst):
    f = open(src); head = f.readline().split(); assert head[0] == 'KJDUMP'
    nl = int(head[4].split('=')[1]); L = []
    for k in range(nl):
        n = int(f.readline().split()[2]); gens = []
        for j in range(n):
            g = f.readline().split(); arr = [f.readline().split() for _ in range(int(g[3]))]
            gens.append((int(g[1]), int(g[2]), [(int(a[1]), a[2], a[3]) for a in arr]))
        L.append(gens)
    assert f.readline().strip() == 'END'
    out = []
    for k in range(nl):                       # out[k] = dual of L[s], s = nl-1-k
        s = nl - 1 - k
        inc = [[] for _ in L[s]]              # arrows into c* come from arrows c -> g, g in L[s+1] = dual out[k-1]
        if s + 1 < nl:
            for gi, (h, q, arr) in enumerate(L[s + 1]):
                for (c, a, b) in arr: inc[c].append((gi, a, b))
        out.append([(-h, -q, inc[j]) for j, (h, q, _) in enumerate(L[s])])
    with open(dst, 'w') as o:
        o.write(' '.join(head[:5] + [f'dual_of={os.path.basename(src)}']) + '\n')
        for k, gens in enumerate(out):
            o.write(f'L {k} {len(gens)}\n')
            for (h, q, arr) in gens:
                o.write(f'G {h} {q} {len(arr)}\n')
                for (c, a, b) in arr: o.write(f'A {c} {a} {b}\n')
        o.write('END\n')


if __name__ == '__main__':
    dualize(sys.argv[1], sys.argv[2])
