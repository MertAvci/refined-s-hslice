package khi;

/**
 * The even differentials on the cube for the Frobenius algebras with basis {1, X}:
 *   X^2 = hX + t,  Delta(1) = 1(x)X + X(x)1 - h 1(x)1,  Delta(X) = X(x)X + t 1(x)1.
 * (h, t) = (0, 0) is Khovanov's algebra, (1, 0) the Bar-Natan algebra of [DLS] section 2.1 at h = 1, (0, 1) Lee's.
 * The edge that changes crossing i at vertex v carries the sign (-1)^(number of 1-entries of v before i).
 * In the quotient complexes (stage 3) terms with X on the marked circle are dropped (X acts by 0). The subcomplex
 * X_p D (stage 4) is closed under the differential; this is checked on every term.
 */
final class EvenDiff {
    private EvenDiff() { }

    static void build(Fam fam, int member, Gens g, int h, int tt) {
        Cube cube = g.cube;
        PD pd = cube.pd;
        int n = cube.n, ne = cube.ne;
        int[] nmap = new int[32];
        if (g.reduced && tt != 0) throw new IllegalArgumentException("the reduced complex needs t = 0");
        for (int v = 0; v < cube.nv; v++) {
            int k = cube.nc[v];
            byte[] cv = cube.circ[v];
            int cnt = g.count(v);
            for (int i = 0; i < n; i++) {
                if ((v >> i & 1) != 0) continue;
                int w = v | (1 << i);
                byte[] cw = cube.circ[w];
                int sign = (Integer.bitCount(v & ((1 << i) - 1)) & 1) == 0 ? 1 : -1;
                int a = pd.x[i][0], b = pd.x[i][1], c = pd.x[i][2];
                for (int e = 0; e < ne; e++) nmap[cv[e]] = cw[e];
                if (cube.nc[w] == k - 1) {
                    int A = cv[a], B = cv[c], Mc = cw[a];
                    if (A == B) throw new IllegalStateException("merge expected");
                    for (int l = 0; l < cnt; l++) {
                        int S = g.set(v, l);
                        int src = g.base[v] + l;
                        boolean inA = (S >> A & 1) != 0, inB = (S >> B & 1) != 0;
                        int Sm = mapBits(S & ~(1 << A) & ~(1 << B), nmap);
                        if (!inA && !inB) emit(fam, member, g, src, w, Sm, sign);
                        else if (inA != inB) emit(fam, member, g, src, w, Sm | (1 << Mc), sign);
                        else {
                            if (h != 0) emit(fam, member, g, src, w, Sm | (1 << Mc), sign * h);
                            if (tt != 0) emit(fam, member, g, src, w, Sm, sign * tt);
                        }
                    }
                } else {
                    int Z = cv[a], P = cw[a], Q = cw[b];
                    if (P == Q || cv[c] != Z) throw new IllegalStateException("split expected");
                    for (int l = 0; l < cnt; l++) {
                        int S = g.set(v, l);
                        int src = g.base[v] + l;
                        int Sm = mapBits(S & ~(1 << Z), nmap);
                        if ((S >> Z & 1) == 0) {
                            emit(fam, member, g, src, w, Sm | (1 << P), sign);
                            emit(fam, member, g, src, w, Sm | (1 << Q), sign);
                            if (h != 0) emit(fam, member, g, src, w, Sm, -sign * h);
                        } else {
                            emit(fam, member, g, src, w, Sm | (1 << P) | (1 << Q), sign);
                            if (tt != 0) emit(fam, member, g, src, w, Sm, sign * tt);
                        }
                    }
                }
            }
        }
    }

    static int mapBits(int S, int[] nmap) {
        int r = 0;
        while (S != 0) {
            int low = Integer.numberOfTrailingZeros(S);
            r |= 1 << nmap[low];
            S &= S - 1;
        }
        return r;
    }

    private static void emit(Fam fam, int member, Gens g, int src, int w, int S, int coef) {
        if (!g.belongs(w, S)) {
            if (g.mode == Gens.SUB) throw new IllegalStateException("the subcomplex X_p D is not closed under the differential");
            return;
        }
        fam.add(member, src, g.idx(w, S), coef);
    }
}
