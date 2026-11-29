package khi;

import java.math.BigInteger;
import java.util.ArrayList;
import java.util.HashMap;

/**
 * The invariants of a (small) even-odd triple, following Dunfield, Lipshitz and Schuetz [DLS].
 *
 * Input: a small complex with an even member E (the Bar-Natan complex at h = 1, filtered by q) and an odd member O
 * (graded) on the same generators, congruent mod 2 on entries of jump 0, so that f is the identity.
 *
 * Model ([DLS] section 3.3 and the proof of Lemma 6.8): H^{0,q}(D) = H^0(F_q E), where F_q E is spanned by the
 * generators of degree >= q; i is induced by F_q E -> E; p takes the degree-q components of a cycle mod 2.
 *
 * For each level q:
 *   Z_q   = integer cycles of E^0 supported in degrees >= q;
 *   Lam   = integral functionals on E^0 that vanish on boundaries and induce H^0(E) = Z^rho (rho = 1 reduced, 2 unreduced);
 *   W_q   = mod-2 reductions of the integral cycles of O in bidegree (0, q), plus the mod-2 boundaries;
 *   L_q   = { a in Z_q : (degree-q part of a) mod 2 lies in W_q }.
 * q is completely (half-)full if Lam(L_q) contains a primitive vector, completely full if Lam(L_q) = Z^rho.
 * The "odd" versions are the same over F_2.
 */
final class Leo {
    static final class Level {
        int q;
        BigInteger d1 = BigInteger.ZERO;   // gcd of all coordinates of Lam(Z_q)
        boolean prim, surj;                // Lam(Z_q) contains a primitive vector / is everything
        int dimQ, dim2, dim3;              // dimension of the image of H^0(F_q) in H^0 over Q, F_2, F_3
        boolean cHalf, cFull, oHalf, oFull;
        F2 W;                              // the subspace W_q (for comparisons between odd complexes)

        @Override public String toString() {
            return "q=" + q + " d1=" + d1 + (surj ? " surj" : "") + " dims=" + dimQ + "," + dim2 + "," + dim3
                    + (cHalf ? " cHalf" : "") + (cFull ? " cFull" : "") + (oHalf ? " oHalf" : "") + (oFull ? " oFull" : "");
        }
    }

    static final class Out {
        int rho;
        final ArrayList<Level> levels = new ArrayList<>();
        final ArrayList<String> problems = new ArrayList<>();
        /** reduced invariants: s_Z, s~c, s~o and s over Q, F2, F3 */
        Integer sZ, sc, so, sQ, s2, s3;
        /** unreduced invariants */
        Integer sZplus, sZminus, rc, scU, ro, soU, sQplus, sQminus, s2plus, s2minus, s3plus, s3minus;

        String summary() {
            StringBuilder sb = new StringBuilder();
            for (Level l : levels) sb.append("  ").append(l).append('\n');
            return sb.toString();
        }
    }

    private Leo() { }

    private interface Pred { boolean test(Level l); }

    /** the largest level with the property; the levels are in decreasing order and the last one always has it */
    private static Integer top(Out o, Pred p, String what) {
        Integer res = null;
        boolean seen = false;
        for (Level l : o.levels) {
            boolean b = p.test(l);
            if (b && res == null) res = l.q;
            if (seen && !b) o.problems.add(what + " is not monotone at q = " + l.q);
            if (b) seen = true;
        }
        if (res == null) o.problems.add(what + " holds at no level");
        return res;
    }

    static Out run(Small sm, int even, int odd, ArrayList<HashMap<Integer, BigInteger>> canon) {
        Out o = new Out();
        int[] gM = sm.gens(-1), g0 = sm.gens(0), g1 = sm.gens(1);
        int nm = gM.length, n0 = g0.length, n1 = g1.length;
        BigInteger[][] A = sm.matrix(even, 0), D = sm.matrix(even, -1);
        BigInteger[][] AO = sm.matrix(odd, 0), DO = sm.matrix(odd, -1);
        int[] q0 = new int[n0], q1 = new int[n1], qm = new int[nm];
        for (int i = 0; i < n0; i++) q0[i] = sm.q[g0[i]];
        for (int i = 0; i < n1; i++) q1[i] = sm.q[g1[i]];
        for (int i = 0; i < nm; i++) qm[i] = sm.q[gM[i]];
        if (n0 == 0) { o.problems.add("no generators in degree 0"); return o; }

        // ---- the functionals Lam
        ZM.Ech ce = ZM.colEchelon(A, n1, n0, true);
        int r = ce.rank, k = n0 - r;
        BigInteger[][] VD = ZM.mul(ce.V, D, n0, n0, nm);
        for (int i = 0; i < r; i++) for (int j = 0; j < nm; j++) if (VD[i][j].signum() != 0) { o.problems.add("d o d != 0 in the even complex"); return o; }
        BigInteger[][] Y = new BigInteger[k][];
        for (int i = 0; i < k; i++) Y[i] = VD[r + i];
        BigInteger[][] lk = ZM.kernel(ZM.transpose(Y, k, nm), nm, k);
        int rho = lk.length;
        o.rho = rho;
        if (rho != 1 && rho != 2) { o.problems.add("H^0 of the even complex has rank " + rho); return o; }
        ArrayList<BigInteger> inv = ZM.snf(Y, k, nm);
        if (inv.size() != k - rho) o.problems.add("rank mismatch for H^0 of the even complex");
        for (BigInteger d : inv) if (!d.equals(BigInteger.ONE)) { o.problems.add("H^0 of the even complex has torsion (" + d + ")"); break; }
        BigInteger[][] Lam = ZM.zeros(rho, n0);
        for (int a = 0; a < rho; a++)
            for (int i = 0; i < k; i++) {
                BigInteger c = lk[a][i];
                if (c.signum() == 0) continue;
                for (int j = 0; j < n0; j++) if (ce.V[r + i][j].signum() != 0) Lam[a][j] = Lam[a][j].add(c.multiply(ce.V[r + i][j]));
            }
        for (int a = 0; a < rho; a++)
            for (int j = 0; j < nm; j++) {
                BigInteger s = BigInteger.ZERO;
                for (int i = 0; i < n0; i++) if (D[i][j].signum() != 0) s = s.add(Lam[a][i].multiply(D[i][j]));
                if (s.signum() != 0) { o.problems.add("the functional does not vanish on boundaries"); return o; }
            }
        // dimension of H^0 over F_2 and F_3 must be rho as well
        for (long p : new long[] {2, 3}) {
            int dim = n0 - ZM.rankModP(ZM.modP(A, n1, n0, p), n1, n0, p) - ZM.rankModP(ZM.modP(D, n0, nm, p), n0, nm, p);
            if (dim != rho) o.problems.add("H^0 of the even complex over F_" + p + " has dimension " + dim);
        }
        // the canonical cycles must generate H^0
        if (canon != null) {
            int[] pos = new int[sm.n];
            java.util.Arrays.fill(pos, -1);
            for (int i = 0; i < n0; i++) pos[g0[i]] = i;
            BigInteger[][] cm = ZM.zeros(rho, canon.size());
            for (int c = 0; c < canon.size(); c++) {
                BigInteger[] vec = new BigInteger[n0];
                java.util.Arrays.fill(vec, BigInteger.ZERO);
                for (java.util.Map.Entry<Integer, BigInteger> e : canon.get(c).entrySet()) {
                    if (pos[e.getKey()] < 0) { o.problems.add("canonical chain outside degree 0"); return o; }
                    vec[pos[e.getKey()]] = e.getValue();
                }
                for (int i = 0; i < n1; i++) {
                    BigInteger s = BigInteger.ZERO;
                    for (int j = 0; j < n0; j++) if (A[i][j].signum() != 0 && vec[j].signum() != 0) s = s.add(A[i][j].multiply(vec[j]));
                    if (s.signum() != 0) { o.problems.add("the image of a canonical cycle is not a cycle"); return o; }
                }
                for (int a = 0; a < rho; a++) {
                    BigInteger s = BigInteger.ZERO;
                    for (int j = 0; j < n0; j++) if (vec[j].signum() != 0) s = s.add(Lam[a][j].multiply(vec[j]));
                    cm[a][c] = s;
                }
            }
            if (canon.size() != rho || !isUnimodular(cm, rho)) o.problems.add("the canonical cycles do not generate H^0 of the even complex");
        }

        // ---- the levels
        int qmax = Integer.MIN_VALUE, qmin = Integer.MAX_VALUE;
        for (int x : q0) { qmax = Math.max(qmax, x); qmin = Math.min(qmin, x); }
        long[] lamMod2 = null;
        for (int qq = qmax; qq >= qmin - 2; qq -= 2) {
            Level L = new Level();
            L.q = qq;
            int nq = 0;
            int[] cols = new int[n0];
            for (int i = 0; i < n0; i++) if (q0[i] >= qq) cols[nq++] = i;
            BigInteger[][] Nq = new BigInteger[n1][nq];
            for (int i = 0; i < n1; i++) for (int j = 0; j < nq; j++) Nq[i][j] = A[i][cols[j]];
            BigInteger[][] Zq = ZM.kernel(Nq, n1, nq);
            int rq = Zq.length;
            BigInteger[][] img = ZM.zeros(rho, rq);
            for (int a = 0; a < rho; a++)
                for (int t = 0; t < rq; t++) {
                    BigInteger s = BigInteger.ZERO;
                    for (int j = 0; j < nq; j++) if (Zq[t][j].signum() != 0) s = s.add(Lam[a][cols[j]].multiply(Zq[t][j]));
                    img[a][t] = s;
                }
            L.d1 = gcdAll(img, rho, rq);
            L.prim = L.d1.equals(BigInteger.ONE);
            L.surj = isEverything(img, rho, rq);
            L.dimQ = ZM.rank(img, rho, rq);

            // generators of degree exactly qq, as positions in cols
            int mq = 0;
            int[] gq = new int[nq];
            for (int j = 0; j < nq; j++) if (q0[cols[j]] == qq) gq[mq++] = j;
            F2 W = new F2(mq);
            {
                int nr = 0;
                int[] rows = new int[n1];
                for (int i = 0; i < n1; i++) if (q1[i] == qq) rows[nr++] = i;
                BigInteger[][] blk = new BigInteger[nr][mq];
                for (int i = 0; i < nr; i++) for (int j = 0; j < mq; j++) blk[i][j] = AO[rows[i]][cols[gq[j]]];
                for (BigInteger[] z : ZM.kernel(blk, nr, mq)) {
                    long[] v = new long[W.wc];
                    for (int j = 0; j < mq; j++) if (z[j].testBit(0)) F2.set(v, j);
                    W.add(v);
                }
                for (int x = 0; x < nm; x++) {
                    if (qm[x] != qq) continue;
                    long[] v = new long[W.wc];
                    for (int j = 0; j < mq; j++) if (DO[cols[gq[j]]][x].testBit(0)) F2.set(v, j);
                    W.add(v);
                }
            }
            L.W = W;
            // complete versions: the lattice L_q is generated by 2 Z_q and by the combinations whose leading part lies in W
            {
                ArrayList<long[]> red = new ArrayList<>();
                for (int t = 0; t < rq; t++) {
                    long[] v = new long[W.wc];
                    for (int j = 0; j < mq; j++) if (Zq[t][gq[j]].testBit(0)) F2.set(v, j);
                    red.add(W.reduce(v));
                }
                ArrayList<long[]> K = F2.relations(red);
                BigInteger[][] gen = ZM.zeros(rho, rq + K.size());
                for (int a = 0; a < rho; a++) {
                    for (int t = 0; t < rq; t++) gen[a][t] = img[a][t].shiftLeft(1);
                    for (int c = 0; c < K.size(); c++) {
                        BigInteger s = BigInteger.ZERO;
                        for (int t = 0; t < rq; t++) if (F2.bit(K.get(c), t)) s = s.add(img[a][t]);
                        gen[a][rq + c] = s;
                    }
                }
                L.cHalf = gcdAll(gen, rho, rq + K.size()).equals(BigInteger.ONE);
                L.cFull = isEverything(gen, rho, rq + K.size());
            }
            // versions over F_2
            {
                long[][] Z2 = ZM.kernelModP(ZM.modP(Nq, n1, nq, 2), n1, nq, 2);
                int r2 = Z2.length;
                long[][] lam2 = new long[rho][r2];
                for (int a = 0; a < rho; a++)
                    for (int t = 0; t < r2; t++) {
                        long s = 0;
                        for (int j = 0; j < nq; j++) if (Z2[t][j] != 0 && Lam[a][cols[j]].testBit(0)) s ^= 1;
                        lam2[a][t] = s;
                    }
                L.dim2 = rankF2(lam2, rho, r2);
                ArrayList<long[]> red = new ArrayList<>();
                for (int t = 0; t < r2; t++) {
                    long[] v = new long[W.wc];
                    for (int j = 0; j < mq; j++) if (Z2[t][gq[j]] != 0) F2.set(v, j);
                    red.add(W.reduce(v));
                }
                ArrayList<long[]> K2 = F2.relations(red);
                long[][] im = new long[rho][K2.size()];
                for (int a = 0; a < rho; a++)
                    for (int c = 0; c < K2.size(); c++) {
                        long s = 0;
                        for (int t = 0; t < r2; t++) if (F2.bit(K2.get(c), t)) s ^= lam2[a][t];
                        im[a][c] = s;
                    }
                int d = rankF2(im, rho, K2.size());
                L.oHalf = d >= 1;
                L.oFull = d == rho;
            }
            // over F_3
            {
                long[][] Z3 = ZM.kernelModP(ZM.modP(Nq, n1, nq, 3), n1, nq, 3);
                int r3 = Z3.length;
                long[][] lam3 = new long[rho][r3];
                long[] lm = new long[nq];
                for (int a = 0; a < rho; a++) {
                    for (int j = 0; j < nq; j++) lm[j] = Lam[a][cols[j]].mod(BigInteger.valueOf(3)).longValue();
                    for (int t = 0; t < r3; t++) {
                        long s = 0;
                        for (int j = 0; j < nq; j++) s += lm[j] * Z3[t][j];
                        lam3[a][t] = s % 3;
                    }
                }
                L.dim3 = ZM.rankModP(lam3, rho, r3, 3);
            }
            o.levels.add(L);
        }

        if (rho == 1) {
            o.sZ = top(o, l -> l.surj, "surjectivity over Z");
            o.sc = top(o, l -> l.cFull, "complete fullness");
            o.so = top(o, l -> l.oFull, "odd fullness");
            o.sQ = top(o, l -> l.dimQ >= 1, "nonvanishing over Q");
            o.s2 = top(o, l -> l.dim2 >= 1, "nonvanishing over F2");
            o.s3 = top(o, l -> l.dim3 >= 1, "nonvanishing over F3");
        } else {
            Integer a;
            o.sZplus = (a = top(o, l -> l.prim, "primitivity over Z")) == null ? null : a - 1;
            o.sZminus = (a = top(o, l -> l.surj, "surjectivity over Z")) == null ? null : a + 1;
            o.rc = (a = top(o, l -> l.cHalf, "complete half-fullness")) == null ? null : a - 1;
            o.scU = (a = top(o, l -> l.cFull, "complete fullness")) == null ? null : a + 1;
            o.ro = (a = top(o, l -> l.oHalf, "odd half-fullness")) == null ? null : a - 1;
            o.soU = (a = top(o, l -> l.oFull, "odd fullness")) == null ? null : a + 1;
            o.sQplus = (a = top(o, l -> l.dimQ >= 1, "nonvanishing over Q")) == null ? null : a - 1;
            o.sQminus = (a = top(o, l -> l.dimQ == 2, "surjectivity over Q")) == null ? null : a + 1;
            o.s2plus = (a = top(o, l -> l.dim2 >= 1, "nonvanishing over F2")) == null ? null : a - 1;
            o.s2minus = (a = top(o, l -> l.dim2 == 2, "surjectivity over F2")) == null ? null : a + 1;
            o.s3plus = (a = top(o, l -> l.dim3 >= 1, "nonvanishing over F3")) == null ? null : a - 1;
            o.s3minus = (a = top(o, l -> l.dim3 == 2, "surjectivity over F3")) == null ? null : a + 1;
        }
        return o;
    }

    static BigInteger gcdAll(BigInteger[][] M, int m, int n) {
        BigInteger g = BigInteger.ZERO;
        for (int i = 0; i < m; i++) for (int j = 0; j < n; j++) g = g.gcd(M[i][j]);
        return g;
    }

    /** true if the columns of M (m x n) generate Z^m */
    static boolean isEverything(BigInteger[][] M, int m, int n) {
        if (n < m) return false;
        BigInteger[][] T = ZM.transpose(M, m, n);
        ZM.Ech e = ZM.colEchelon(T, n, m, false);
        if (e.rank != m) return false;
        for (BigInteger d : ZM.snf(M, m, n)) if (!d.equals(BigInteger.ONE)) return false;
        return true;
    }

    static boolean isUnimodular(BigInteger[][] M, int m) {
        ArrayList<BigInteger> inv = ZM.snf(M, m, m);
        if (inv.size() != m) return false;
        for (BigInteger d : inv) if (!d.equals(BigInteger.ONE)) return false;
        return true;
    }

    static int rankF2(long[][] M, int m, int n) {
        long[][] C = new long[m][];
        for (int i = 0; i < m; i++) C[i] = M[i].clone();
        return ZM.rankModP(C, m, n, 2);
    }
}
