package khi;

import java.math.BigInteger;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;

/**
 * Stage 4: Definitions A and B+ of the stage-4 brief on a small triple with a tracked canonical cycle tau.
 *
 * Input: a small complex with an even member E (reduced Bar-Natan complex at h = 1, filtered by q: F_q is spanned by
 * the generators of degree >= q) and an odd member O (graded) on the same generators, congruent mod 2 on entries of
 * jump 0 (so f is the identity), and a cycle tau of E in homological degree 0. H^0(E) may have any rank.
 *
 * Definition A, level q:  Z_q = integer cycles of E^0 supported in degrees >= q;
 *                         W_q = integral cycles of O in bidegree (0, q) mod 2, plus the mod-2 boundaries;
 *                         L_q = { z in Z_q : (degree-q part of z) mod 2 lies in W_q };
 *     (i) holds iff [tau] lies in the image of Z_q in H^0(E); (i) and (ii) hold iff [tau] lies in the image of L_q.
 *     s_Z = largest q with (i), sc = largest q with (i) and (ii).
 *
 * Definition B+, level r: Phi_r = integral functionals on E^0 that vanish on B^0 = d(E^-1) and on F_{r+2}
 *                               = integer left kernel of d^-1 restricted to the generators of degree <= r;
 *                         U_r = (integral functionals on O^{0,r} vanishing on d(O^{-1,r})) mod 2
 *                               + (functionals rho o delta, delta the graded differential (0,r) -> (1,r)) mod 2;
 *                         M_r = { phi in Phi_r : (phi restricted to the generators of degree r) mod 2 lies in U_r };
 *     (i) holds iff some phi in Phi_r has phi(tau) = +-1; (i) and (ii) hold iff some phi in M_r has phi(tau) = +-1.
 *     rz = least r with (i), scp = least r with (i) and (ii).
 *
 * B+ is computed a second time as Definition A's procedure on the dual small triple (degrees negated, differentials
 * transposed) at level -r, with "evaluate on tau" in place of the class in H^0.
 */
final class Tri {
    static final class Out {
        /** rank of H^0 of the even complex */
        int rank = -1;
        Integer sc, sZ, scp, rz, scpDual, rzDual;
        final ArrayList<String> problems = new ArrayList<>();
        /** one line per level, for logs */
        final StringBuilder detail = new StringBuilder();

        String values() {
            return "sc=" + sc + " sZ=" + sZ + " rz=" + rz + " scp=" + scp;
        }
    }

    private Tri() { }

    /** the generator lattices of one level of Definition A's procedure, as images under the given functionals */
    private static final class Lvl {
        int q;
        BigInteger[][] imgZ, genL;   // rows: functionals; columns: generators of the lattice
        int nz, nl;
    }

    /**
     * Definition A's procedure, level by level (decreasing q), for a complex given by its matrices:
     * A = even d^0 (n1 x n0), AO = odd d^0, DO = odd d^-1 (n0 x nm); lam = functionals on degree 0 (rows).
     */
    private static ArrayList<Lvl> levels(BigInteger[][] A, BigInteger[][] AO, BigInteger[][] DO, int[] q0, int[] q1, int[] qm, BigInteger[][] lam) {
        int n0 = q0.length, n1 = q1.length, nm = qm.length, rho = lam.length;
        int qmax = Integer.MIN_VALUE, qmin = Integer.MAX_VALUE;
        for (int x : q0) { qmax = Math.max(qmax, x); qmin = Math.min(qmin, x); }
        ArrayList<Lvl> res = new ArrayList<>();
        for (int qq = qmax; qq >= qmin - 2; qq -= 2) {
            Lvl L = new Lvl();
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
                    for (int j = 0; j < nq; j++) if (Zq[t][j].signum() != 0 && lam[a][cols[j]].signum() != 0) s = s.add(lam[a][cols[j]].multiply(Zq[t][j]));
                    img[a][t] = s;
                }
            L.imgZ = img;
            L.nz = rq;
            // the generators of degree exactly qq, as positions in cols
            int mq = 0;
            int[] gq = new int[nq];
            for (int j = 0; j < nq; j++) if (q0[cols[j]] == qq) gq[mq++] = j;
            F2 W = new F2(mq);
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
            L.genL = gen;
            L.nl = rq + K.size();
            res.add(L);
        }
        return res;
    }

    /** true if the vector target (length m) lies in the lattice generated by the n columns of G (m x n) */
    static boolean inSpan(BigInteger[][] G, int m, int n, BigInteger[] target) {
        BigInteger[] v = target.clone();
        if (n > 0 && m > 0) {
            ZM.Ech e = ZM.colEchelon(G, m, n, false);
            for (int k = 0; k < e.rank; k++) {
                int piv = -1;
                for (int i = 0; i < m; i++) if (e.H[i][k].signum() != 0) { piv = i; break; }
                if (piv < 0) throw new IllegalStateException("echelon form without a pivot");
                BigInteger[] qr = v[piv].divideAndRemainder(e.H[piv][k]);
                if (qr[1].signum() != 0) return false;
                if (qr[0].signum() == 0) continue;
                for (int i = piv; i < m; i++) if (e.H[i][k].signum() != 0) v[i] = v[i].subtract(qr[0].multiply(e.H[i][k]));
            }
        }
        for (BigInteger x : v) if (x.signum() != 0) return false;
        return true;
    }

    private static BigInteger gcdAll(BigInteger[][] M, int m, int n) {
        BigInteger g = BigInteger.ZERO;
        for (int i = 0; i < m; i++) for (int j = 0; j < n; j++) g = g.gcd(M[i][j]);
        return g;
    }

    private static int[] pick(int[] q, int[] idx) {
        int[] r = new int[idx.length];
        for (int i = 0; i < idx.length; i++) r[i] = q[idx[i]];
        return r;
    }

    /** the chain as a vector on the generators g0 of degree 0; null if it has a coefficient elsewhere */
    static BigInteger[] toVec(Small sm, int[] g0, HashMap<Integer, BigInteger> chain) {
        int[] pos = new int[sm.n];
        java.util.Arrays.fill(pos, -1);
        for (int i = 0; i < g0.length; i++) pos[g0[i]] = i;
        BigInteger[] vec = new BigInteger[g0.length];
        java.util.Arrays.fill(vec, BigInteger.ZERO);
        for (java.util.Map.Entry<Integer, BigInteger> e : chain.entrySet()) {
            if (e.getValue().signum() == 0) continue;
            if (pos[e.getKey()] < 0) return null;
            vec[pos[e.getKey()]] = e.getValue();
        }
        return vec;
    }

    private static BigInteger[] apply(BigInteger[][] M, int m, int n, BigInteger[] v) {
        BigInteger[] r = new BigInteger[m];
        for (int i = 0; i < m; i++) {
            BigInteger s = BigInteger.ZERO;
            for (int j = 0; j < n; j++) if (M[i][j].signum() != 0 && v[j].signum() != 0) s = s.add(M[i][j].multiply(v[j]));
            r[i] = s;
        }
        return r;
    }

    /**
     * @param tau   the tracked canonical cycle (a chain on the generators of sm, in degree 0)
     * @param basis optional: chains that should form a basis of H^0 (the canonical generators of degree 0)
     */
    static Out run(Small sm, int even, int odd, HashMap<Integer, BigInteger> tau, List<HashMap<Integer, BigInteger>> basis) {
        Out o = new Out();
        int[] gM = sm.gens(-1), g0 = sm.gens(0), g1 = sm.gens(1);
        int nm = gM.length, n0 = g0.length, n1 = g1.length;
        if (n0 == 0) { o.problems.add("no generators in degree 0"); return o; }
        BigInteger[][] A = sm.matrix(even, 0), D = sm.matrix(even, -1), AO = sm.matrix(odd, 0), DO = sm.matrix(odd, -1);
        int[] q0 = pick(sm.q, g0), q1 = pick(sm.q, g1), qm = pick(sm.q, gM);
        BigInteger[] tv = toVec(sm, g0, tau);
        if (tv == null) { o.problems.add("tau is not a chain of degree 0"); return o; }
        for (BigInteger x : apply(A, n1, n0, tv)) if (x.signum() != 0) { o.problems.add("tau is not a cycle"); return o; }

        // ---- H^0 of the even complex: functionals Lam (rho x n0) that vanish on boundaries and induce H^0 = Z^rho
        ZM.Ech ce = ZM.colEchelon(A, n1, n0, true);
        int r = ce.rank, k = n0 - r;
        BigInteger[][] VD = ZM.mul(ce.V, D, n0, n0, nm);
        for (int i = 0; i < r; i++) for (int j = 0; j < nm; j++) if (VD[i][j].signum() != 0) { o.problems.add("d o d != 0 in the even complex"); return o; }
        BigInteger[][] Y = new BigInteger[k][];
        for (int i = 0; i < k; i++) Y[i] = VD[r + i];
        BigInteger[][] lk = ZM.kernel(ZM.transpose(Y, k, nm), nm, k);
        int rho = lk.length;
        o.rank = rho;
        if (rho == 0) { o.problems.add("H^0 of the even complex has rank 0"); return o; }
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
        for (long p : new long[] {2, 3}) {
            int dim = n0 - ZM.rankModP(ZM.modP(A, n1, n0, p), n1, n0, p) - ZM.rankModP(ZM.modP(D, n0, nm, p), n0, nm, p);
            if (dim != rho) o.problems.add("H^0 of the even complex over F_" + p + " has dimension " + dim + ", over Z rank " + rho);
        }
        BigInteger[] ltau = apply(Lam, rho, n0, tv);
        BigInteger gt = BigInteger.ZERO;
        for (BigInteger x : ltau) gt = gt.gcd(x);
        if (!gt.equals(BigInteger.ONE)) o.problems.add("the class of tau is not primitive in H^0 (content " + gt + ")");
        if (basis != null) {
            BigInteger[][] cm = ZM.zeros(rho, basis.size());
            boolean ok = basis.size() == rho;
            for (int c = 0; c < basis.size() && ok; c++) {
                BigInteger[] vec = toVec(sm, g0, basis.get(c));
                if (vec == null) { ok = false; break; }
                for (BigInteger x : apply(A, n1, n0, vec)) if (x.signum() != 0) ok = false;
                BigInteger[] im = apply(Lam, rho, n0, vec);
                for (int a = 0; a < rho; a++) cm[a][c] = im[a];
            }
            if (!ok || !Leo.isUnimodular(cm, rho))
                o.problems.add("the " + basis.size() + " canonical cycles of degree 0 are not a basis of H^0 (rank " + rho + ")");
        }

        // ---- Definition A
        ArrayList<Lvl> la = levels(A, AO, DO, q0, q1, qm, Lam);
        boolean seenZ = false, seenL = false;
        for (Lvl L : la) {
            boolean z = inSpan(L.imgZ, rho, L.nz, ltau), l = inSpan(L.genL, rho, L.nl, ltau);
            if (z && o.sZ == null) o.sZ = L.q;
            if (l && o.sc == null) o.sc = L.q;
            if (seenZ && !z) o.problems.add("Definition A (i) is not monotone at q = " + L.q);
            if (seenL && !l) o.problems.add("Definition A is not monotone at q = " + L.q);
            seenZ |= z;
            seenL |= l;
            o.detail.append("  A q=").append(L.q).append(z ? " (i)" : "").append(l ? " full" : "").append('\n');
        }
        if (o.sZ == null) o.problems.add("Definition A (i) holds at no level");
        if (o.sc == null) o.problems.add("Definition A holds at no level");

        // ---- Definition B+, directly
        int qmax = Integer.MIN_VALUE, qmin = Integer.MAX_VALUE;
        for (int x : q0) { qmax = Math.max(qmax, x); qmin = Math.min(qmin, x); }
        boolean seenI = false, seenII = false;
        for (int rr = qmin - 2; rr <= qmax + 2; rr += 2) {
            int nr = 0;
            int[] rows = new int[n0];
            for (int i = 0; i < n0; i++) if (q0[i] <= rr) rows[nr++] = i;
            // Phi_r: integer left kernel of the rows of d^-1 of degree <= r, i.e. the kernel of the transposed block
            BigInteger[][] MT = new BigInteger[nm][nr];
            for (int x = 0; x < nm; x++) for (int i = 0; i < nr; i++) MT[x][i] = D[rows[i]][x];
            BigInteger[][] Phi = ZM.kernel(MT, nm, nr);
            int u = Phi.length;
            BigInteger[] g = new BigInteger[u];
            BigInteger gi = BigInteger.ZERO;
            for (int t = 0; t < u; t++) {
                BigInteger s = BigInteger.ZERO;
                for (int i = 0; i < nr; i++) if (Phi[t][i].signum() != 0 && tv[rows[i]].signum() != 0) s = s.add(Phi[t][i].multiply(tv[rows[i]]));
                g[t] = s;
                gi = gi.gcd(s);
            }
            boolean condI = gi.equals(BigInteger.ONE);
            // U_r on the generators of degree exactly r (positions in rows)
            int me = 0;
            int[] eq = new int[nr];
            for (int i = 0; i < nr; i++) if (q0[rows[i]] == rr) eq[me++] = i;
            F2 U = new F2(me);
            int nx = 0;
            int[] xs = new int[nm];
            for (int x = 0; x < nm; x++) if (qm[x] == rr) xs[nx++] = x;
            BigInteger[][] blkT = new BigInteger[nx][me];
            for (int x = 0; x < nx; x++) for (int j = 0; j < me; j++) blkT[x][j] = DO[rows[eq[j]]][xs[x]];
            for (BigInteger[] a : ZM.kernel(blkT, nx, me)) {
                long[] v = new long[U.wc];
                for (int j = 0; j < me; j++) if (a[j].testBit(0)) F2.set(v, j);
                U.add(v);
            }
            for (int i = 0; i < n1; i++) {
                if (q1[i] != rr) continue;
                long[] v = new long[U.wc];
                for (int j = 0; j < me; j++) if (A[i][rows[eq[j]]].testBit(0)) F2.set(v, j);
                U.add(v);
            }
            ArrayList<long[]> red = new ArrayList<>();
            for (int t = 0; t < u; t++) {
                long[] v = new long[U.wc];
                for (int j = 0; j < me; j++) if (Phi[t][eq[j]].testBit(0)) F2.set(v, j);
                red.add(U.reduce(v));
            }
            BigInteger gii = BigInteger.ZERO;
            for (int t = 0; t < u; t++) gii = gii.gcd(g[t].shiftLeft(1));
            for (long[] c : F2.relations(red)) {
                BigInteger s = BigInteger.ZERO;
                for (int t = 0; t < u; t++) if (F2.bit(c, t)) s = s.add(g[t]);
                gii = gii.gcd(s);
            }
            boolean condII = gii.equals(BigInteger.ONE);
            if (condI && o.rz == null) o.rz = rr;
            if (condII && o.scp == null) o.scp = rr;
            if (seenI && !condI) o.problems.add("Definition B+ (i) is not monotone at r = " + rr);
            if (seenII && !condII) o.problems.add("Definition B+ is not monotone at r = " + rr);
            if (condII && !condI) o.problems.add("Definition B+ holds without (i) at r = " + rr);
            seenI |= condI;
            seenII |= condII;
            o.detail.append("  B+ r=").append(rr).append(condI ? " (i)" : "").append(condII ? " co-full" : "").append('\n');
        }
        if (o.rz == null) o.problems.add("Definition B+ (i) holds at no level");
        if (o.scp == null) o.problems.add("Definition B+ holds at no level");

        // ---- Definition B+ again: Definition A's procedure on the dual small triple, with "evaluate on tau"
        {
            Small sd = sm.dual();
            int[] d0 = sd.gens(0);
            if (!java.util.Arrays.equals(d0, g0)) o.problems.add("dual triple: degree-0 generators are not in the same order");
            else {
                BigInteger[][] ev = new BigInteger[][] {tv};
                ArrayList<Lvl> ld = levels(sd.matrix(even, 0), sd.matrix(odd, 0), sd.matrix(odd, -1), pick(sd.q, d0), pick(sd.q, sd.gens(1)), pick(sd.q, sd.gens(-1)), ev);
                for (Lvl L : ld) {
                    boolean z = gcdAll(L.imgZ, 1, L.nz).equals(BigInteger.ONE), l = gcdAll(L.genL, 1, L.nl).equals(BigInteger.ONE);
                    if (z && o.rzDual == null) o.rzDual = -L.q;
                    if (l && o.scpDual == null) o.scpDual = -L.q;
                }
                if (o.rz != null && !o.rz.equals(o.rzDual)) o.problems.add("rz: directly " + o.rz + ", through the dual triple " + o.rzDual);
                if (o.scp != null && !o.scp.equals(o.scpDual)) o.problems.add("scp: directly " + o.scp + ", through the dual triple " + o.scpDual);
            }
        }

        // ---- relations that follow from the definitions: s_Z - 2 <= sc <= s_Z <= rz <= scp <= rz + 2
        if (o.sc != null && o.sZ != null && o.rz != null && o.scp != null) {
            if (o.sc > o.sZ || o.sc < o.sZ - 2) o.problems.add("sc = " + o.sc + " is not in [s_Z - 2, s_Z], s_Z = " + o.sZ);
            if (o.sZ > o.rz) o.problems.add("s_Z = " + o.sZ + " exceeds rz = " + o.rz);
            if (o.scp < o.rz || o.scp > o.rz + 2) o.problems.add("scp = " + o.scp + " is not in [rz, rz + 2], rz = " + o.rz);
        }
        return o;
    }
}
