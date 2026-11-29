package khi;

import java.math.BigInteger;
import java.util.ArrayList;

/**
 * The filtration degrees of H^0 of a filtered complex over a field (Q for p = 0, else F_p).
 *
 * Only the degrees -1, 0, 1 matter. The complex is brought to a filtered basis in which it is a direct sum of
 * pieces x -> y and of generators without differential: repeatedly take a nonzero entry x -> y of smallest jump
 * and clear the other entries of its row by column operations a -> u a - g x. Because the jump is smallest, x lies
 * in a filtration level at least that of a, so every operation is a filtered change of basis. The generators of
 * degree 0 that survive carry H^0, and the image of H^0(F_q) in H^0 is spanned by the survivors of degree >= q.
 */
final class SInv {
    private SInv() { }

    /** sorted q-degrees of the surviving generators in homological degree 0 */
    static int[] survivors(Small sm, int m, long p) {
        int[] gm = sm.gens(-1), g0 = sm.gens(0), g1 = sm.gens(1);
        BigInteger[][] A = sm.matrix(m, -1), B = sm.matrix(m, 0);
        boolean[] alive0 = new boolean[g0.length];
        java.util.Arrays.fill(alive0, true);
        boolean[] aliveM = new boolean[gm.length];
        java.util.Arrays.fill(aliveM, true);
        boolean[] alive1 = new boolean[g1.length];
        java.util.Arrays.fill(alive1, true);
        int[] qm = pick(sm.q, gm), q0 = pick(sm.q, g0), q1 = pick(sm.q, g1);
        clear(A, aliveM, alive0, qm, q0, p);
        clear(B, alive0, alive1, q0, q1, p);
        ArrayList<Integer> res = new ArrayList<>();
        for (int i = 0; i < g0.length; i++) if (alive0[i]) res.add(q0[i]);
        java.util.Collections.sort(res);
        int[] r = new int[res.size()];
        for (int i = 0; i < r.length; i++) r[i] = res.get(i);
        return r;
    }

    /**
     * The same information by ranks, as a cross-check: for every level q (decreasing, in steps of 2) the dimension
     * of the image of H^0(F_q) in H^0 over the field. Returns rows {q, dimension}.
     */
    static int[][] levelDims(Small sm, int m, long p) {
        int[] gm = sm.gens(-1), g0 = sm.gens(0), g1 = sm.gens(1);
        int nm = gm.length, n0 = g0.length, n1 = g1.length;
        BigInteger[][] A = sm.matrix(m, 0), D = sm.matrix(m, -1);
        int[] q0 = pick(sm.q, g0);
        int qmax = Integer.MIN_VALUE, qmin = Integer.MAX_VALUE;
        for (int x : q0) { qmax = Math.max(qmax, x); qmin = Math.min(qmin, x); }
        if (n0 == 0) return new int[0][];
        int rankD = p == 0 ? ZM.rank(D, n0, nm) : ZM.rankModP(ZM.modP(D, n0, nm, p), n0, nm, p);
        ArrayList<int[]> res = new ArrayList<>();
        for (int qq = qmax; qq >= qmin - 2; qq -= 2) {
            int nq = 0;
            int[] cols = new int[n0];
            for (int i = 0; i < n0; i++) if (q0[i] >= qq) cols[nq++] = i;
            BigInteger[][] Nq = new BigInteger[n1][nq];
            for (int i = 0; i < n1; i++) for (int j = 0; j < nq; j++) Nq[i][j] = A[i][cols[j]];
            int dim;
            if (p == 0) {
                BigInteger[][] Z = ZM.kernel(Nq, n1, nq);
                BigInteger[][] J = ZM.zeros(n0, nm + Z.length);
                for (int i = 0; i < n0; i++) System.arraycopy(D[i], 0, J[i], 0, nm);
                for (int t = 0; t < Z.length; t++) for (int j = 0; j < nq; j++) J[cols[j]][nm + t] = Z[t][j];
                dim = ZM.rank(J, n0, nm + Z.length) - rankD;
            } else {
                long[][] Z = ZM.kernelModP(ZM.modP(Nq, n1, nq, p), n1, nq, p);
                long[][] J = new long[n0][nm + Z.length];
                long[][] Dp = ZM.modP(D, n0, nm, p);
                for (int i = 0; i < n0; i++) System.arraycopy(Dp[i], 0, J[i], 0, nm);
                for (int t = 0; t < Z.length; t++) for (int j = 0; j < nq; j++) J[cols[j]][nm + t] = Z[t][j];
                dim = ZM.rankModP(J, n0, nm + Z.length, p) - rankD;
            }
            res.add(new int[] {qq, dim});
        }
        return res.toArray(new int[0][]);
    }

    /** dimension, over the field, of the span in H^0 of the classes of the given cycles (chains on the generators of sm) */
    static int spanDim(Small sm, int m, java.util.List<java.util.HashMap<Integer, BigInteger>> chains, long p) {
        int[] gm = sm.gens(-1), g0 = sm.gens(0);
        int nm = gm.length, n0 = g0.length;
        int[] pos = new int[sm.n];
        java.util.Arrays.fill(pos, -1);
        for (int i = 0; i < n0; i++) pos[g0[i]] = i;
        BigInteger[][] D = sm.matrix(m, -1);
        BigInteger[][] J = ZM.zeros(n0, nm + chains.size());
        for (int i = 0; i < n0; i++) System.arraycopy(D[i], 0, J[i], 0, nm);
        for (int c = 0; c < chains.size(); c++)
            for (java.util.Map.Entry<Integer, BigInteger> e : chains.get(c).entrySet()) {
                if (pos[e.getKey()] < 0) return -1;
                J[pos[e.getKey()]][nm + c] = e.getValue();
            }
        if (p == 0) return ZM.rank(J, n0, nm + chains.size()) - ZM.rank(D, n0, nm);
        return ZM.rankModP(ZM.modP(J, n0, nm + chains.size(), p), n0, nm + chains.size(), p) - ZM.rankModP(ZM.modP(D, n0, nm, p), n0, nm, p);
    }

    private static int[] pick(int[] q, int[] idx) {
        int[] r = new int[idx.length];
        for (int i = 0; i < idx.length; i++) r[i] = q[idx[i]];
        return r;
    }

    /** A has rows = targets, columns = sources. Pivots kill their source (column) and target (row). */
    private static void clear(BigInteger[][] A, boolean[] aliveCol, boolean[] aliveRow, int[] qc, int[] qr, long p) {
        int m = aliveRow.length, n = aliveCol.length;
        BigInteger bp = p > 0 ? BigInteger.valueOf(p) : null;
        if (bp != null) for (int i = 0; i < m; i++) for (int j = 0; j < n; j++) A[i][j] = A[i][j].mod(bp);
        while (true) {
            int pi = -1, pj = -1, bestJump = Integer.MAX_VALUE;
            BigInteger bestAbs = null;
            for (int i = 0; i < m; i++) {
                if (!aliveRow[i]) continue;
                for (int j = 0; j < n; j++) {
                    if (!aliveCol[j] || A[i][j].signum() == 0) continue;
                    int jump = qr[i] - qc[j];
                    if (jump < 0) throw new IllegalStateException("entry of negative jump");
                    if (jump < bestJump || (jump == bestJump && A[i][j].abs().compareTo(bestAbs) < 0)) {
                        bestJump = jump; pi = i; pj = j; bestAbs = A[i][j].abs();
                    }
                }
            }
            if (pi < 0) break;
            BigInteger u = A[pi][pj];
            for (int a = 0; a < n; a++) {
                if (a == pj || !aliveCol[a]) continue;
                BigInteger g = A[pi][a];
                if (g.signum() == 0) continue;
                BigInteger content = BigInteger.ZERO;
                for (int i = 0; i < m; i++) {
                    if (!aliveRow[i]) continue;
                    BigInteger v = u.multiply(A[i][a]).subtract(g.multiply(A[i][pj]));
                    if (bp != null) v = v.mod(bp);
                    else content = content.gcd(v);
                    A[i][a] = v;
                }
                if (bp == null && content.compareTo(BigInteger.ONE) > 0)
                    for (int i = 0; i < m; i++) if (aliveRow[i]) A[i][a] = A[i][a].divide(content);
            }
            aliveCol[pj] = false;
            aliveRow[pi] = false;
        }
    }
}
