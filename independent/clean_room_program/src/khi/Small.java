package khi;

import java.math.BigInteger;
import java.util.ArrayList;
import java.util.HashMap;

/**
 * A small complex: generators with bidegrees (t, q) and M differentials on them, each a list of integer entries.
 * An entry from generator a to generator b has t(b) = t(a) + 1 and jump q(b) - q(a) >= 0.
 */
final class Small {
    final int M, n;
    final int[] t, q;
    final ArrayList<int[]>[] ent;          // per member: {from, to}
    final ArrayList<BigInteger>[] val;
    final ArrayList<HashMap<Integer, BigInteger>> chains = new ArrayList<>();
    final ArrayList<Integer> chainMember = new ArrayList<>();
    /** a label for each tracked chain (may be null), and its homological degree */
    final ArrayList<String> chainTag = new ArrayList<>();
    final ArrayList<Integer> chainT = new ArrayList<>();
    /** optional: the index that each generator had in the complex this one was reduced from */
    int[] orig;
    /**
     * Optional labels of the generators, needed to form the product of two complexes (stage 4): the number hv of
     * 1-entries of the vertex, the number cc of circles of the vertex, and the length ws of the wedge word; c0 is
     * the number of circles of the vertex 0.
     */
    int[] hv, cc, ws;
    int c0;

    @SuppressWarnings({"unchecked", "rawtypes"})
    Small(int M, int[] t, int[] q) {
        this.M = M;
        this.n = t.length;
        this.t = t;
        this.q = q;
        ent = new ArrayList[M];
        val = new ArrayList[M];
        for (int m = 0; m < M; m++) { ent[m] = new ArrayList<>(); val[m] = new ArrayList<>(); }
    }

    void add(int m, int from, int to, BigInteger v) {
        if (v.signum() == 0) return;
        if (t[to] != t[from] + 1 || q[to] < q[from])
            throw new IllegalArgumentException("entry does not respect the gradings: " + from + " -> " + to);
        ent[m].add(new int[] {from, to});
        val[m].add(v);
    }

    void add(int m, int from, int to, long v) {
        add(m, from, to, BigInteger.valueOf(v));
    }

    /** indices of the generators of homological degree deg */
    int[] gens(int deg) {
        int c = 0;
        for (int i = 0; i < n; i++) if (t[i] == deg) c++;
        int[] r = new int[c];
        c = 0;
        for (int i = 0; i < n; i++) if (t[i] == deg) r[c++] = i;
        return r;
    }

    /** matrix of member m from degree deg to degree deg + 1: rows = gens(deg + 1), columns = gens(deg) */
    BigInteger[][] matrix(int m, int deg) {
        int[] cols = gens(deg), rows = gens(deg + 1);
        int[] pos = new int[n];
        for (int i = 0; i < cols.length; i++) pos[cols[i]] = i;
        for (int i = 0; i < rows.length; i++) pos[rows[i]] = i;
        BigInteger[][] A = ZM.zeros(rows.length, cols.length);
        for (int e = 0; e < ent[m].size(); e++) {
            int[] ft = ent[m].get(e);
            if (t[ft[0]] != deg) continue;
            A[pos[ft[1]]][pos[ft[0]]] = A[pos[ft[1]]][pos[ft[0]]].add(val[m].get(e));
        }
        return A;
    }

    /** the tracked chains with the given tag */
    ArrayList<HashMap<Integer, BigInteger>> chainsTagged(String tag) {
        ArrayList<HashMap<Integer, BigInteger>> r = new ArrayList<>();
        for (int i = 0; i < chains.size(); i++) if (tag.equals(chainTag.get(i))) r.add(chains.get(i));
        return r;
    }

    /** the tracked chains of homological degree deg */
    ArrayList<HashMap<Integer, BigInteger>> chainsOfDegree(int deg) {
        ArrayList<HashMap<Integer, BigInteger>> r = new ArrayList<>();
        for (int i = 0; i < chains.size(); i++) if (chainT.get(i) != null && chainT.get(i) == deg) r.add(chains.get(i));
        return r;
    }

    int minT() { int r = Integer.MAX_VALUE; for (int x : t) r = Math.min(r, x); return r; }
    int maxT() { int r = Integer.MIN_VALUE; for (int x : t) r = Math.max(r, x); return r; }

    /** the dual complex: degrees negated, differentials transposed */
    Small dual() {
        int[] dt = new int[n], dq = new int[n];
        for (int i = 0; i < n; i++) { dt[i] = -t[i]; dq[i] = -q[i]; }
        Small d = new Small(M, dt, dq);
        for (int m = 0; m < M; m++)
            for (int e = 0; e < ent[m].size(); e++) {
                int[] ft = ent[m].get(e);
                d.add(m, ft[1], ft[0], val[m].get(e));
            }
        return d;
    }

    /** checks d o d = 0 for member m */
    boolean isComplex(int m) {
        if (n == 0) return true;
        for (int deg = minT(); deg + 2 <= maxT(); deg++) {
            BigInteger[][] A = matrix(m, deg), B = matrix(m, deg + 1);
            BigInteger[][] P = ZM.mul(B, A, gens(deg + 2).length, gens(deg + 1).length, gens(deg).length);
            for (BigInteger[] row : P) for (BigInteger x : row) if (x.signum() != 0) return false;
        }
        return true;
    }

    /** true if member m has no entry of positive jump */
    boolean isGraded(int m) {
        for (int[] ft : ent[m]) if (q[ft[0]] != q[ft[1]]) return false;
        return true;
    }

    /** true if members m1 and m2 agree mod 2 on all entries of jump 0 */
    boolean congruentMod2(int m1, int m2) {
        HashMap<Long, Integer> par = new HashMap<>();
        for (int k = 0; k < 2; k++) {
            int m = k == 0 ? m1 : m2;
            for (int e = 0; e < ent[m].size(); e++) {
                int[] ft = ent[m].get(e);
                if (q[ft[0]] != q[ft[1]]) continue;
                if (val[m].get(e).testBit(0)) par.merge(((long) ft[0] << 32) | ft[1], 1 << k, (a, b) -> a ^ b);
            }
        }
        for (int v : par.values()) if (v != 0 && v != 3) return false;
        return true;
    }
}
