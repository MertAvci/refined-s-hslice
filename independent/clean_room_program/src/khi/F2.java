package khi;

import java.util.ArrayList;

/** A subspace of F_2^dim, kept as an echelon basis; vectors are bit sets in long words. */
final class F2 {
    final int dim, wc;
    final ArrayList<long[]> rows = new ArrayList<>();
    final ArrayList<Integer> piv = new ArrayList<>();

    F2(int dim) {
        this.dim = dim;
        this.wc = words(dim);
    }

    static int words(int bits) {
        return Math.max(1, (bits + 63) >>> 6);
    }

    static boolean bit(long[] v, int i) {
        return (v[i >>> 6] >>> (i & 63) & 1L) != 0;
    }

    static void set(long[] v, int i) {
        v[i >>> 6] |= 1L << (i & 63);
    }

    static void xor(long[] v, long[] w) {
        for (int i = 0; i < v.length; i++) v[i] ^= w[i];
    }

    static int lowest(long[] v) {
        for (int i = 0; i < v.length; i++) if (v[i] != 0) return (i << 6) + Long.numberOfTrailingZeros(v[i]);
        return -1;
    }

    /** the representative of v modulo the subspace that vanishes at all pivot positions (a linear map) */
    long[] reduce(long[] v0) {
        long[] v = v0.clone();
        for (int k = 0; k < rows.size(); k++) if (bit(v, piv.get(k))) xor(v, rows.get(k));
        return v;
    }

    /** enlarges the subspace by v; returns true if v was not in it */
    boolean add(long[] v0) {
        long[] v = reduce(v0);
        int p = lowest(v);
        if (p < 0) return false;
        rows.add(v);
        piv.add(p);
        return true;
    }

    int rank() {
        return rows.size();
    }

    /** true if the two subspaces of the same space are equal */
    static boolean sameSpan(F2 a, F2 b) {
        if (a.dim != b.dim || a.rank() != b.rank()) return false;
        for (long[] r : b.rows) {
            long[] v = a.reduce(r);
            if (lowest(v) >= 0) return false;
        }
        return true;
    }

    /** a basis of all relations among the given vectors: sets c of indices with XOR of vecs[c] = 0 */
    static ArrayList<long[]> relations(ArrayList<long[]> vecs) {
        int nv = vecs.size(), wcc = words(nv);
        ArrayList<long[]> rws = new ArrayList<>(), combos = new ArrayList<>(), rel = new ArrayList<>();
        ArrayList<Integer> pv = new ArrayList<>();
        for (int t = 0; t < nv; t++) {
            long[] v = vecs.get(t).clone();
            long[] c = new long[wcc];
            set(c, t);
            for (int k = 0; k < rws.size(); k++)
                if (bit(v, pv.get(k))) { xor(v, rws.get(k)); xor(c, combos.get(k)); }
            int p = lowest(v);
            if (p < 0) rel.add(c);
            else { rws.add(v); combos.add(c); pv.add(p); }
        }
        return rel;
    }
}
