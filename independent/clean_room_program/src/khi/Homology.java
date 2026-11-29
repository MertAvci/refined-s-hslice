package khi;

import java.math.BigInteger;
import java.util.ArrayList;
import java.util.TreeMap;

/** Integral homology with torsion of the associated graded complex (entries of jump 0) of one member of a small complex. */
final class Homology {
    /** {t, q, rank} sorted */
    final ArrayList<int[]> free = new ArrayList<>();
    /** {t, q, order, multiplicity} sorted; orders are prime powers */
    final ArrayList<long[]> torsion = new ArrayList<>();

    static Homology compute(Small sm, int m) {
        Homology res = new Homology();
        if (sm.n == 0) return res;
        int tmin = sm.minT(), tmax = sm.maxT();
        // generators by (t, q)
        TreeMap<Long, ArrayList<Integer>> groups = new TreeMap<>();
        for (int i = 0; i < sm.n; i++) groups.computeIfAbsent(key(sm.t[i], sm.q[i]), k -> new ArrayList<>()).add(i);
        int[] pos = new int[sm.n];
        for (ArrayList<Integer> l : groups.values()) for (int i = 0; i < l.size(); i++) pos[l.get(i)] = i;
        // entries of jump 0 by (t, q) of the source
        TreeMap<Long, ArrayList<Integer>> ents = new TreeMap<>();
        for (int e = 0; e < sm.ent[m].size(); e++) {
            int[] ft = sm.ent[m].get(e);
            if (sm.q[ft[0]] != sm.q[ft[1]]) continue;
            ents.computeIfAbsent(key(sm.t[ft[0]], sm.q[ft[0]]), k -> new ArrayList<>()).add(e);
        }
        TreeMap<Long, Integer> rankOut = new TreeMap<>();
        TreeMap<Long, TreeMap<BigInteger, Integer>> tors = new TreeMap<>();
        for (java.util.Map.Entry<Long, ArrayList<Integer>> ge : ents.entrySet()) {
            long k = ge.getKey();
            int tt = (int) (k >> 32) - OFF, qq = (int) (k & 0xffffffffL) - OFF;
            ArrayList<Integer> cols = groups.get(key(tt, qq)), rows = groups.get(key(tt + 1, qq));
            BigInteger[][] A = ZM.zeros(rows.size(), cols.size());
            for (int e : ge.getValue()) {
                int[] ft = sm.ent[m].get(e);
                A[pos[ft[1]]][pos[ft[0]]] = A[pos[ft[1]]][pos[ft[0]]].add(sm.val[m].get(e));
            }
            ArrayList<BigInteger> inv = ZM.snf(A, rows.size(), cols.size());
            rankOut.put(k, inv.size());
            for (BigInteger d : inv) {
                if (d.compareTo(BigInteger.ONE) <= 0) continue;
                for (BigInteger pp : ZM.primaryParts(d))
                    tors.computeIfAbsent(key(tt + 1, qq), kk -> new TreeMap<>()).merge(pp, 1, Integer::sum);
            }
        }
        for (java.util.Map.Entry<Long, ArrayList<Integer>> ge : groups.entrySet()) {
            long k = ge.getKey();
            int tt = (int) (k >> 32) - OFF, qq = (int) (k & 0xffffffffL) - OFF;
            int r = ge.getValue().size() - rankOut.getOrDefault(k, 0) - rankOut.getOrDefault(key(tt - 1, qq), 0);
            if (r < 0) throw new IllegalStateException("negative rank");
            if (r > 0) res.free.add(new int[] {tt, qq, r});
        }
        for (java.util.Map.Entry<Long, TreeMap<BigInteger, Integer>> te : tors.entrySet()) {
            long k = te.getKey();
            int tt = (int) (k >> 32) - OFF, qq = (int) (k & 0xffffffffL) - OFF;
            for (java.util.Map.Entry<BigInteger, Integer> oe : te.getValue().entrySet())
                res.torsion.add(new long[] {tt, qq, oe.getKey().longValueExact(), oe.getValue()});
        }
        return res;
    }

    private static final int OFF = 1 << 20;

    private static long key(int t, int q) {
        return ((long) (t + OFF) << 32) | (q + OFF);
    }

    String freeJson() {
        StringBuilder sb = new StringBuilder("[");
        for (int i = 0; i < free.size(); i++) {
            int[] f = free.get(i);
            if (i > 0) sb.append(',');
            sb.append('[').append(f[0]).append(',').append(f[1]).append(',').append(f[2]).append(']');
        }
        return sb.append(']').toString();
    }

    String torsionJson() {
        StringBuilder sb = new StringBuilder("[");
        for (int i = 0; i < torsion.size(); i++) {
            long[] f = torsion.get(i);
            if (i > 0) sb.append(',');
            sb.append('[').append(f[0]).append(',').append(f[1]).append(',').append(f[2]).append(',').append(f[3]).append(']');
        }
        return sb.append(']').toString();
    }

    /** total rank of the free part */
    int totalRank() {
        int r = 0;
        for (int[] f : free) r += f[2];
        return r;
    }
}
