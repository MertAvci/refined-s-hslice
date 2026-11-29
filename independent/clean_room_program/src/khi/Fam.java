package khi;

import java.math.BigInteger;
import java.util.ArrayList;
import java.util.HashMap;

/**
 * A family of M differentials on one generator set, stored sparsely and reduced in lockstep.
 *
 * One reduction step removes a pair (x, y) with t(y) = t(x) + 1 and q(y) = q(x) whose entry x -> y is +1 or -1 in
 * every member, by Gaussian elimination in each member: d'(a -> b) = d(a -> b) - d(a -> y) u d(x -> b).
 * For a filtered member this is a filtered chain homotopy equivalence; members that agree mod 2 before the step
 * agree mod 2 after it.
 *
 * Entries are longs with exact overflow checks; a value that does not fit is kept as a BigInteger in a side table.
 */
final class Fam {
    static final long BIG = Long.MIN_VALUE;
    final int M, N;
    final int[] t, q;
    final Row[] out;
    final IntSet[] in;
    final boolean[] dead;
    final HashMap<Long, BigInteger>[] big;
    int bigCount = 0;
    /** test hook: values of absolute value above this limit are stored as BigIntegers */
    long limit = Long.MAX_VALUE >> 1;
    long pivots = 0;
    long maxAbs = 1;
    final ArrayList<HashMap<Integer, BigInteger>> trackedVec = new ArrayList<>();
    final ArrayList<Integer> trackedMember = new ArrayList<>();
    final ArrayList<String> trackedTag = new ArrayList<>();
    final ArrayList<Integer> trackedT = new ArrayList<>();

    @SuppressWarnings({"unchecked", "rawtypes"})
    Fam(int M, int[] t, int[] q) {
        this.M = M;
        this.N = t.length;
        this.t = t;
        this.q = q;
        out = new Row[N];
        in = new IntSet[N];
        dead = new boolean[N];
        big = new HashMap[M];
        for (int m = 0; m < M; m++) big[m] = new HashMap<>();
    }

    private static long key(int a, int b) {
        return ((long) a << 32) | (b & 0xffffffffL);
    }

    /** adds val to the entry a -> b of member m (used while building) */
    void add(int m, int a, int b, long val) {
        if (val == 0) return;
        Row r = out[a];
        if (r == null) out[a] = r = new Row(8, M);
        int before = r.size;
        int s = r.findOrInsert(b, M);
        if (r.size != before) {
            IntSet is = in[b];
            if (is == null) in[b] = is = new IntSet(8);
            is.add(a);
        }
        r.vals[s * M + m] += val;
    }

    /** removes entries that are zero in every member (after building) */
    void normalize() {
        for (int a = 0; a < N; a++) {
            Row r = out[a];
            if (r == null) continue;
            boolean again = true;
            while (again) {
                again = false;
                for (int s = 0; s < r.keys.length; s++) {
                    int b = r.keys[s];
                    if (b == Row.EMPTY) continue;
                    boolean zero = true;
                    for (int m = 0; m < M; m++) if (r.vals[s * M + m] != 0) { zero = false; break; }
                    if (zero) { r.removeSlot(s, M); in[b].remove(a); again = true; break; }
                }
            }
        }
    }

    BigInteger value(int m, int a, int b, long v) {
        return v == BIG ? big[m].get(key(a, b)) : BigInteger.valueOf(v);
    }

    private long store(int m, int a, int b, BigInteger bv, boolean hadBig) {
        if (bv.bitLength() < 62) {
            long l = bv.longValue();
            if (l <= limit && l >= -limit) {
                if (hadBig) { big[m].remove(key(a, b)); bigCount--; }
                return l;
            }
        }
        if (!hadBig) bigCount++;
        big[m].put(key(a, b), bv);
        return BIG;
    }

    /** new value of (a, b) in member m: cur - g * u * beta, where g = d(a -> y), beta = d(x -> b), u = +-1 */
    private long upd(int m, int a, int b, int x, int y, long cur, long g, long u, long beta) {
        if (cur != BIG && g != BIG && beta != BIG) {
            try {
                long p = Math.multiplyExact(g, beta);
                if (u < 0) p = Math.negateExact(p);
                long r = Math.subtractExact(cur, p);
                if (r <= limit && r >= -limit) {
                    long ab = r < 0 ? -r : r;
                    if (ab > maxAbs) maxAbs = ab;
                    return r;
                }
            } catch (ArithmeticException e) {
                // fall through to the exact path
            }
        }
        BigInteger bc = value(m, a, b, cur), bg = value(m, a, y, g), bb = value(m, x, b, beta);
        BigInteger p = bg.multiply(bb);
        BigInteger r = u < 0 ? bc.add(p) : bc.subtract(p);
        maxAbs = Long.MAX_VALUE;
        return store(m, a, b, r, cur == BIG);
    }

    private void dropBig(int a, int b, Row r, int s) {
        if (bigCount == 0) return;
        for (int m = 0; m < M; m++)
            if (r.vals[s * M + m] == BIG) { big[m].remove(key(a, b)); bigCount--; }
    }

    /** follows a chain of member m (a vector on generators) through the reduction: it is replaced by its image */
    void track(int member, HashMap<Integer, BigInteger> vec) {
        track(member, vec, null, null);
    }

    /** the same with a label and the homological degree of the chain, which are passed on to the small complex */
    void track(int member, HashMap<Integer, BigInteger> vec, String tag, Integer deg) {
        trackedMember.add(member);
        trackedVec.add(vec);
        trackedTag.add(tag);
        trackedT.add(deg);
    }

    private final long[] uBuf = new long[8], gBuf = new long[8], nvBuf = new long[8];

    private void eliminate(int x, int y) {
        Row rx = out[x];
        int sxy = rx.find(y);
        long[] u = uBuf;
        for (int m = 0; m < M; m++) u[m] = rx.vals[sxy * M + m];
        int nb = rx.size - 1;
        int[] bs = new int[nb];
        long[] betas = new long[nb * M];
        int c = 0;
        for (int s = 0; s < rx.keys.length; s++) {
            int b = rx.keys[s];
            if (b == Row.EMPTY || b == y) continue;
            bs[c] = b;
            System.arraycopy(rx.vals, s * M, betas, c * M, M);
            c++;
        }
        for (int i = 0; i < trackedVec.size(); i++) {
            HashMap<Integer, BigInteger> vec = trackedVec.get(i);
            int mm = trackedMember.get(i);
            BigInteger wy = vec.remove(y);
            if (wy != null && wy.signum() != 0) {
                for (int j = 0; j < nb; j++) {
                    long beta = betas[j * M + mm];
                    if (beta == 0) continue;
                    BigInteger d = wy.multiply(value(mm, x, bs[j], beta));
                    if (u[mm] > 0) d = d.negate();
                    BigInteger nw = vec.getOrDefault(bs[j], BigInteger.ZERO).add(d);
                    if (nw.signum() == 0) vec.remove(bs[j]); else vec.put(bs[j], nw);
                }
            }
            vec.remove(x);
        }
        int[] as = in[y].toArray();
        long[] g = gBuf, nv = nvBuf;
        for (int a : as) {
            if (a == x) continue;
            Row ra = out[a];
            int say = ra.find(y);
            System.arraycopy(ra.vals, say * M, g, 0, M);
            for (int j = 0; j < nb; j++) {
                int b = bs[j];
                int sb = ra.find(b);
                boolean existed = sb >= 0;
                boolean allZero = true, changed = false;
                for (int m = 0; m < M; m++) {
                    long cur = existed ? ra.vals[sb * M + m] : 0;
                    long gm = g[m], bm = betas[j * M + m];
                    long r = (gm == 0 || bm == 0) ? cur : upd(m, a, b, x, y, cur, gm, u[m], bm);
                    if (r != cur) changed = true;
                    nv[m] = r;
                    if (r != 0) allZero = false;
                }
                if (!changed) continue;
                if (allZero) {
                    if (existed) { ra.removeSlot(sb, M); in[b].remove(a); }
                } else {
                    if (!existed) {
                        sb = ra.findOrInsert(b, M);
                        IntSet is = in[b];
                        if (is == null) in[b] = is = new IntSet(8);
                        is.add(a);
                    }
                    System.arraycopy(nv, 0, ra.vals, sb * M, M);
                }
            }
            say = ra.find(y);
            dropBig(a, y, ra, say);
            ra.removeSlot(say, M);
        }
        // remove x: entries w -> x and x -> b
        IntSet ix = in[x];
        if (ix != null) {
            for (int w : ix.keys) {
                if (w == IntSet.EMPTY) continue;
                Row rw = out[w];
                int s = rw.find(x);
                dropBig(w, x, rw, s);
                rw.removeSlot(s, M);
            }
        }
        for (int s = 0; s < rx.keys.length; s++) {
            int b = rx.keys[s];
            if (b == Row.EMPTY) continue;
            dropBig(x, b, rx, s);
            if (b != y) in[b].remove(x);
        }
        // remove y: entries y -> z (entries a -> y are gone already)
        Row ry = out[y];
        if (ry != null) {
            for (int s = 0; s < ry.keys.length; s++) {
                int z = ry.keys[s];
                if (z == Row.EMPTY) continue;
                dropBig(y, z, ry, s);
                in[z].remove(y);
            }
        }
        out[x] = null; in[x] = null; out[y] = null; in[y] = null;
        dead[x] = true; dead[y] = true;
        pivots++;
    }

    /** reduces until no admissible pivot is left */
    void reduce() {
        if (N == 0) return;
        int tmin = Integer.MAX_VALUE, tmax = Integer.MIN_VALUE;
        for (int g = 0; g < N; g++) { tmin = Math.min(tmin, t[g]); tmax = Math.max(tmax, t[g]); }
        int[] cnt = new int[tmax - tmin + 1];
        for (int g = 0; g < N; g++) cnt[t[g] - tmin]++;
        int[][] byT = new int[cnt.length][];
        for (int i = 0; i < cnt.length; i++) { byT[i] = new int[cnt[i]]; cnt[i] = 0; }
        for (int g = 0; g < N; g++) { int i = t[g] - tmin; byT[i][cnt[i]++] = g; }
        for (int i = 0; i + 1 < byT.length; i++) reduceDegree(byT[i]);
    }

    private void reduceDegree(int[] xs) {
        long thr = 0;
        while (true) {
            long minSeen = Long.MAX_VALUE;
            boolean did = false;
            for (int x : xs) {
                if (dead[x]) continue;
                Row rx = out[x];
                if (rx == null || rx.size == 0) continue;
                int best = -1;
                long bestCost = Long.MAX_VALUE;
                int[] keys = rx.keys;
                long[] vals = rx.vals;
                int qx = q[x];
                for (int s = 0; s < keys.length; s++) {
                    int y = keys[s];
                    if (y == Row.EMPTY || q[y] != qx) continue;
                    boolean ok = true;
                    for (int m = 0; m < M; m++) {
                        long v = vals[s * M + m];
                        if (v != 1 && v != -1) { ok = false; break; }
                    }
                    if (!ok) continue;
                    long cost = (long) (rx.size - 1) * (in[y].size - 1);
                    if (cost < bestCost) { bestCost = cost; best = y; }
                }
                if (best < 0) continue;
                if (bestCost <= thr) { eliminate(x, best); did = true; }
                else if (bestCost < minSeen) minSeen = bestCost;
            }
            if (!did) {
                if (minSeen == Long.MAX_VALUE) break;
                thr = minSeen;
            }
        }
    }

    int aliveCount() {
        int c = 0;
        for (int g = 0; g < N; g++) if (!dead[g]) c++;
        return c;
    }

    /** checks d o d = 0 in every member; returns a description of the first violation or null */
    String checkD2() {
        HashMap<Integer, BigInteger> acc = new HashMap<>();
        for (int m = 0; m < M; m++) {
            for (int a = 0; a < N; a++) {
                Row ra = out[a];
                if (dead[a] || ra == null) continue;
                acc.clear();
                for (int s = 0; s < ra.keys.length; s++) {
                    int b = ra.keys[s];
                    if (b == Row.EMPTY) continue;
                    long v1 = ra.vals[s * M + m];
                    if (v1 == 0) continue;
                    Row rb = out[b];
                    if (rb == null) continue;
                    BigInteger b1 = value(m, a, b, v1);
                    for (int s2 = 0; s2 < rb.keys.length; s2++) {
                        int c = rb.keys[s2];
                        if (c == Row.EMPTY) continue;
                        long v2 = rb.vals[s2 * M + m];
                        if (v2 == 0) continue;
                        acc.merge(c, b1.multiply(value(m, b, c, v2)), BigInteger::add);
                    }
                }
                for (java.util.Map.Entry<Integer, BigInteger> e : acc.entrySet())
                    if (e.getValue().signum() != 0) return "member " + m + ": d^2 != 0 from generator " + a + " to " + e.getKey();
            }
        }
        return null;
    }

    /** checks that all members agree mod 2 on entries of jump 0 and that members 1.. vanish on entries of positive jump */
    String checkCongruent() {
        for (int a = 0; a < N; a++) {
            Row ra = out[a];
            if (dead[a] || ra == null) continue;
            for (int s = 0; s < ra.keys.length; s++) {
                int b = ra.keys[s];
                if (b == Row.EMPTY) continue;
                boolean jump0 = q[a] == q[b];
                long p0 = ra.vals[s * M] & 1;
                for (int m = 1; m < M; m++) {
                    long v = ra.vals[s * M + m];
                    if (jump0 ? ((v & 1) != p0) : (v != 0)) return "members 0 and " + m + " are not congruent mod 2 at " + a + " -> " + b;
                }
            }
        }
        return null;
    }

    /** image of a chain under the differential of member m */
    HashMap<Integer, BigInteger> applyD(int m, HashMap<Integer, BigInteger> vec) {
        HashMap<Integer, BigInteger> res = new HashMap<>();
        for (java.util.Map.Entry<Integer, BigInteger> e : vec.entrySet()) {
            int a = e.getKey();
            Row ra = out[a];
            if (ra == null) continue;
            for (int s = 0; s < ra.keys.length; s++) {
                int b = ra.keys[s];
                if (b == Row.EMPTY) continue;
                long v = ra.vals[s * M + m];
                if (v == 0) continue;
                BigInteger nw = res.getOrDefault(b, BigInteger.ZERO).add(e.getValue().multiply(value(m, a, b, v)));
                if (nw.signum() == 0) res.remove(b); else res.put(b, nw);
            }
        }
        return res;
    }

    /** the surviving generators and entries as a small complex; tracked chains are carried along */
    Small small() {
        int n = aliveCount();
        Integer[] order = new Integer[n];
        int c = 0;
        for (int g = 0; g < N; g++) if (!dead[g]) order[c++] = g;
        java.util.Arrays.sort(order, (a, b) -> t[a] != t[b] ? Integer.compare(t[a], t[b]) : q[a] != q[b] ? Integer.compare(q[a], q[b]) : Integer.compare(a, b));
        int[] st = new int[n], sq = new int[n];
        HashMap<Integer, Integer> pos = new HashMap<>();
        for (int i = 0; i < n; i++) { st[i] = t[order[i]]; sq[i] = q[order[i]]; pos.put(order[i], i); }
        Small sm = new Small(M, st, sq);
        sm.orig = new int[n];
        for (int i = 0; i < n; i++) sm.orig[i] = order[i];
        for (int i = 0; i < n; i++) {
            int a = order[i];
            Row ra = out[a];
            if (ra == null) continue;
            for (int s = 0; s < ra.keys.length; s++) {
                int b = ra.keys[s];
                if (b == Row.EMPTY) continue;
                for (int m = 0; m < M; m++) {
                    long v = ra.vals[s * M + m];
                    if (v != 0) sm.add(m, i, pos.get(b), value(m, a, b, v));
                }
            }
        }
        for (int i = 0; i < trackedVec.size(); i++) {
            HashMap<Integer, BigInteger> vec = new HashMap<>();
            for (java.util.Map.Entry<Integer, BigInteger> e : trackedVec.get(i).entrySet()) {
                Integer p = pos.get(e.getKey());
                if (p == null) throw new IllegalStateException("tracked chain touches a removed generator");
                vec.put(p, e.getValue());
            }
            sm.chains.add(vec);
            sm.chainMember.add(trackedMember.get(i));
            sm.chainTag.add(trackedTag.get(i));
            sm.chainT.add(trackedT.get(i));
        }
        return sm;
    }
}
