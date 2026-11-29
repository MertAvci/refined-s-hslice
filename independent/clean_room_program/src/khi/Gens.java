package khi;

/**
 * The generators of a complex on the cube: a vertex v together with the set S of circles labelled X (even theory),
 * equivalently the wedge word of the circles of S in increasing order (odd theory).
 *
 * Three kinds of complex live on the cube. With m the circle through the basepoint (the marked circle):
 *   UNREDUCED  all sets S;
 *   SUB        the reduced complexes of the stage-4 brief: the sets S that contain m (even: the subcomplex X_p D,
 *              odd: the image of w -> w ^ a_p), with q shifted up by one;
 *   QUOTIENT   the reduced complexes of stage 3: the sets S that do not contain m (X acts by 0 on the marked circle;
 *              odd: the quotient by the words containing m), with q shifted down by one.
 * In both reduced kinds the local index of a generator is the set S with the bit of m removed, so corresponding
 * generators of SUB and QUOTIENT have the same index and the same (t, q).
 */
public final class Gens {
    public static final int UNREDUCED = 0, QUOTIENT = 1, SUB = 2;
    public final Cube cube;
    public final int mode;
    public final boolean reduced;
    public final int basepoint;
    public final int N;
    public final int[] base;
    public final byte[] mark;
    public final int[] t, q;

    public Gens(Cube cube, int mode, int basepointEdge) {
        this.cube = cube;
        this.mode = mode;
        this.reduced = mode != UNREDUCED;
        this.basepoint = basepointEdge;
        if (reduced && (basepointEdge < 0 || basepointEdge >= cube.ne)) throw new IllegalArgumentException("a reduced complex needs a basepoint");
        int nv = cube.nv;
        base = new int[nv + 1];
        mark = new byte[nv];
        long tot = 0;
        for (int v = 0; v < nv; v++) {
            base[v] = (int) tot;
            mark[v] = reduced ? cube.circ[v][basepointEdge] : -1;
            tot += 1L << (reduced ? cube.nc[v] - 1 : cube.nc[v]);
            if (tot > Integer.MAX_VALUE) throw new IllegalArgumentException("complex too large");
        }
        base[nv] = (int) tot;
        N = (int) tot;
        t = new int[N];
        q = new int[N];
        PD pd = cube.pd;
        int shift = mode == SUB ? 1 : mode == QUOTIENT ? -1 : 0;
        for (int v = 0; v < nv; v++) {
            int k = cube.nc[v], w = Integer.bitCount(v);
            int cnt = base[v + 1] - base[v];
            for (int l = 0; l < cnt; l++) {
                int S = set(v, l);
                int g = base[v] + l;
                t[g] = w - pd.nMinus;
                q[g] = w + k - 2 * Integer.bitCount(S) + pd.nPlus - 2 * pd.nMinus + shift;
            }
        }
    }

    /** inserts a 0 bit at position m */
    static int expand(int l, int m) {
        int low = l & ((1 << m) - 1);
        return low | ((l >>> m) << (m + 1));
    }

    /** removes bit m */
    static int compress(int S, int m) {
        int low = S & ((1 << m) - 1);
        return low | ((S >>> (m + 1)) << m);
    }

    /** index of the generator (v, S); S must be a set of this complex (see belongs) */
    public int idx(int v, int S) {
        return base[v] + (reduced ? compress(S, mark[v]) : S);
    }

    /** true if the set S at vertex v is a generator of this complex */
    public boolean belongs(int v, int S) {
        if (mode == UNREDUCED) return true;
        boolean has = (S >> mark[v] & 1) != 0;
        return mode == SUB ? has : !has;
    }

    /** the set S of local generator l at vertex v */
    public int set(int v, int l) {
        if (mode == UNREDUCED) return l;
        int S = expand(l, mark[v]);
        return mode == SUB ? S | (1 << mark[v]) : S;
    }

    public int count(int v) {
        return base[v + 1] - base[v];
    }

    /** the vertex of generator g */
    public int vertexOf(int g) {
        int lo = 0, hi = cube.nv;           // base[lo] <= g < base[hi]
        while (hi - lo > 1) {
            int mid = (lo + hi) >>> 1;
            if (base[mid] <= g) lo = mid; else hi = mid;
        }
        return lo;
    }
}
