package khi;

/**
 * The odd Khovanov differential of Ozsvath, Rasmussen and Szabo on the cube, in the form used by Dunfield, Lipshitz
 * and Schuetz: at each vertex the exterior algebra on the circles (basis: wedge words in increasing circle order);
 * a merge is induced by identifying the two circles; a split of Z into A1 and A2 is w -> (A1 - A2) ^ w', where w'
 * is w with Z replaced by A1.
 *
 * Each crossing X[a,b,c,d] carries an arrow in its 0-resolution, by default from the strand a-b to the strand c-d.
 * Turned counterclockwise by 90 degrees it points, in the 1-resolution, from the strand b-c to the strand a-d; so
 * A1 is the circle through b and A2 the circle through a. A reversed arrow exchanges A1 and A2.
 *
 * A square face is of type C or A if the two composites agree or differ by a sign, and of type X or Y if they
 * vanish (both arrows have their feet on one circle, interleaved). Rule for X and Y, from Figure 2 of [ORS]:
 * traverse the circle so that arrow 1 lies on the left, starting at the tail of arrow 1; the face is of type X if
 * the first foot of arrow 2 that is met is its tail, and of type Y if it is its head.
 */
final class OddDiff {
    static final byte A = 0, C = 1, X = 2, Y = 3;
    final Cube cube;
    final PD pd;
    final int n, ne;
    final boolean[] rev;
    final byte[] faceType;
    final int[] count = new int[4];
    private final int[][] mateK, mateP;

    OddDiff(Cube cube, boolean[] rev) {
        this.cube = cube;
        this.pd = cube.pd;
        this.n = cube.n;
        this.ne = cube.ne;
        this.rev = rev;
        mateK = new int[n][4];
        mateP = new int[n][4];
        int[] fk = new int[ne], fp = new int[ne];
        java.util.Arrays.fill(fk, -1);
        for (int k = 0; k < n; k++)
            for (int p = 0; p < 4; p++) {
                int e = pd.x[k][p];
                if (fk[e] < 0) { fk[e] = k; fp[e] = p; }
                else { mateK[k][p] = fk[e]; mateP[k][p] = fp[e]; mateK[fk[e]][fp[e]] = k; mateP[fk[e]][fp[e]] = p; }
            }
        faceType = new byte[cube.nv * n * n];
        int[] s1 = new int[4], c1 = new int[4], s2 = new int[4], c2 = new int[4];
        for (int v = 0; v < cube.nv; v++)
            for (int i = 0; i < n; i++) {
                if ((v >> i & 1) != 0) continue;
                for (int j = i + 1; j < n; j++) {
                    if ((v >> j & 1) != 0) continue;
                    int n1 = composite(v, i, j, s1, c1), n2 = composite(v, j, i, s2, c2);
                    byte type;
                    if (n1 == 0 && n2 == 0) type = ladybugIsX(v, i, j) ? X : Y;
                    else {
                        int rel = compare(s1, c1, n1, s2, c2, n2);
                        if (rel == 0) throw new IllegalStateException("the two composites of a face are not equal up to sign");
                        type = rel > 0 ? C : A;
                    }
                    faceType[(v * n + i) * n + j] = type;
                    count[type]++;
                }
            }
    }

    // ---- the unsigned edge maps

    private boolean cMerge;
    private int cK, cA, cB, cZ, cA1, cA2;
    private final int[] cmap = new int[32], word = new int[40], word2 = new int[40];
    private final int[] oS = new int[2], oC = new int[2];

    private void prep(int v, int i) {
        int w = v | (1 << i);
        byte[] cv = cube.circ[v], cw = cube.circ[w];
        int a = pd.x[i][0], b = pd.x[i][1], c = pd.x[i][2];
        for (int e = 0; e < ne; e++) cmap[cv[e]] = cw[e];
        cK = cube.nc[v];
        cMerge = cube.nc[w] == cK - 1;
        if (cMerge) { cA = cv[a]; cB = cv[c]; }
        else {
            cZ = cv[a];
            cA1 = rev[i] ? cw[a] : cw[b];
            cA2 = rev[i] ? cw[b] : cw[a];
        }
    }

    /** sorts w[0..len) increasingly; returns the sign of the permutation (entries are distinct) */
    private static int sortSign(int[] w, int len) {
        int sign = 1;
        for (int i = 1; i < len; i++) {
            int x = w[i], j = i - 1;
            while (j >= 0 && w[j] > x) { w[j + 1] = w[j]; j--; sign = -sign; }
            w[j + 1] = x;
        }
        return sign;
    }

    private static int mask(int[] w, int len) {
        int m = 0;
        for (int i = 0; i < len; i++) m |= 1 << w[i];
        return m;
    }

    /** the image of the wedge word S under the edge map prepared by prep(); returns the number of terms */
    private int terms(int S) {
        int len = 0;
        if (cMerge) {
            if ((S >> cA & 1) != 0 && (S >> cB & 1) != 0) return 0;
            for (int s = 0; s < cK; s++) if ((S >> s & 1) != 0) word[len++] = cmap[s];
            oC[0] = sortSign(word, len);
            oS[0] = mask(word, len);
            return 1;
        }
        if ((S >> cZ & 1) == 0) {
            word[len++] = cA1;
            for (int s = 0; s < cK; s++) if ((S >> s & 1) != 0) word[len++] = cmap[s];
            System.arraycopy(word, 0, word2, 0, len);
            word2[0] = cA2;
            oC[0] = sortSign(word, len);
            oS[0] = mask(word, len);
            oC[1] = -sortSign(word2, len);
            oS[1] = mask(word2, len);
            return 2;
        }
        word[len++] = cA2;
        for (int s = 0; s < cK; s++) if ((S >> s & 1) != 0) word[len++] = (s == cZ) ? cA1 : cmap[s];
        oC[0] = -sortSign(word, len);
        oS[0] = mask(word, len);
        return 1;
    }

    /** the composite "first i, then j" applied to the empty word at v; collects the terms; returns their number */
    private int composite(int v, int i, int j, int[] rs, int[] rc) {
        prep(v, i);
        int n1 = terms(0);
        int[] ms = {oS[0], oS[1]}, mc = {oC[0], oC[1]};
        prep(v | (1 << i), j);
        int cnt = 0;
        for (int a = 0; a < n1; a++) {
            int n2 = terms(ms[a]);
            for (int b = 0; b < n2; b++) {
                int S = oS[b], co = mc[a] * oC[b], f = -1;
                for (int k = 0; k < cnt; k++) if (rs[k] == S) { f = k; break; }
                if (f < 0) { rs[cnt] = S; rc[cnt] = co; cnt++; } else rc[f] += co;
            }
        }
        int out = 0;
        for (int k = 0; k < cnt; k++) if (rc[k] != 0) { rs[out] = rs[k]; rc[out] = rc[k]; out++; }
        return out;
    }

    /** +1 if the two chains are equal, -1 if they are negatives of each other, 0 otherwise */
    private static int compare(int[] s1, int[] c1, int n1, int[] s2, int[] c2, int n2) {
        if (n1 != n2 || n1 == 0) return 0;
        int rel = 0;
        for (int a = 0; a < n1; a++) {
            int f = -1;
            for (int b = 0; b < n2; b++) if (s2[b] == s1[a]) { f = b; break; }
            if (f < 0) return 0;
            int r = c1[a] == c2[f] ? 1 : c1[a] == -c2[f] ? -1 : 0;
            if (r == 0 || (rel != 0 && r != rel)) return 0;
            rel = r;
        }
        return rel;
    }

    /** the planar rule for a face whose composites vanish */
    private boolean ladybugIsX(int v, int i, int j) {
        int k = i, p = rev[i] ? 3 : 1;      // we have just passed the tail strand of arrow i with the arrow on the left
        for (int steps = 0; steps <= 2 * ne; steps++) {
            int k2 = mateK[k][p], p2 = mateP[k][p];
            if (k2 == j) {
                if (p2 != 1 && p2 != 3) throw new IllegalStateException("planarity: both arrows of a type X/Y face lie on the same side");
                return (p2 < 2) != rev[j];
            }
            if (k2 == i) throw new IllegalStateException("the feet of the two arrows of a type X/Y face do not interleave");
            k = k2;
            p = ((v >> k2 & 1) == 0) ? (p2 ^ 1) : (3 - p2);
        }
        throw new IllegalStateException("circle traversal did not close");
    }

    byte faceType(int v, int i, int j) {
        return i < j ? faceType[(v * n + i) * n + j] : faceType[(v * n + j) * n + i];
    }

    private static int phi(byte type, boolean typeY) {
        return (type == A || type == (typeY ? Y : X)) ? 1 : -1;
    }

    /**
     * An edge assignment of type X (or Y): eps[v * n + i] = +-1 for the edge that changes crossing i at v, such that
     * the product round a face is +1 on faces of type A and X (resp. A and Y) and -1 on the others. It is 1 on the
     * edges that change a crossing after all 1-entries of the vertex (a spanning tree); every other edge (v, i) is
     * fixed by the face spanned by i and the last 1-entry of v. The condition is then verified on every face.
     */
    byte[] edgeAssignment(boolean typeY) {
        int nv = cube.nv;
        byte[] eps = new byte[nv * n];
        for (int v = 0; v < nv; v++) {
            int hb = 31 - Integer.numberOfLeadingZeros(v);
            for (int i = 0; i < n; i++) {
                if ((v >> i & 1) != 0) continue;
                if (i > hb) { eps[v * n + i] = 1; continue; }
                int w = v & ~(1 << hb);
                eps[v * n + i] = (byte) (phi(faceType(w, i, hb), typeY) * eps[w * n + i]);
            }
        }
        for (int v = 0; v < nv; v++)
            for (int i = 0; i < n; i++) {
                if ((v >> i & 1) != 0) continue;
                for (int j = i + 1; j < n; j++) {
                    if ((v >> j & 1) != 0) continue;
                    int prod = eps[v * n + i] * eps[(v | 1 << i) * n + j] * eps[v * n + j] * eps[(v | 1 << j) * n + i];
                    if (prod != phi(faceType(v, i, j), typeY))
                        throw new IllegalStateException("no edge assignment: the face types do not form a cocycle (vertex " + v + ", crossings " + i + ", " + j + ")");
                }
            }
        return eps;
    }

    /** adds the odd differential for the edge assignment eps as the given member */
    void build(Fam fam, int member, Gens g, byte[] eps) {
        for (int v = 0; v < cube.nv; v++) {
            int cnt = g.count(v);
            for (int i = 0; i < n; i++) {
                if ((v >> i & 1) != 0) continue;
                int w = v | (1 << i);
                prep(v, i);
                int e = eps[v * n + i];
                for (int l = 0; l < cnt; l++) {
                    int S = g.set(v, l);
                    int nt = terms(S);
                    for (int k = 0; k < nt; k++) {
                        if (!g.belongs(w, oS[k])) {
                            if (g.mode == Gens.SUB) throw new IllegalStateException("the words containing the marked circle are not closed under the odd differential");
                            continue;
                        }
                        fam.add(member, g.base[v] + l, g.idx(w, oS[k]), e * oC[k]);
                    }
                }
            }
        }
    }
}
