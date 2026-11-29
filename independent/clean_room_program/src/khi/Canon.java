package khi;

import java.math.BigInteger;
import java.util.ArrayList;
import java.util.HashMap;

/**
 * The canonical generators of the Bar-Natan complex at h = 1 (and, for knots, of the Lee complex).
 *
 * For a set E of components, o_E is the given orientation with the components of E reversed. The o_E-oriented
 * resolution is a vertex of the cube; two circles of it that meet at a crossing get different labels 0 / 1
 * (Rasmussen's rule: the parity of the number of circles separating a circle from infinity, plus its orientation, is
 * the colour of the face on the left of the circle in the checkerboard colouring of the faces, and the faces on the
 * left of the two strands of a crossing have different colours). So on a connected diagram the labelling is fixed up
 * to exchanging 0 and 1. The generator s_{o_E} carries e1 = X on the circles with label 0 and e2 = 1 - X on the
 * circles with label 1.
 *
 * A PD code does not say how the connected pieces of a split diagram lie in the plane. The labelling is therefore
 * normalised piece by piece: for E = empty the circle through the smallest edge of every piece has label 0, and
 * reversing a component exchanges the labels along it. This is Rasmussen's rule for the pieces placed side by side,
 * each with the face on the left of its smallest edge as the outer face. Any other placement exchanges e1 and e2 on
 * whole pieces, which is the generator of another set E (the given one together with all components of the piece).
 */
final class Canon {
    static final class Chain {
        /** the components whose orientation is reversed (bit i = component i) */
        final int emask;
        /** homological degree */
        final int t;
        final HashMap<Integer, BigInteger> vec;

        Chain(int emask, int t, HashMap<Integer, BigInteger> vec) {
            this.emask = emask;
            this.t = t;
            this.vec = vec;
        }
    }

    private Canon() { }

    /** the oriented resolution of the orientation o_E */
    static int vertexFor(PD pd, int emask) {
        int v = 0;
        for (int k = 0; k < pd.n; k++) {
            boolean ru = (emask >> pd.comp[pd.x[k][0]] & 1) != 0, ro = (emask >> pd.comp[pd.x[k][1]] & 1) != 0;
            boolean positive = pd.pos[k] == (ru == ro);
            if (!positive) v |= 1 << k;
        }
        return v;
    }

    /** the labels 0 / 1 of the circles of the o_E-oriented resolution v */
    static int[] circleLabels(Cube cube, int v, int emask) {
        PD pd = cube.pd;
        int k = cube.nc[v];
        byte[] cv = cube.circ[v];
        int[] label = new int[k];
        java.util.Arrays.fill(label, -1);
        // the two strands of a resolved crossing pass through the edges a and c
        int[] ca = new int[pd.n], cc = new int[pd.n];
        for (int i = 0; i < pd.n; i++) {
            ca[i] = cv[pd.x[i][0]];
            cc[i] = cv[pd.x[i][2]];
            if (ca[i] == cc[i]) throw new IllegalStateException(pd.name + ": a circle of an oriented resolution passes twice through crossing " + i);
        }
        boolean[] rooted = new boolean[pd.npieces];
        for (int e = 0; e < cube.ne; e++) {
            int q = pd.pieceOfEdge[e];
            if (rooted[q]) continue;
            rooted[q] = true;                                 // e is the smallest edge of its piece
            label[cv[e]] = (emask >> pd.comp[e] & 1);
        }
        boolean progress = true;
        while (progress) {
            progress = false;
            for (int i = 0; i < pd.n; i++) {
                int a = label[ca[i]], c = label[cc[i]];
                if (a >= 0 && c < 0) { label[cc[i]] = 1 - a; progress = true; }
                else if (c >= 0 && a < 0) { label[ca[i]] = 1 - c; progress = true; }
                else if (a >= 0 && a == c) throw new IllegalStateException(pd.name + ": the circles of an oriented resolution cannot be two-coloured");
            }
        }
        for (int c = 0; c < k; c++) if (label[c] < 0) throw new IllegalStateException(pd.name + ": a circle of an oriented resolution meets no crossing");
        return label;
    }

    /**
     * All canonical generators of the Bar-Natan complex at h = 1 that lie in the complex g: every s_{o_E} for an
     * unreduced complex; those with e1 = X on the marked circle for the subcomplex X_p D; and for the quotient by
     * X_p those with e2 on the marked circle (their classes; the marked circle then carries 1).
     */
    static ArrayList<Chain> all(Gens g) {
        Cube cube = g.cube;
        PD pd = cube.pd;
        if (pd.ncomp > 16) throw new IllegalArgumentException(pd.name + ": too many components");
        ArrayList<Chain> res = new ArrayList<>();
        for (int emask = 0; emask < (1 << pd.ncomp); emask++) {
            int v = vertexFor(pd, emask);
            int[] label = circleLabels(cube, v, emask);
            int k = cube.nc[v];
            int mk = g.reduced ? g.mark[v] : -1;
            if (g.mode == Gens.SUB && label[mk] != 0) continue;
            if (g.mode == Gens.QUOTIENT && label[mk] != 1) continue;
            int fixed = 0, nfree = 0;
            int[] free = new int[k];
            for (int c = 0; c < k; c++) {
                if (label[c] == 0) fixed |= 1 << c;
                else if (c != mk) free[nfree++] = c;          // in the quotient the marked circle never carries X
            }
            HashMap<Integer, BigInteger> vec = new HashMap<>();
            for (int sub = 0; sub < (1 << nfree); sub++) {
                int S = fixed;
                for (int j = 0; j < nfree; j++) if ((sub >> j & 1) != 0) S |= 1 << free[j];
                vec.put(g.idx(v, S), (Integer.bitCount(sub) & 1) == 0 ? BigInteger.ONE : BigInteger.ONE.negate());
            }
            res.add(new Chain(emask, Integer.bitCount(v) - pd.nMinus, vec));
        }
        return res;
    }

    /** true if E is empty or everything: the generator belongs to the given orientation or to its total reversal */
    static boolean isGivenOrientation(PD pd, int emask) {
        return emask == 0 || emask == (1 << pd.ncomp) - 1;
    }

    /**
     * The other placements of the pieces without basepoint: emask is one of them if it reverses whole pieces only
     * (and, to be the generator that survives in the reduced complex, possibly everything).
     */
    static boolean isPlacement(PD pd, int emask) {
        int full = (1 << pd.ncomp) - 1;
        for (int q = 0; q < pd.npieces; q++) {
            int pm = 0;
            for (int i : pd.componentsOfPiece(q)) pm |= 1 << i;
            int part = emask & pm;
            if (part != 0 && part != pm) return false;
        }
        return emask >= 0 && emask <= full;
    }

    /** The two canonical cycles of the unreduced Lee complex of the given orientation: X + 1 and X - 1 on the two classes of circles. */
    static ArrayList<HashMap<Integer, BigInteger>> lee(Gens g) {
        if (g.reduced) throw new IllegalArgumentException("the Lee complex is used unreduced");
        Cube cube = g.cube;
        int v0 = cube.orientedVertex();
        int[] label = circleLabels(cube, v0, 0);
        int k = cube.nc[v0];
        ArrayList<HashMap<Integer, BigInteger>> res = new ArrayList<>();
        for (int s = 0; s < 2; s++) {
            HashMap<Integer, BigInteger> vec = new HashMap<>();
            for (int S = 0; S < (1 << k); S++) {
                int coef = 1;
                for (int c = 0; c < k; c++) if (label[c] != s && (S >> c & 1) == 0) coef = -coef;
                vec.put(g.idx(v0, S), BigInteger.valueOf(coef));
            }
            res.add(vec);
        }
        return res;
    }
}
