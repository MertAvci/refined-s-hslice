package khi;

import java.util.ArrayList;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * Planar diagram code in the KnotTheory convention, for knots and (stage 4) for oriented links with a basepoint.
 * X[a,b,c,d] lists the incoming under-strand first and then the other three edge ends counterclockwise.
 *
 * Inside the program the edges of component i carry the consecutive labels lo[i]..hi[i] and the component is oriented
 * in the direction of increasing labels (hi[i] is followed by lo[i]). For a knot this is the stage-3 convention:
 * labels 0..2n-1 along the knot, and a crossing is positive exactly when b - d = 1 (mod 2n). For a link the
 * orientation comes from the COMPONENTS field of the input; a crossing is positive exactly when the over-strand runs
 * from d to b. The basepoint lies on the edge "base" (-1: no basepoint).
 */
public final class PD {
    public final String name;
    public final int n;
    public final int[][] x;
    public final boolean[] pos;
    public final int nPlus, nMinus;
    /** components and their label ranges */
    public final int ncomp;
    public final int[] lo, hi;
    /** component of each edge */
    public final int[] comp;
    /** the edge that carries the basepoint, or -1 */
    public final int base;
    /** the label of the base edge in the input line (differs from base only if the input was relabelled) */
    public final int inputBase;
    /** connected pieces of the diagram (a split diagram has more than one) */
    public final int npieces;
    public final int[] pieceOfCrossing, pieceOfEdge;

    /** A knot diagram in the stage-3 format, with the stage-3 checks. The basepoint is on edge 0. */
    public PD(String name, int[][] x) {
        this(name, checkKnot(name, x), new int[] {0}, new int[] {2 * x.length - 1}, 0, 0);
    }

    private static int[][] checkKnot(String name, int[][] x) {
        int n = x.length;
        if (n < 2) throw new IllegalArgumentException(name + ": at least 2 crossings are required");
        int m = 2 * n;
        int[] in = new int[m], out = new int[m];
        for (int k = 0; k < n; k++) {
            if (x[k].length != 4) throw new IllegalArgumentException(name + ": crossing " + k + " needs 4 labels");
            for (int e : x[k]) if (e < 0 || e >= m) throw new IllegalArgumentException(name + ": label out of range: " + e);
            int a = x[k][0], b = x[k][1], c = x[k][2], d = x[k][3];
            if (Math.floorMod(c - a, m) != 1)
                throw new IllegalArgumentException(name + ": crossing " + k + ": under-strand labels are not consecutive");
            boolean p = Math.floorMod(b - d, m) == 1, ng = Math.floorMod(d - b, m) == 1;
            if (p == ng) throw new IllegalArgumentException(name + ": crossing " + k + ": over-strand labels are not consecutive");
            in[a]++; out[c]++;
            if (p) { in[d]++; out[b]++; } else { in[b]++; out[d]++; }
        }
        for (int e = 0; e < m; e++)
            if (in[e] != 1 || out[e] != 1) throw new IllegalArgumentException(name + ": label " + e + " is not used once in each direction");
        return x;
    }

    /**
     * A diagram whose components are the label ranges lo[i]..hi[i], oriented by increasing labels. The crossing
     * signs are derived from this orientation; an inconsistent diagram is rejected.
     */
    PD(String name, int[][] x, int[] lo, int[] hi, int base, int inputBase) {
        this.name = name;
        this.n = x.length;
        this.x = x;
        this.lo = lo;
        this.hi = hi;
        this.ncomp = lo.length;
        this.base = base;
        this.inputBase = inputBase;
        if (n < 1) throw new IllegalArgumentException(name + ": no crossings");
        int m = 2 * n;
        comp = new int[m];
        java.util.Arrays.fill(comp, -1);
        for (int i = 0; i < ncomp; i++) {
            if (lo[i] < 0 || hi[i] >= m || lo[i] > hi[i]) throw new IllegalArgumentException(name + ": bad label range of component " + i);
            for (int e = lo[i]; e <= hi[i]; e++) {
                if (comp[e] >= 0) throw new IllegalArgumentException(name + ": label " + e + " lies in two components");
                comp[e] = i;
            }
        }
        for (int e = 0; e < m; e++) if (comp[e] < 0) throw new IllegalArgumentException(name + ": label " + e + " lies in no component");
        if (base < -1 || base >= m) throw new IllegalArgumentException(name + ": the base edge " + base + " is not an edge");
        int[] cnt = new int[m];
        for (int k = 0; k < n; k++) {
            if (x[k].length != 4) throw new IllegalArgumentException(name + ": crossing " + k + " needs 4 labels");
            for (int e : x[k]) {
                if (e < 0 || e >= m) throw new IllegalArgumentException(name + ": label out of range: " + e);
                cnt[e]++;
            }
        }
        for (int e = 0; e < m; e++) if (cnt[e] != 2) throw new IllegalArgumentException(name + ": edge " + e + " has " + cnt[e] + " ends at crossings, not two");

        // ---- orientation: heads and tails of the edges, and the crossing signs
        int[] in = new int[m], out = new int[m];
        byte[] sg = new byte[n];
        ArrayList<Integer> open = new ArrayList<>();
        for (int k = 0; k < n; k++) {
            int a = x[k][0], b = x[k][1], c = x[k][2], d = x[k][3];
            if (next(a) != c) {
                if (next(c) == a) throw new IllegalArgumentException(name + ": crossing " + k + ": the under-strand " + a + " -> " + c + " runs against its component's order");
                throw new IllegalArgumentException(name + ": crossing " + k + ": the under-strand edges " + a + ", " + c + " are not consecutive in a component");
            }
            in[a]++; out[c]++;
            boolean p = next(d) == b, ng = next(b) == d;
            if (!p && !ng) throw new IllegalArgumentException(name + ": crossing " + k + ": the over-strand edges " + b + ", " + d + " are not consecutive in a component");
            if (p && ng) open.add(k);                    // a component with two edges: the order alone does not decide
            else if (p) { sg[k] = 1; in[d]++; out[b]++; }
            else { sg[k] = 2; in[b]++; out[d]++; }
        }
        boolean progress = true;
        while (progress && !open.isEmpty()) {
            progress = false;
            for (int idx = 0; idx < open.size(); idx++) {
                int k = open.get(idx), b = x[k][1], d = x[k][3];
                boolean canPos = in[d] == 0 && out[b] == 0, canNeg = in[b] == 0 && out[d] == 0;
                if (canPos == canNeg) {
                    if (!canPos) throw new IllegalArgumentException(name + ": crossing " + k + ": the over-strand " + b + ", " + d + " cannot be oriented consistently");
                    continue;
                }
                if (canPos) { sg[k] = 1; in[d]++; out[b]++; } else { sg[k] = 2; in[b]++; out[d]++; }
                open.remove(idx--);
                progress = true;
            }
        }
        if (!open.isEmpty()) throw new IllegalArgumentException(name + ": the orientation of a two-edge component is not determined (it never passes under)");
        for (int e = 0; e < m; e++)
            if (in[e] != 1 || out[e] != 1) throw new IllegalArgumentException(name + ": edge " + e + " is not used once in each direction");
        pos = new boolean[n];
        int np = 0;
        for (int k = 0; k < n; k++) { pos[k] = sg[k] == 1; if (pos[k]) np++; }
        nPlus = np;
        nMinus = n - np;

        // ---- connected pieces
        int[] par = new int[n];
        for (int k = 0; k < n; k++) par[k] = k;
        int[] first = new int[m];
        java.util.Arrays.fill(first, -1);
        for (int k = 0; k < n; k++)
            for (int e : x[k]) {
                if (first[e] < 0) first[e] = k;
                else { int ra = find(par, first[e]), rb = find(par, k); if (ra != rb) par[Math.max(ra, rb)] = Math.min(ra, rb); }
            }
        pieceOfCrossing = new int[n];
        int[] id = new int[n];
        java.util.Arrays.fill(id, -1);
        int np2 = 0;
        for (int k = 0; k < n; k++) {
            int r = find(par, k);
            if (id[r] < 0) id[r] = np2++;
            pieceOfCrossing[k] = id[r];
        }
        npieces = np2;
        pieceOfEdge = new int[m];
        for (int e = 0; e < m; e++) pieceOfEdge[e] = pieceOfCrossing[first[e]];
    }

    private static int find(int[] par, int k) {
        while (par[k] != k) { par[k] = par[par[k]]; k = par[k]; }
        return k;
    }

    /** the edge that follows e along its component */
    public int next(int e) {
        int i = comp[e];
        return e == hi[i] ? lo[i] : e + 1;
    }

    public boolean isKnot() {
        return ncomp == 1;
    }

    private static final Pattern XP = Pattern.compile("X\\[\\s*(\\d+)\\s*,\\s*(\\d+)\\s*,\\s*(\\d+)\\s*,\\s*(\\d+)\\s*\\]");
    private static final Pattern LIST = Pattern.compile("\\[([^\\[\\]]*)\\]");

    private static ArrayList<int[]> crossings(String text) {
        Matcher mt = XP.matcher(text);
        ArrayList<int[]> xs = new ArrayList<>();
        while (mt.find()) {
            int[] c = new int[4];
            for (int i = 0; i < 4; i++) c[i] = Integer.parseInt(mt.group(i + 1));
            xs.add(c);
        }
        return xs;
    }

    /** Parses a knot line "name = PD[X[a,b,c,d],...]". Labels may start at 0 or at 1. */
    public static PD parse(String line) {
        int eq = line.indexOf('=');
        if (eq < 0) throw new IllegalArgumentException("no '=' in line: " + line);
        String name = line.substring(0, eq).trim();
        ArrayList<int[]> xs = crossings(line.substring(eq + 1));
        if (xs.isEmpty()) throw new IllegalArgumentException(name + ": no crossings found");
        int[][] x = xs.toArray(new int[0][]);
        int min = Integer.MAX_VALUE;
        for (int[] c : x) for (int v : c) min = Math.min(min, v);
        if (min == 1) for (int[] c : x) for (int i = 0; i < 4; i++) c[i]--;
        return new PD(name, x);
    }

    public static boolean isLinkLine(String line) {
        return line.contains("COMPONENTS");
    }

    /**
     * Parses a link line "NAME = PD[X[a,b,c,d],...] ; COMPONENTS[[e,e,...],[e,...]] ; BASE e".
     * Each component is given by its edges in the order of its orientation. A line whose PD and COMPONENTS are
     * inconsistent is rejected with an IllegalArgumentException.
     */
    public static PD parseLink(String line) {
        int eq = line.indexOf('=');
        if (eq < 0) throw new IllegalArgumentException("no '=' in line: " + line);
        String name = line.substring(0, eq).trim();
        String[] parts = line.substring(eq + 1).split(";");
        String pdText = null, compText = null, baseText = null;
        for (String p : parts) {
            String s = p.trim();
            if (s.startsWith("PD")) pdText = s;
            else if (s.startsWith("COMPONENTS")) compText = s.substring("COMPONENTS".length()).trim();
            else if (s.startsWith("BASE")) baseText = s.substring(4).trim();
            else if (!s.isEmpty()) throw new IllegalArgumentException(name + ": unknown field: " + s);
        }
        if (pdText == null || compText == null || baseText == null) throw new IllegalArgumentException(name + ": PD, COMPONENTS and BASE are required");
        ArrayList<int[]> xs = crossings(pdText);
        if (xs.isEmpty()) throw new IllegalArgumentException(name + ": no crossings found");
        int n = xs.size(), m = 2 * n;
        if (!compText.startsWith("[") || !compText.endsWith("]")) throw new IllegalArgumentException(name + ": malformed COMPONENTS");
        ArrayList<int[]> comps = new ArrayList<>();
        Matcher mt = LIST.matcher(compText.substring(1, compText.length() - 1));
        while (mt.find()) {
            String[] items = mt.group(1).split(",");
            int[] c = new int[items.length];
            for (int i = 0; i < items.length; i++) c[i] = Integer.parseInt(items[i].trim());
            comps.add(c);
        }
        if (comps.isEmpty()) throw new IllegalArgumentException(name + ": no components found");
        int rawBase;
        try { rawBase = Integer.parseInt(baseText); } catch (NumberFormatException e) { throw new IllegalArgumentException(name + ": malformed BASE: " + baseText); }
        // every edge of the PD has exactly two ends at crossings, and COMPONENTS lists exactly these edges once
        java.util.TreeMap<Integer, Integer> ends = new java.util.TreeMap<>();
        for (int[] c : xs) for (int e : c) ends.merge(e, 1, Integer::sum);
        for (java.util.Map.Entry<Integer, Integer> e : ends.entrySet())
            if (e.getValue() != 2) throw new IllegalArgumentException(name + ": edge " + e.getKey() + " has " + e.getValue() + " ends at crossings, not two");
        if (ends.size() != m) throw new IllegalArgumentException(name + ": " + ends.size() + " edges for " + n + " crossings");
        java.util.HashMap<Integer, Integer> relabel = new java.util.HashMap<>();
        int[] lo = new int[comps.size()], hi = new int[comps.size()];
        int off = 0;
        for (int i = 0; i < comps.size(); i++) {
            lo[i] = off;
            for (int e : comps.get(i)) {
                if (!ends.containsKey(e)) throw new IllegalArgumentException(name + ": COMPONENTS lists " + e + ", which is not an edge of the PD");
                if (relabel.put(e, off++) != null) throw new IllegalArgumentException(name + ": COMPONENTS lists edge " + e + " twice");
            }
            hi[i] = off - 1;
        }
        if (relabel.size() != m) throw new IllegalArgumentException(name + ": COMPONENTS lists " + relabel.size() + " of the " + m + " edges");
        if (!relabel.containsKey(rawBase)) throw new IllegalArgumentException(name + ": BASE " + rawBase + " is not an edge");
        int[][] x = new int[n][4];
        for (int k = 0; k < n; k++) for (int p = 0; p < 4; p++) x[k][p] = relabel.get(xs.get(k)[p]);
        return new PD(name, x, lo, hi, relabel.get(rawBase), rawBase);
    }

    /** true if the edge end at position p of crossing k points into the crossing. */
    public boolean incoming(int k, int p) {
        switch (p) {
            case 0: return true;
            case 2: return false;
            case 1: return !pos[k];
            default: return pos[k];
        }
    }

    private static int[][] copy(int[][] x) {
        int[][] y = new int[x.length][];
        for (int k = 0; k < x.length; k++) y[k] = x[k].clone();
        return y;
    }

    private PD derived(String newName, int[][] y) {
        return new PD(newName, y, lo, hi, base, inputBase);
    }

    /** The same diagram with crossing k changed. */
    public PD changeCrossing(int k) {
        int[][] y = copy(x);
        int a = x[k][0], b = x[k][1], c = x[k][2], d = x[k][3];
        y[k] = pos[k] ? new int[] {d, a, b, c} : new int[] {b, c, d, a};
        return derived("x" + k + "(" + name + ")", y);   // another link in general: the name must not look like a table name
    }

    /** The mirror image: the same diagram with every crossing changed; orientations and basepoint are kept. */
    public PD mirror() {
        int[][] y = new int[n][];
        for (int k = 0; k < n; k++) {
            int a = x[k][0], b = x[k][1], c = x[k][2], d = x[k][3];
            y[k] = pos[k] ? new int[] {d, a, b, c} : new int[] {b, c, d, a};
        }
        PD r = derived(name + "~mirror", y);
        for (int k = 0; k < n; k++) if (r.pos[k] == pos[k]) throw new IllegalStateException(name + ": mirror did not change crossing " + k);
        return r;
    }

    /** The same link seen from the other side of the plane: reflect the plane and change every crossing. */
    public PD otherSide() {
        int[][] y = new int[n][];
        for (int k = 0; k < n; k++) {
            int a = x[k][0], b = x[k][1], c = x[k][2], d = x[k][3];
            y[k] = pos[k] ? new int[] {d, c, b, a} : new int[] {b, a, d, c};
        }
        PD r = derived(name + "~flip", y);
        for (int k = 0; k < n; k++) if (r.pos[k] != pos[k]) throw new IllegalStateException(name + ": the other side changed the sign of crossing " + k);
        return r;
    }

    /** The same diagram with the basepoint on edge e. */
    public PD withBase(int e) {
        return new PD(name + "~b" + e, x, lo, hi, e, e);
    }

    /** Knots only: cyclic relabelling e -> e + s. This moves the basepoint (edge 0) along the knot. */
    public PD shift(int s) {
        if (!isKnot()) throw new IllegalStateException("shift is for knots; use withBase for links");
        int m = 2 * n;
        int[][] y = copy(x);
        for (int[] c : y) for (int i = 0; i < 4; i++) c[i] = Math.floorMod(c[i] + s, m);
        return new PD(name + "~s" + s, y);
    }

    /** The same diagram with the orientation of every component reversed. */
    public PD reverse() {
        int[][] y = new int[n][];
        for (int k = 0; k < n; k++) {
            int a = flip(x[k][0]), b = flip(x[k][1]), c = flip(x[k][2]), d = flip(x[k][3]);
            y[k] = new int[] {c, d, a, b};
        }
        return new PD(name + "~rev", y, lo, hi, base < 0 ? -1 : flip(base), inputBase);
    }

    private int flip(int e) {
        int i = comp[e];
        return lo[i] + hi[i] - e;
    }

    /** Reidemeister I: a kink on edge e. variant 0..3: bit 1 = the first passage is the over-passage, bit 0 = negative. */
    public PD r1(int e, int variant) {
        int[][] y = new int[n + 1][];
        for (int k = 0; k < n; k++) {
            y[k] = new int[4];
            for (int p = 0; p < 4; p++) {
                int l = x[k][p];
                if (l < e) y[k][p] = l;
                else if (l > e) y[k][p] = l + 2;
                else y[k][p] = incoming(k, p) ? e + 2 : e;
            }
        }
        switch (variant & 3) {
            case 0: y[n] = new int[] {e, e + 2, e + 1, e + 1}; break;
            case 1: y[n] = new int[] {e, e + 1, e + 1, e + 2}; break;
            case 2: y[n] = new int[] {e + 1, e + 1, e + 2, e}; break;
            default: y[n] = new int[] {e + 1, e, e + 2, e + 1}; break;
        }
        int[] l2 = new int[ncomp], h2 = new int[ncomp];
        for (int i = 0; i < ncomp; i++) {
            l2[i] = lo[i] > e ? lo[i] + 2 : lo[i];
            h2[i] = hi[i] >= e ? hi[i] + 2 : hi[i];
        }
        int b2 = base > e ? base + 2 : base;
        return new PD(name + "~r1." + e + "." + variant, y, l2, h2, b2, b2);
    }

    /**
     * The faces of the diagram. A dart (k, p) is the edge end at position p of crossing k, travelled away from the
     * crossing; its face is the one on the left of the direction of travel. Returns face[k][p]. Every connected
     * piece must be planar (n_i + 2 faces); the faces of different pieces are unrelated.
     */
    public int[][] faces() {
        int[][] mk = new int[n][4], mp = new int[n][4];
        int[] fk = new int[2 * n], fp = new int[2 * n];
        java.util.Arrays.fill(fk, -1);
        for (int k = 0; k < n; k++)
            for (int p = 0; p < 4; p++) {
                int e = x[k][p];
                if (fk[e] < 0) { fk[e] = k; fp[e] = p; }
                else { mk[k][p] = fk[e]; mp[k][p] = fp[e]; mk[fk[e]][fp[e]] = k; mp[fk[e]][fp[e]] = p; }
            }
        int[][] face = new int[n][4];
        for (int[] f : face) java.util.Arrays.fill(f, -1);
        int nf = 0;
        for (int k = 0; k < n; k++)
            for (int p = 0; p < 4; p++) {
                if (face[k][p] >= 0) continue;
                int kk = k, pp = p;
                while (face[kk][pp] < 0) {
                    face[kk][pp] = nf;
                    int k2 = mk[kk][pp], p2 = mp[kk][pp];   // arrive at the other end of the edge
                    kk = k2;
                    pp = (p2 + 3) & 3;                        // turn left: the next edge end clockwise
                }
                nf++;
            }
        if (nf != n + 2 * npieces) throw new IllegalStateException(name + ": the diagram is not planar (" + nf + " faces, " + npieces + " pieces)");
        return face;
    }

    /**
     * Reidemeister II inside one piece: a finger of edge e is pushed across a common face over (or under) edge f.
     * Returns null if e and f do not lie on a common face.
     */
    public PD r2(int e, int f, boolean eOver) {
        if (e == f) return null;
        int[][] face = faces();
        int eL = -1, eR = -1, fL = -1, fR = -1;
        for (int k = 0; k < n; k++)
            for (int p = 0; p < 4; p++) {
                boolean in = incoming(k, p);
                if (x[k][p] == e) { if (in) eR = face[k][p]; else eL = face[k][p]; }
                if (x[k][p] == f) { if (in) fR = face[k][p]; else fL = face[k][p]; }
            }
        if (eL == eR || fL == fR) return null;
        boolean eLeft, fLeft;
        if (eL == fL) { eLeft = true; fLeft = true; }
        else if (eR == fL) { eLeft = false; fLeft = true; }
        else if (eL == fR) { eLeft = true; fLeft = false; }
        else if (eR == fR) { eLeft = false; fLeft = false; }
        else return null;
        return r2core(e, f, eOver, eLeft, fLeft);
    }

    /**
     * Reidemeister II between two pieces of a split diagram: the piece of f is placed in the face on the chosen side
     * of e, with the chosen side of f towards e, and a finger of e is pushed over (or under) f. The result is a
     * diagram of the same link in which the two pieces are joined.
     */
    public PD r2Between(int e, int f, boolean eOver, boolean eLeft, boolean fLeft) {
        if (pieceOfEdge[e] == pieceOfEdge[f]) throw new IllegalArgumentException("the two edges lie in the same piece");
        return r2core(e, f, eOver, eLeft, fLeft);
    }

    private PD r2core(int e, int f, boolean eOver, boolean eLeft, boolean fLeft) {
        int e0, f0;
        if (e < f) { e0 = e; f0 = f + 2; } else { f0 = f; e0 = e + 2; }
        int e1 = e0 + 1, e2 = e0 + 2, f1 = f0 + 1, f2 = f0 + 2;
        int lw = Math.min(e, f), hg = Math.max(e, f);
        int[][] y = new int[n + 2][];
        for (int k = 0; k < n; k++) {
            y[k] = new int[4];
            for (int p = 0; p < 4; p++) {
                int l = x[k][p];
                if (l == e) y[k][p] = incoming(k, p) ? e2 : e0;
                else if (l == f) y[k][p] = incoming(k, p) ? f2 : f0;
                else y[k][p] = l < lw ? l : l < hg ? l + 2 : l + 4;
            }
        }
        int[] a, b;   // the crossing met first along e, and the second
        if (eLeft && fLeft) {
            a = eOver ? new int[] {f1, e1, f2, e0} : new int[] {e0, f1, e1, f2};
            b = eOver ? new int[] {f0, e1, f1, e2} : new int[] {e1, f1, e2, f0};
        } else if (!eLeft && fLeft) {
            a = eOver ? new int[] {f0, e1, f1, e0} : new int[] {e0, f0, e1, f1};
            b = eOver ? new int[] {f1, e1, f2, e2} : new int[] {e1, f2, e2, f1};
        } else if (eLeft) {
            a = eOver ? new int[] {f0, e0, f1, e1} : new int[] {e0, f1, e1, f0};
            b = eOver ? new int[] {f1, e2, f2, e1} : new int[] {e1, f1, e2, f2};
        } else {
            a = eOver ? new int[] {f1, e0, f2, e1} : new int[] {e0, f2, e1, f1};
            b = eOver ? new int[] {f0, e2, f1, e1} : new int[] {e1, f0, e2, f1};
        }
        y[n] = a;
        y[n + 1] = b;
        int[] l2 = new int[ncomp], h2 = new int[ncomp];
        for (int i = 0; i < ncomp; i++) {
            int l = lo[i], h = hi[i];
            l2[i] = l == e ? e0 : l == f ? f0 : l < lw ? l : l < hg ? l + 2 : l + 4;
            h2[i] = h == e ? e2 : h == f ? f2 : h < lw ? h : h < hg ? h + 2 : h + 4;
        }
        int b2 = base < 0 ? -1 : base == e ? e0 : base == f ? f0 : base < lw ? base : base < hg ? base + 2 : base + 4;
        PD r = new PD(name + "~r2." + e + "." + f + (eOver ? "o" : "u"), y, l2, h2, b2, b2);
        r.faces();   // planarity check
        return r;
    }

    /** Knots only: connected sum, cutting the last edge of each diagram. */
    public PD connectedSum(PD o) {
        if (!isKnot() || !o.isKnot()) throw new IllegalStateException("connectedSum is for knots");
        int m1 = 2 * n, m2 = 2 * o.n;
        int[][] y = new int[n + o.n][];
        for (int k = 0; k < n; k++) {
            y[k] = new int[4];
            for (int p = 0; p < 4; p++) {
                int l = x[k][p];
                y[k][p] = (l == m1 - 1 && incoming(k, p)) ? m1 + m2 - 1 : l;
            }
        }
        for (int k = 0; k < o.n; k++) {
            y[n + k] = new int[4];
            for (int p = 0; p < 4; p++) {
                int l = o.x[k][p];
                if (l < m2 - 1) y[n + k][p] = m1 + l;
                else y[n + k][p] = o.incoming(k, p) ? m1 - 1 : m1 + m2 - 1;
            }
        }
        return new PD("(" + name + "#" + o.name + ")", y);
    }

    /**
     * The connected piece q as a diagram of its own: its edges are relabelled 0, 1, ... in increasing order. The
     * basepoint is kept if it lies in the piece (otherwise the piece has none).
     */
    public PD piece(int q) {
        int m = 2 * n;
        int[] map = new int[m];
        java.util.Arrays.fill(map, -1);
        int ne = 0;
        for (int e = 0; e < m; e++) if (pieceOfEdge[e] == q) map[e] = ne++;
        int nx = 0;
        for (int k = 0; k < n; k++) if (pieceOfCrossing[k] == q) nx++;
        int[][] y = new int[nx][4];
        int c = 0;
        for (int k = 0; k < n; k++) {
            if (pieceOfCrossing[k] != q) continue;
            for (int p = 0; p < 4; p++) y[c][p] = map[x[k][p]];
            c++;
        }
        int nc = 0;
        for (int i = 0; i < ncomp; i++) if (pieceOfEdge[lo[i]] == q) nc++;
        int[] l2 = new int[nc], h2 = new int[nc];
        nc = 0;
        for (int i = 0; i < ncomp; i++) {
            if (pieceOfEdge[lo[i]] != q) continue;
            l2[nc] = map[lo[i]];
            h2[nc] = map[hi[i]];
            nc++;
        }
        int b2 = base >= 0 && pieceOfEdge[base] == q ? map[base] : -1;
        return new PD(name + "~piece" + q, y, l2, h2, b2, b2);
    }

    /** the components (indices) that lie in piece q */
    public int[] componentsOfPiece(int q) {
        int nc = 0;
        for (int i = 0; i < ncomp; i++) if (pieceOfEdge[lo[i]] == q) nc++;
        int[] r = new int[nc];
        nc = 0;
        for (int i = 0; i < ncomp; i++) if (pieceOfEdge[lo[i]] == q) r[nc++] = i;
        return r;
    }

    /** text of the PD code alone (used as a key for pieces) */
    public String code() {
        StringBuilder sb = new StringBuilder("PD[");
        for (int k = 0; k < n; k++) {
            if (k > 0) sb.append(',');
            sb.append("X[").append(x[k][0]).append(',').append(x[k][1]).append(',').append(x[k][2]).append(',').append(x[k][3]).append(']');
        }
        sb.append("];C");
        for (int i = 0; i < ncomp; i++) sb.append('[').append(lo[i]).append('-').append(hi[i]).append(']');
        return sb.toString();
    }

    @Override public String toString() {
        StringBuilder sb = new StringBuilder(name).append(" = PD[");
        for (int k = 0; k < n; k++) {
            if (k > 0) sb.append(',');
            sb.append("X[").append(x[k][0]).append(',').append(x[k][1]).append(',').append(x[k][2]).append(',').append(x[k][3]).append(']');
        }
        sb.append(']');
        if (!isKnot() || base != 0) {
            sb.append(" ; COMPONENTS[");
            for (int i = 0; i < ncomp; i++) {
                if (i > 0) sb.append(',');
                sb.append('[');
                for (int e = lo[i]; e <= hi[i]; e++) { if (e > lo[i]) sb.append(','); sb.append(e); }
                sb.append(']');
            }
            sb.append("] ; BASE ").append(base);
        }
        return sb.toString();
    }
}
