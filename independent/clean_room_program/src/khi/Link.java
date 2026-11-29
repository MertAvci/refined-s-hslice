package khi;

import java.math.BigInteger;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.FutureTask;

/**
 * Stage 4: the computation for one oriented link diagram with a basepoint.
 *
 * Two routes. "cube": the explicit cube of the whole diagram, as in stage 3. "product": for a split diagram (a PD
 * code with several connected pieces) each piece is reduced on its own cube, the small complexes are tensored with
 * the signs of the union's cube complex, and the result is reduced again; see product(). The product route is the
 * one reported for split diagrams; the cube route is run as a reference where the diagram is small enough.
 */
final class Link {
    static final class Options {
        boolean checks = true;
        /** d^2 = 0 and congruence mod 2 on every full complex before it is simplified */
        boolean deep = false;
        /** check 1: repeat on the complexes without any cancellation, up to this number of crossings */
        int noCancelMax = 0;
        /** split diagrams with at most this many crossings are also computed on the explicit cube of the union */
        int cubeRefMax = 13;
        /** ... and larger ones too if the union's cube has at most this many unreduced generators (0: never) */
        long cubeRefGens = 0;
        /** test hooks: reversed crossing arrows, forced BigInteger arithmetic */
        long arrowMask = 0;
        long limit = Long.MAX_VALUE >> 1;
    }

    /** the numbers of one based diagram, from one small triple */
    static final class Eval {
        Tri.Out x, y;
        Integer sc, scp, rz, sZ;
        /** type X and type Y give the same sc, scp, rz */
        boolean xy = true;
        /** every placement of the pieces without basepoint gives the same sc, scp, rz */
        boolean placements = true;
        int nPlacements = 0;

        String values() {
            return "sc=" + sc + " scp=" + scp + " rz=" + rz;
        }
    }

    /** everything computed by one route */
    static final class Vals {
        Homology khR, okhR, khU, okhU;
        Eval d, m;
        boolean xyHomology = true;

        boolean sameAs(Vals o) {
            return Knot.sameHomology(khR, o.khR) && Knot.sameHomology(okhR, o.okhR) && Knot.sameHomology(khU, o.khU) && Knot.sameHomology(okhU, o.okhU)
                    && eq(d.sc, o.d.sc) && eq(d.scp, o.d.scp) && eq(d.rz, o.d.rz) && eq(m.sc, o.m.sc) && eq(m.scp, o.m.scp) && eq(m.rz, o.m.rz);
        }

        String numbers() {
            return d.values() + " mirror: " + m.values();
        }
    }

    static final class Res {
        String name;
        int crossings, components, base, pieces;
        String route;
        Vals v;
        Boolean cubeAgree;
        final ArrayList<String> warnings = new ArrayList<>();
        /** findings that are reported and never enforced */
        final ArrayList<String> reports = new ArrayList<>();
        final StringBuilder info = new StringBuilder();
        long millis;
        String error = null;

        String toJson() {
            StringBuilder sb = new StringBuilder();
            sb.append("{\"name\":\"").append(name).append('"');
            if (error != null) return sb.append(",\"error\":\"").append(error.replace('\\', '/').replace('"', '\'')).append("\"}").toString();
            sb.append(",\"crossings\":").append(crossings).append(",\"components\":").append(components).append(",\"base\":").append(base);
            if (v != null) {
                hom(sb, "okh_reduced", v.okhR);
                hom(sb, "okh_unreduced", v.okhU);
                hom(sb, "kh_reduced", v.khR);
                hom(sb, "kh_unreduced", v.khU);
                num(sb, "sc", v.d.sc); num(sb, "scp", v.d.scp); num(sb, "rz", v.d.rz);
                num(sb, "sc_mirror", v.m.sc); num(sb, "scp_mirror", v.m.scp); num(sb, "rz_mirror", v.m.rz);
                sb.append(",\"xy_agree\":").append(v.xyHomology && v.d.xy && v.m.xy);
            }
            sb.append(",\"route\":\"").append(route).append('"');
            if (v != null && pieces > 1) sb.append(",\"placements_agree\":").append(v.d.placements && v.m.placements);
            if (cubeAgree != null) sb.append(",\"cube_agree\":").append(cubeAgree);
            if (!warnings.isEmpty()) sb.append(",\"warnings\":").append(warnings.size());
            return sb.append('}').toString();
        }

        private static void hom(StringBuilder sb, String key, Homology h) {
            if (h != null) sb.append(",\"").append(key).append("\":").append(h.freeJson()).append(",\"").append(key).append("_torsion\":").append(h.torsionJson());
        }

        private static void num(StringBuilder sb, String key, Integer x) {
            if (x != null) sb.append(",\"").append(key).append("\":").append(x);
        }

        /** everything that must not depend on the diagram of the based link, as one string (for invariance tests) */
        String invariants() {
            if (v == null) return "error: " + error;
            return v.khR.freeJson() + v.khR.torsionJson() + v.okhR.freeJson() + v.okhR.torsionJson() + v.khU.freeJson() + v.khU.torsionJson()
                    + v.okhU.freeJson() + v.okhU.torsionJson() + " " + v.numbers();
        }
    }

    private Link() { }

    static boolean eq(Integer a, Integer b) {
        return a != null && a.equals(b);
    }

    private static boolean[] arrows(PD pd, Options opt) {
        boolean[] rev = new boolean[pd.n];
        for (int i = 0; i < pd.n; i++) rev[i] = (opt.arrowMask >> i & 1) != 0;
        return rev;
    }

    /** number of unreduced generators of the cube */
    static long generators(Cube cube) {
        long g = 0;
        for (int v = 0; v < cube.nv; v++) g += 1L << cube.nc[v];
        return g;
    }

    // ---------------------------------------------------------------- one family on one cube

    /** a small complex with the messages produced while it was built (it may be shared between input lines) */
    static final class Built {
        Small sm;
        final ArrayList<String> warnings = new ArrayList<>();
        final StringBuilder info = new StringBuilder();
    }

    /**
     * The family {Bar-Natan at h = 1, odd type X, odd type Y} on the cube, of the given kind (Gens.UNREDUCED or
     * Gens.SUB with the basepoint of the diagram), with all canonical generators tracked (tag: the set E of reversed
     * components as a number), reduced in lockstep unless reduce is false.
     */
    static Built family(Cube cube, int mode, Options opt, String label, boolean reduce, boolean track) {
        Built b = new Built();
        PD pd = cube.pd;
        Gens g = new Gens(cube, mode, mode == Gens.UNREDUCED ? -1 : pd.base);
        Fam f = new Fam(3, g.t, g.q);
        f.limit = opt.limit;
        EvenDiff.build(f, 0, g, 1, 0);
        OddDiff od = new OddDiff(cube, arrows(pd, opt));
        od.build(f, 1, g, od.edgeAssignment(false));
        od.build(f, 2, g, od.edgeAssignment(true));
        f.normalize();
        if (opt.deep) {
            String e = f.checkD2();
            if (e != null) b.warnings.add(label + ": " + e);
            e = f.checkCongruent();
            if (e != null) b.warnings.add(label + ": " + e);
        }
        if (track)
            for (Canon.Chain c : Canon.all(g)) {
                if (opt.checks && !Knot.isZero(f.applyD(0, c.vec))) b.warnings.add(label + ": the canonical chain of E=" + c.emask + " is not a cycle");
                f.track(0, c.vec, Integer.toString(c.emask), c.t);
            }
        if (reduce) f.reduce();
        Small sm = f.small();
        sm.hv = new int[sm.n];
        sm.cc = new int[sm.n];
        sm.ws = new int[sm.n];
        for (int k = 0; k < sm.n; k++) {
            int go = sm.orig[k], v = g.vertexOf(go);
            sm.hv[k] = Integer.bitCount(v);
            sm.cc[k] = cube.nc[v];
            sm.ws[k] = Integer.bitCount(g.set(v, go - g.base[v]));
        }
        sm.c0 = cube.nc[0];
        b.info.append(' ').append(label).append(':').append(g.N).append("->").append(sm.n).append(" max|e|=").append(f.maxAbs);
        if (f.bigCount != 0 || !f.big[0].isEmpty()) b.info.append(" big=").append(f.bigCount);
        checkSmall(sm, b, label);
        b.sm = sm;
        return b;
    }

    private static void checkSmall(Small sm, Built b, String label) {
        for (int m = 1; m < sm.M; m++) {
            if (!sm.congruentMod2(0, m)) b.warnings.add(label + ": the small complexes 0 and " + m + " do not agree mod 2");
            if (!sm.isGraded(m)) b.warnings.add(label + ": the small odd complex " + m + " is not graded");
        }
    }

    /** families of pieces, shared between the input lines that contain the same piece */
    static final class PieceCache {
        private final ConcurrentHashMap<String, FutureTask<Built>> map = new ConcurrentHashMap<>();

        Built get(PD piece, int mode, Options opt) {
            String key = mode + "|" + (mode == Gens.UNREDUCED ? "" : Integer.toString(piece.base)) + "|" + piece.code() + "|" + opt.arrowMask + "|" + opt.limit + "|" + opt.deep;
            FutureTask<Built> ft = map.get(key);
            if (ft == null) {
                FutureTask<Built> nw = new FutureTask<>(() -> family(new Cube(piece), mode, opt, (mode == Gens.UNREDUCED ? "U(" : "R(") + piece.name + ")", true, true));
                ft = map.putIfAbsent(key, nw);
                if (ft == null) { ft = nw; nw.run(); }
            }
            try {
                return ft.get();
            } catch (java.util.concurrent.ExecutionException e) {
                Throwable c = e.getCause();
                if (c instanceof RuntimeException) throw (RuntimeException) c;
                if (c instanceof Error) throw (Error) c;
                throw new IllegalStateException(c);
            } catch (InterruptedException e) {
                Thread.currentThread().interrupt();
                throw new IllegalStateException(e);
            }
        }
    }

    // ---------------------------------------------------------------- the product of two small families

    /**
     * The complexes of the disjoint union P1 u P2 from small complexes A of P1 and B of P2 (members: Bar-Natan,
     * odd type X, odd type Y; B unreduced). Number the crossings and edges of P1 before those of P2. Then on the cube
     * of the union, writing a (x) g for the generator made of a generator a of P1 and g of P2:
     *   even:  d(a (x) g) = d1(a) (x) g + (-1)^|v1| a (x) d2(g);
     *   odd:   d(a (x) g) = d1(a) (x) g + (-1)^|v1| a (x) d2_merge(g) + (-1)^(m(v1) + |S1|) a (x) d2_split(g),
     * for the edge assignment eps(v, i) = eps1(v1, i) on P1 and eps(v, j) = eps2(v2, j) (-1)^|v1| (j a merge),
     * eps2(v2, j) (-1)^m(v1) (j a split) on P2, which is of type X (Y) if eps1 and eps2 are; here |v1| is the number of
     * 1-entries, m(v1) = (|v1| - c(v1) + c(0)) / 2 the number of merges on a path from 0 to v1, |S1| the length of the
     * wedge word of a, and the sign (-1)^|S1| comes from moving the new circle of a split of P2 past the circles of P1.
     * Cancelling a pivot of P1 in every slice (x) g, or a pivot of P2 in every slice a (x), is Gaussian elimination on
     * the union's complexes and gives the same formula for the small complexes, an arrow g -> g' of P2 carrying the
     * sign (-1)^|v1| theta(a)^(|S2(g')| - |S2(g)|) with theta = 1 (even) and theta(a) = (-1)^(|v1| + m(v1) + |S1|) (odd).
     * Tracked chains are multiplied: the canonical generators of the union are the products of those of the pieces.
     *
     * @param tagA  for each component of A's piece its number in the union (null: the tags of A are already global)
     * @param chains  also form the products of the tracked chains (of every degree: a further factor may bring the
     *                degree back to 0)
     */
    static Fam product(Small A, Small B, int[] tagA, int[] tagB, boolean chains, long limit) {
        if (A.M != 3 || B.M != 3) throw new IllegalArgumentException("product of families with 3 members");
        if (A.hv == null || B.hv == null) throw new IllegalArgumentException("product needs labelled generators");
        long nn = (long) A.n * B.n;
        if (nn > Integer.MAX_VALUE) throw new IllegalArgumentException("product too large");
        int na = A.n, nb = B.n, N = (int) nn;
        int[] t = new int[N], q = new int[N];
        for (int i = 0; i < na; i++)
            for (int j = 0; j < nb; j++) {
                t[i * nb + j] = A.t[i] + B.t[j];
                q[i * nb + j] = A.q[i] + B.q[j];
            }
        Fam f = new Fam(3, t, q);
        f.limit = limit;
        int[] sgn = new int[na], theta = new int[na];
        for (int i = 0; i < na; i++) {
            int twoM = A.hv[i] - A.cc[i] + A.c0;
            if ((twoM & 1) != 0) throw new IllegalStateException("the number of merges is not an integer");
            sgn[i] = (A.hv[i] & 1) == 0 ? 1 : -1;
            theta[i] = ((A.hv[i] + twoM / 2 + A.ws[i]) & 1) == 0 ? 1 : -1;
        }
        for (int m = 0; m < 3; m++) {
            for (int e = 0; e < A.ent[m].size(); e++) {
                int[] ft = A.ent[m].get(e);
                long val = A.val[m].get(e).longValueExact();
                for (int j = 0; j < nb; j++) f.add(m, ft[0] * nb + j, ft[1] * nb + j, val);
            }
            for (int e = 0; e < B.ent[m].size(); e++) {
                int[] ft = B.ent[m].get(e);
                long val = B.val[m].get(e).longValueExact();
                boolean oddShift = ((B.ws[ft[1]] - B.ws[ft[0]]) & 1) != 0;
                for (int i = 0; i < na; i++) {
                    int s = sgn[i];
                    if (m != 0 && oddShift) s *= theta[i];
                    f.add(m, i * nb + ft[0], i * nb + ft[1], s * val);
                }
            }
        }
        f.normalize();
        if (chains)
            for (int ca = 0; ca < A.chains.size(); ca++)
                for (int cb = 0; cb < B.chains.size(); cb++) {
                    if (A.chainT.get(ca) == null || B.chainT.get(cb) == null) continue;
                    HashMap<Integer, BigInteger> vec = new HashMap<>();
                    for (java.util.Map.Entry<Integer, BigInteger> x : A.chains.get(ca).entrySet())
                        for (java.util.Map.Entry<Integer, BigInteger> y : B.chains.get(cb).entrySet()) {
                            BigInteger c = x.getValue().multiply(y.getValue());
                            if (c.signum() != 0) vec.put(x.getKey() * nb + y.getKey(), c);
                        }
                    int em = globalMask(Integer.parseInt(A.chainTag.get(ca)), tagA) | globalMask(Integer.parseInt(B.chainTag.get(cb)), tagB);
                    f.track(0, vec, Integer.toString(em), A.chainT.get(ca) + B.chainT.get(cb));
                }
        return f;
    }

    private static int globalMask(int local, int[] map) {
        if (map == null) return local;
        int r = 0;
        for (int i = 0; i < map.length; i++) if ((local >> i & 1) != 0) r |= 1 << map[i];
        return r;
    }

    /** the small complex of a product family, with the labels of its generators */
    private static Small finish(Fam f, Small A, Small B, boolean reduce) {
        if (reduce) f.reduce();
        Small sm = f.small();
        int nb = B.n;
        sm.hv = new int[sm.n];
        sm.cc = new int[sm.n];
        sm.ws = new int[sm.n];
        for (int k = 0; k < sm.n; k++) {
            int i = sm.orig[k] / nb, j = sm.orig[k] % nb;
            sm.hv[k] = A.hv[i] + B.hv[j];
            sm.cc[k] = A.cc[i] + B.cc[j];
            sm.ws[k] = A.ws[i] + B.ws[j];
        }
        sm.c0 = A.c0 + B.c0;
        return sm;
    }

    // ---------------------------------------------------------------- the numbers of one small triple

    /**
     * Definitions A and B+ for the tracked tau of the given orientation, for both odd types, and for the other
     * placements of the pieces without basepoint (they are the canonical generators whose set E consists of whole
     * pieces).
     */
    static Eval evaluate(Small sm, PD pd, ArrayList<String> warnings, String label, boolean withY, boolean withPlacements) {
        Eval ev = new Eval();
        int full = (1 << pd.ncomp) - 1;
        HashMap<Integer, BigInteger> tau = null;
        ArrayList<HashMap<Integer, BigInteger>> others = new ArrayList<>();
        for (int i = 0; i < sm.chains.size(); i++) {
            if (sm.chainT.get(i) == null || sm.chainT.get(i) != 0) continue;
            int em = Integer.parseInt(sm.chainTag.get(i));
            if (em == 0 || em == full) {
                if (tau != null) warnings.add(label + ": two canonical generators of the given orientation in the reduced complex");
                tau = sm.chains.get(i);
            } else if (Canon.isPlacement(pd, em)) others.add(sm.chains.get(i));
        }
        if (tau == null) { warnings.add(label + ": no tracked tau"); ev.x = new Tri.Out(); return ev; }
        ev.x = Tri.run(sm, 0, 1, tau, sm.chainsOfDegree(0));
        for (String p : ev.x.problems) warnings.add(label + ": " + p);
        ev.sc = ev.x.sc; ev.scp = ev.x.scp; ev.rz = ev.x.rz; ev.sZ = ev.x.sZ;
        if (withY) {
            ev.y = Tri.run(sm, 0, 2, tau, null);
            for (String p : ev.y.problems) warnings.add(label + " (type Y): " + p);
            ev.xy = eq(ev.y.sc, ev.sc) && eq(ev.y.scp, ev.scp) && eq(ev.y.rz, ev.rz);
        }
        if (withPlacements) {
            int expect = (1 << (pd.npieces - 1)) - 1;
            if (others.size() != expect) warnings.add(label + ": " + others.size() + " other placements tracked, expected " + expect);
            ev.nPlacements = others.size();
            for (HashMap<Integer, BigInteger> o : others) {
                Tri.Out p = Tri.run(sm, 0, 1, o, null);
                for (String s : p.problems) warnings.add(label + " (other placement): " + s);
                if (!eq(p.sc, ev.sc) || !eq(p.scp, ev.scp) || !eq(p.rz, ev.rz)) ev.placements = false;
            }
        }
        return ev;
    }

    // ---------------------------------------------------------------- the two routes

    private static void take(Res res, Built b) {
        res.warnings.addAll(b.warnings);
        res.info.append(b.info);
    }

    /** the explicit cube of the whole diagram */
    static Vals cubeRoute(PD pd, Options opt, Res res, String label) {
        Vals v = new Vals();
        Cube cube = new Cube(pd);
        Built u = family(cube, Gens.UNREDUCED, opt, label + "unred", true, false);
        take(res, u);
        v.khU = Homology.compute(u.sm, 0);
        v.okhU = Homology.compute(u.sm, 1);
        if (!Knot.sameHomology(v.okhU, Homology.compute(u.sm, 2))) v.xyHomology = false;
        u = null;
        Built r = family(cube, Gens.SUB, opt, label + "red", true, true);
        take(res, r);
        v.khR = Homology.compute(r.sm, 0);
        v.okhR = Homology.compute(r.sm, 1);
        if (!Knot.sameHomology(v.okhR, Homology.compute(r.sm, 2))) v.xyHomology = false;
        v.d = evaluate(r.sm, pd, res.warnings, label + "D", true, pd.npieces > 1);
        PD pm = pd.mirror();
        Cube cm = new Cube(pm);
        Built m = family(cm, Gens.SUB, opt, label + "mir", true, true);
        take(res, m);
        v.m = evaluate(m.sm, pm, res.warnings, label + "mirror", true, pd.npieces > 1);
        if (opt.checks) {
            if (!Knot.dualHomology(v.khR, Homology.compute(m.sm, 0))) res.warnings.add(label + "reduced homology of the mirror is not dual to that of D");
            if (!Knot.dualHomology(v.okhR, Homology.compute(m.sm, 1))) res.warnings.add(label + "reduced odd homology of the mirror is not dual to that of D");
        }
        if (pd.n <= opt.noCancelMax) {
            // check 1: the same procedure on the complexes without any cancellation
            Built raw = family(cube, Gens.SUB, opt, label + "raw", false, true);
            take(res, raw);
            Eval e = evaluate(raw.sm, pd, res.warnings, label + "D without cancellation", false, false);
            if (!eq(e.sc, v.d.sc) || !eq(e.scp, v.d.scp) || !eq(e.rz, v.d.rz) || !eq(e.sZ, v.d.sZ))
                res.warnings.add(label + "D without cancellation: " + e.values() + ", but with the engine " + v.d.values());
            raw = family(cm, Gens.SUB, opt, label + "rawmir", false, true);
            take(res, raw);
            e = evaluate(raw.sm, pm, res.warnings, label + "mirror without cancellation", false, false);
            if (!eq(e.sc, v.m.sc) || !eq(e.scp, v.m.scp) || !eq(e.rz, v.m.rz) || !eq(e.sZ, v.m.sZ))
                res.warnings.add(label + "mirror without cancellation: " + e.values() + ", but with the engine " + v.m.values());
        }
        return v;
    }

    /** the pieces of a split diagram, the one with the basepoint first */
    private static int[] pieceOrder(PD pd) {
        int[] order = new int[pd.npieces];
        int q0 = pd.pieceOfEdge[pd.base], c = 0;
        order[c++] = q0;
        for (int q = 0; q < pd.npieces; q++) if (q != q0) order[c++] = q;
        return order;
    }

    /** the product of the families of the pieces: the first reduced at the basepoint (or unreduced), the others unreduced */
    private static Small productOfPieces(PD pd, int firstMode, Options opt, PieceCache cache, Res res, String label, boolean chains) {
        int[] order = pieceOrder(pd);
        Built first = cache.get(pd.piece(order[0]), firstMode, opt);
        take(res, first);
        Small acc = first.sm;
        int[] tagAcc = pd.componentsOfPiece(order[0]);
        for (int i = 1; i < order.length; i++) {
            Built b = cache.get(pd.piece(order[i]), Gens.UNREDUCED, opt);
            take(res, b);
            Fam f = product(acc, b.sm, tagAcc, pd.componentsOfPiece(order[i]), chains, opt.limit);
            if (opt.deep) {
                String e = f.checkD2();
                if (e != null) res.warnings.add(label + ": product: " + e);
                e = f.checkCongruent();
                if (e != null) res.warnings.add(label + ": product: " + e);
            }
            int before = f.N;
            Small sm = finish(f, acc, b.sm, true);
            res.info.append(' ').append(label).append(" product:").append(before).append("->").append(sm.n).append(" max|e|=").append(f.maxAbs);
            Built chk = new Built();
            checkSmall(sm, chk, label + " product");
            res.warnings.addAll(chk.warnings);
            acc = sm;
            tagAcc = null;
        }
        return acc;
    }

    /** split diagrams: each piece on its own cube, then the product */
    static Vals productRoute(PD pd, Options opt, PieceCache cache, Res res) {
        Vals v = new Vals();
        Small u = productOfPieces(pd, Gens.UNREDUCED, opt, cache, res, "unred", false);
        v.khU = Homology.compute(u, 0);
        v.okhU = Homology.compute(u, 1);
        if (!Knot.sameHomology(v.okhU, Homology.compute(u, 2))) v.xyHomology = false;
        Small r = productOfPieces(pd, Gens.SUB, opt, cache, res, "red", true);
        v.khR = Homology.compute(r, 0);
        v.okhR = Homology.compute(r, 1);
        if (!Knot.sameHomology(v.okhR, Homology.compute(r, 2))) v.xyHomology = false;
        v.d = evaluate(r, pd, res.warnings, "D", true, true);
        PD pm = pd.mirror();
        Small m = productOfPieces(pm, Gens.SUB, opt, cache, res, "mir", true);
        v.m = evaluate(m, pm, res.warnings, "mirror", true, true);
        if (opt.checks) {
            if (!Knot.dualHomology(v.khR, Homology.compute(m, 0))) res.warnings.add("reduced homology of the mirror is not dual to that of D");
            if (!Knot.dualHomology(v.okhR, Homology.compute(m, 1))) res.warnings.add("reduced odd homology of the mirror is not dual to that of D");
        }
        return v;
    }

    static Res compute(PD pd, Options opt, PieceCache cache) {
        long t0 = System.nanoTime();
        Res res = new Res();
        res.name = pd.name;
        res.crossings = pd.n;
        res.components = pd.ncomp;
        res.base = pd.inputBase;
        res.pieces = pd.npieces;
        if (pd.base < 0) throw new IllegalArgumentException(pd.name + ": no basepoint");
        if (pd.npieces == 1) {
            res.route = "cube";
            res.v = cubeRoute(pd, opt, res, "");
        } else {
            res.route = "product";
            res.v = productRoute(pd, opt, cache, res);
            boolean ref = pd.n <= opt.cubeRefMax;
            if (!ref && opt.cubeRefGens > 0 && pd.n <= 22) ref = generators(new Cube(pd)) <= opt.cubeRefGens;
            if (ref) {
                Res side = new Res();
                Vals c = cubeRoute(pd, opt, side, "cube ");
                for (String w : side.warnings) res.warnings.add(w);
                res.info.append(side.info);
                res.cubeAgree = res.v.sameAs(c) && c.d.placements == res.v.d.placements && c.m.placements == res.v.m.placements;
                if (!res.cubeAgree) res.reports.add("the explicit cube disagrees with the product route: cube " + c.numbers() + "; product " + res.v.numbers()
                        + "; homologies equal: " + (Knot.sameHomology(c.khR, res.v.khR) && Knot.sameHomology(c.okhR, res.v.okhR) && Knot.sameHomology(c.khU, res.v.khU) && Knot.sameHomology(c.okhU, res.v.okhU)));
            }
        }
        Vals v = res.v;
        res.info.append(" rank H^0: ").append(v.d.x.rank).append('/').append(v.m.x.rank).append(" s_Z: ").append(v.d.sZ).append('/').append(v.m.sZ);
        if (!(v.xyHomology && v.d.xy && v.m.xy))
            res.reports.add("type X and type Y differ: X " + v.numbers() + "; Y sc=" + (v.d.y == null ? null : v.d.y.sc) + " scp=" + (v.d.y == null ? null : v.d.y.scp)
                    + " mirror sc=" + (v.m.y == null ? null : v.m.y.sc) + " scp=" + (v.m.y == null ? null : v.m.y.scp) + "; odd homologies equal: " + v.xyHomology);
        if (pd.npieces > 1 && !(v.d.placements && v.m.placements)) res.reports.add("the placements of the pieces give different numbers");
        // parity: all numbers are congruent to |L| + 1 mod 2
        int eps = (pd.ncomp + 1) & 1;
        for (Integer x : new Integer[] {v.d.sc, v.d.scp, v.d.rz, v.m.sc, v.m.scp, v.m.rz})
            if (x != null && (x & 1) != eps) { res.warnings.add("a value has the wrong parity: " + v.numbers()); break; }
        // reported, never enforced (they need the duality between the triples of D and of its mirror):
        // scp(D) <= -sc(mirror), rz(D) <= -s_Z(mirror), and the same with D and the mirror exchanged
        relation(res, "scp(D)", v.d.scp, "-sc(mirror)", v.m.sc);
        relation(res, "rz(D)", v.d.rz, "-s_Z(mirror)", v.m.sZ);
        relation(res, "scp(mirror)", v.m.scp, "-sc(D)", v.d.sc);
        relation(res, "rz(mirror)", v.m.rz, "-s_Z(D)", v.d.sZ);
        res.millis = (System.nanoTime() - t0) / 1_000_000;
        return res;
    }

    private static void relation(Res res, String a, Integer x, String b, Integer y) {
        if (x == null || y == null) return;
        if (x > -y) res.reports.add(a + " = " + x + " exceeds " + b + " = " + (-y));
    }
}
