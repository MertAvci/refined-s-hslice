package khi;

import java.math.BigInteger;
import java.util.ArrayList;
import java.util.HashMap;

/** The computation for one knot diagram. */
final class Knot {
    static final class Options {
        int stages = 3;
        /** internal assertions that cost little; violations are reported as warnings */
        boolean checks = true;
        /** expensive self-checks: d^2 = 0 and congruence mod 2 on the full complexes */
        boolean deep = false;
        /** also compute r_c, s_c, r_o, s_o from the unreduced complexes (check of [DLS] Thm 6.3) */
        boolean unreduced = false;
        /** apply the stage-3 procedure also to the complexes before any cancellation, up to this number of crossings */
        int noCancelMax = 0;
        /** use the reduced complexes of stage 3 (quotients by X_p) instead of those of the stage-4 brief (subcomplexes) */
        boolean quotient = false;
        /** bit i set: the arrow at crossing i is reversed */
        long arrowMask = 0;
        /** test hook: entries above this size are kept as BigIntegers */
        long limit = Long.MAX_VALUE >> 1;
    }

    static final class Res {
        String name;
        int crossings;
        int[] s = null;              // over Q, F2, F3
        Homology khU, khR, okhR;
        Integer scK, scM, sZK, sZM, soK, soM;
        /** stage 4: s~c+ and rz of Definition B+ */
        Integer scpK, rzK, scpM, rzM;
        Tri.Out triK, triM;
        /** comparisons that are reported and never enforced (stage 4) */
        final ArrayList<String> reports = new ArrayList<>();
        Leo.Out leoK, leoKY, leoM, leoMY, leoDual, leoU;
        final ArrayList<String> warnings = new ArrayList<>();
        final StringBuilder info = new StringBuilder();
        long millis;
        /** number of triples (K, mirror) whose subspaces W_q differ between the type X and the type Y odd complex */
        int wDiffer = 0;
        /** number of triples (K, mirror) for which the even complex in place of the odd one gives other subspaces W_q / other values */
        int oddMattersW = 0, oddMattersValue = 0;
        /** set if the computation of this knot failed with an exception */
        String error = null;

        String toJson() {
            StringBuilder sb = new StringBuilder();
            sb.append("{\"knot\":\"").append(name).append("\",\"crossings\":").append(crossings);
            if (error != null) return sb.append(",\"error\":\"").append(error.replace('\\', '/').replace('"', '\'')).append("\"}").toString();
            if (s != null) sb.append(",\"s\":{\"0\":").append(s[0]).append(",\"2\":").append(s[1]).append(",\"3\":").append(s[2]).append('}');
            if (khU != null) sb.append(",\"kh_unreduced\":").append(khU.freeJson()).append(",\"kh_unreduced_torsion\":").append(khU.torsionJson());
            if (khR != null) sb.append(",\"kh_reduced\":").append(khR.freeJson()).append(",\"kh_reduced_torsion\":").append(khR.torsionJson());
            if (okhR != null) sb.append(",\"okh_reduced\":").append(okhR.freeJson()).append(",\"okh_reduced_torsion\":").append(okhR.torsionJson());
            if (scK != null) sb.append(",\"sc_K\":").append(scK);
            if (scM != null) sb.append(",\"sc_mirror\":").append(scM);
            if (sZK != null) sb.append(",\"sZ_K\":").append(sZK);
            if (sZM != null) sb.append(",\"sZ_mirror\":").append(sZM);
            if (soK != null) sb.append(",\"so_K\":").append(soK);
            if (soM != null) sb.append(",\"so_mirror\":").append(soM);
            if (scpK != null) sb.append(",\"scp_K\":").append(scpK);
            if (rzK != null) sb.append(",\"rz_K\":").append(rzK);
            if (scpM != null) sb.append(",\"scp_mirror\":").append(scpM);
            if (rzM != null) sb.append(",\"rz_mirror\":").append(rzM);
            sb.append(",\"route\":\"cube\"");
            if (!warnings.isEmpty()) sb.append(",\"warnings\":").append(warnings.size());
            return sb.append('}').toString();
        }

        /** everything that must not depend on the diagram, as one string (for invariance tests) */
        String invariants() {
            return toJson().replaceFirst("\\{\"knot\":\"[^\"]*\",\"crossings\":\\d+,?", "{");
        }
    }

    private Knot() { }

    private static Integer sUnreduced(int[] surv, String what, Res res) {
        if (surv.length != 2 || surv[1] - surv[0] != 2) {
            res.warnings.add(what + ": unexpected filtration degrees of H^0: " + java.util.Arrays.toString(surv));
            return null;
        }
        return surv[0] + 1;
    }

    private static Integer sReduced(int[] surv, String what, Res res) {
        if (surv.length != 1) {
            res.warnings.add(what + ": unexpected filtration degrees of H^0: " + java.util.Arrays.toString(surv));
            return null;
        }
        return surv[0];
    }

    /** s of an unreduced complex from the dimensions of the images of H^0(F_q), level by level; null if they look wrong */
    private static Integer sFromLevels(int[][] dims) {
        Integer smax = null, smin = null;
        int prev = 0;
        for (int[] d : dims) {
            if (d[1] < prev || d[1] > 2) return null;
            if (d[1] >= 1 && smax == null) smax = d[0];
            if (d[1] == 2 && smin == null) smin = d[0];
            prev = d[1];
        }
        if (smax == null || smin == null || smax - smin != 2) return null;
        return smin + 1;
    }

    /** cross-checks of an unreduced filtered complex over one field: s by ranks level by level; canonical cycles span H^0 */
    private static void checkUnreduced(Res res, String label, Small sm, long p, Integer s) {
        if (sm.gens(0).length > 150) { res.info.append(' ').append(label).append(":rank-check-skipped"); return; }
        Integer byRanks = sFromLevels(SInv.levelDims(sm, 0, p));
        if (s == null || !s.equals(byRanks)) res.warnings.add(label + ": s by ranks level by level is " + byRanks + ", by the filtered basis " + s);
        if (!sm.chains.isEmpty()) {
            int d = SInv.spanDim(sm, 0, sm.chains, p);
            if (d != 2) res.warnings.add(label + ": the canonical cycles span a subspace of dimension " + d + " of H^0");
        }
    }

    static boolean isZero(HashMap<Integer, BigInteger> v) {
        for (BigInteger x : v.values()) if (x.signum() != 0) return false;
        return true;
    }

    static boolean sameHomology(Homology a, Homology b) {
        return a.freeJson().equals(b.freeJson()) && a.torsionJson().equals(b.torsionJson());
    }

    /** the homology of the mirror image predicted by duality: ranks at (-t, -q), torsion at (1 - t, -q) */
    static boolean dualHomology(Homology a, Homology b) {
        java.util.TreeSet<String> x = new java.util.TreeSet<>(), y = new java.util.TreeSet<>();
        for (int[] f : a.free) x.add("f" + (-f[0]) + "," + (-f[1]) + "," + f[2]);
        for (long[] f : a.torsion) x.add("t" + (1 - f[0]) + "," + (-f[1]) + "," + f[2] + "," + f[3]);
        for (int[] f : b.free) y.add("f" + f[0] + "," + f[1] + "," + f[2]);
        for (long[] f : b.torsion) y.add("t" + f[0] + "," + f[1] + "," + f[2] + "," + f[3]);
        return x.equals(y);
    }

    static boolean isAlternatingName(String name) {
        return name.matches("K\\d+a\\d+.*");
    }

    private static boolean[] arrows(PD pd, Options opt) {
        boolean[] rev = new boolean[pd.n];
        for (int i = 0; i < pd.n; i++) rev[i] = (opt.arrowMask >> i & 1) != 0;
        return rev;
    }

    private static void addProblems(Res res, String label, Leo.Out o) {
        for (String p : o.problems) res.warnings.add(label + ": " + p);
    }

    /** the reduced family {Bar-Natan, odd type X, odd type Y} of a diagram, reduced in lockstep */
    private static Small reducedFamily(Cube cube, Options opt, Res res, String label, int M, boolean reduce) {
        PD pd = cube.pd;
        Gens gr = new Gens(cube, opt.quotient ? Gens.QUOTIENT : Gens.SUB, pd.base);
        Fam f = new Fam(M, gr.t, gr.q);
        f.limit = opt.limit;
        EvenDiff.build(f, 0, gr, 1, 0);
        if (M > 1) {
            OddDiff od = new OddDiff(cube, arrows(pd, opt));
            od.build(f, 1, gr, od.edgeAssignment(false));
            if (M > 2) od.build(f, 2, gr, od.edgeAssignment(true));
            res.info.append(' ').append(label).append(" faces A/C/X/Y:").append(od.count[0]).append('/').append(od.count[1]).append('/').append(od.count[2]).append('/').append(od.count[3]);
        }
        f.normalize();
        if (opt.deep) {
            String e = f.checkD2();
            if (e != null) res.warnings.add(label + ": " + e);
            e = f.checkCongruent();
            if (e != null) res.warnings.add(label + ": " + e);
        }
        ArrayList<Canon.Chain> cyc = Canon.all(gr);
        if (cyc.size() != 1) res.warnings.add(label + ": expected one canonical cycle, found " + cyc.size());
        for (Canon.Chain c : cyc) {
            if (opt.checks && !isZero(f.applyD(0, c.vec))) res.warnings.add(label + ": canonical chain is not a cycle");
            f.track(0, c.vec, Canon.isGivenOrientation(pd, c.emask) ? "tau" : "canon", c.t);
        }
        if (reduce) f.reduce();
        Small sm = f.small();
        res.info.append(' ').append(label).append('(').append(M).append("):").append(gr.N).append("->").append(sm.n).append(" max|e|=").append(f.maxAbs);
        if (f.bigCount != 0 || !f.big[0].isEmpty()) res.info.append(" big=").append(f.bigCount);
        for (int m = 1; m < M; m++) {
            if (!sm.congruentMod2(0, m)) res.warnings.add(label + ": the small complexes 0 and " + m + " do not agree mod 2");
            if (!sm.isGraded(m)) res.warnings.add(label + ": the small odd complex " + m + " is not graded");
        }
        return sm;
    }

    static Res compute(PD pd, Options opt) {
        return compute(new Cube(pd), opt);
    }

    static Res compute(Cube cube, Options opt) {
        long t0 = System.nanoTime();
        PD pd = cube.pd;
        Res res = new Res();
        res.name = pd.name;
        res.crossings = pd.n;

        // ---- unreduced Bar-Natan complex (h = 1): unreduced homology, s over F2 (and Q, F3 as a cross-check).
        //      With the option "unreduced" the unreduced odd complex is reduced in lockstep with it.
        Gens gu = new Gens(cube, Gens.UNREDUCED, -1);
        Small sBN;
        boolean withOddU = opt.unreduced && opt.stages >= 3;
        {
            Fam f = new Fam(withOddU ? 2 : 1, gu.t, gu.q);
            f.limit = opt.limit;
            EvenDiff.build(f, 0, gu, 1, 0);
            if (withOddU) {
                OddDiff od = new OddDiff(cube, arrows(pd, opt));
                od.build(f, 1, gu, od.edgeAssignment(false));
            }
            f.normalize();
            if (opt.deep) {
                String e = f.checkD2();
                if (e != null) res.warnings.add("unreduced Bar-Natan: " + e);
                e = f.checkCongruent();
                if (e != null) res.warnings.add("unreduced complexes: " + e);
            }
            for (Canon.Chain c : Canon.all(gu)) {
                if (opt.checks && !isZero(f.applyD(0, c.vec))) res.warnings.add("unreduced Bar-Natan: canonical chain is not a cycle");
                f.track(0, c.vec, "canon", c.t);
            }
            f.reduce();
            sBN = f.small();
            res.info.append(" uBN:").append(gu.N).append("->").append(sBN.n).append(" max|e|=").append(f.maxAbs);
            if (withOddU && (!sBN.congruentMod2(0, 1) || !sBN.isGraded(1))) res.warnings.add("the unreduced small complexes do not agree mod 2, or the odd one is not graded");
        }
        res.khU = Homology.compute(sBN, 0);
        Integer s2 = sUnreduced(SInv.survivors(sBN, 0, 2), "unreduced Bar-Natan over F2", res);
        Integer s0bn = sUnreduced(SInv.survivors(sBN, 0, 0), "unreduced Bar-Natan over Q", res);
        Integer s3bn = sUnreduced(SInv.survivors(sBN, 0, 3), "unreduced Bar-Natan over F3", res);

        // ---- unreduced Lee complex: s over Q and F3 (Rasmussen's definition)
        Small sLee;
        {
            Fam f = new Fam(1, gu.t, gu.q);
            f.limit = opt.limit;
            EvenDiff.build(f, 0, gu, 0, 1);
            f.normalize();
            if (opt.deep) { String e = f.checkD2(); if (e != null) res.warnings.add("Lee: " + e); }
            for (HashMap<Integer, BigInteger> c : Canon.lee(gu)) {
                if (opt.checks && !isZero(f.applyD(0, c))) res.warnings.add("Lee: canonical chain is not a cycle");
                f.track(0, c);
            }
            f.reduce();
            sLee = f.small();
            res.info.append(" Lee:").append(gu.N).append("->").append(sLee.n).append(" max|e|=").append(f.maxAbs);
        }
        Integer s0 = sUnreduced(SInv.survivors(sLee, 0, 0), "Lee over Q", res);
        Integer s3 = sUnreduced(SInv.survivors(sLee, 0, 3), "Lee over F3", res);
        if (s0 != null && s2 != null && s3 != null) res.s = new int[] {s0, s2, s3};
        if (opt.checks) {
            if (s0 != null && !s0.equals(s0bn)) res.warnings.add("s over Q: Lee " + s0 + " but Bar-Natan " + s0bn);
            if (s3 != null && !s3.equals(s3bn)) res.warnings.add("s over F3: Lee " + s3 + " but Bar-Natan " + s3bn);
            checkUnreduced(res, "Lee over Q", sLee, 0, s0);
            checkUnreduced(res, "Lee over F3", sLee, 3, s3);
            checkUnreduced(res, "unreduced Bar-Natan over F2", sBN, 2, s2);
        }

        // ---- reduced complexes. Stage 1: the Bar-Natan complex alone. From stage 2 on: the Bar-Natan complex and
        //      the odd complexes of type X and type Y, reduced in lockstep on their common generators.
        int M = opt.stages >= 2 ? 3 : 1;
        Small sRed = reducedFamily(cube, opt, res, "red", M, true);
        res.khR = Homology.compute(sRed, 0);
        if (M > 1) {
            res.okhR = Homology.compute(sRed, 1);
            if (opt.checks && !sameHomology(res.okhR, Homology.compute(sRed, 2))) res.warnings.add("odd homology differs between type X and type Y");
        }
        Integer[] un = {s0, s2, s3};
        if (opt.checks) {
            long[] ps = {0, 2, 3};
            for (int i = 0; i < 3; i++) {
                Integer sr = sReduced(SInv.survivors(sRed, 0, ps[i]), "reduced Bar-Natan over " + (ps[i] == 0 ? "Q" : "F" + ps[i]), res);
                if (sr != null && un[i] != null && !sr.equals(un[i])) res.warnings.add("s over " + ps[i] + ": unreduced " + un[i] + " but reduced " + sr);
            }
        }

        if (opt.stages >= 3) {
            // ---- stage 3 for K
            Leo.Out kx = Leo.run(sRed, 0, 1, sRed.chains), ky = Leo.run(sRed, 0, 2, null);
            addProblems(res, "triple of K", kx);
            addProblems(res, "triple of K (type Y)", ky);
            res.leoK = kx;
            res.leoKY = ky;
            res.sZK = kx.sZ; res.scK = kx.sc; res.soK = kx.so;
            checkTriple(res, "K", kx, ky, un);
            evenInPlaceOfOdd(res, "K", sRed, kx);
            res.triK = stage4(res, "K", sRed, kx);
            res.scpK = res.triK.scp; res.rzK = res.triK.rz;

            // ---- the mirror image, from the mirror diagram
            Cube cm = new Cube(pd.mirror());
            Small sMir = reducedFamily(cm, opt, res, "mir", 3, true);
            Leo.Out mx = Leo.run(sMir, 0, 1, sMir.chains), my = Leo.run(sMir, 0, 2, null);
            addProblems(res, "triple of the mirror", mx);
            addProblems(res, "triple of the mirror (type Y)", my);
            res.leoM = mx;
            res.leoMY = my;
            res.sZM = mx.sZ; res.scM = mx.sc; res.soM = mx.so;
            Integer[] unM = {s0 == null ? null : -s0, s2 == null ? null : -s2, s3 == null ? null : -s3};
            checkTriple(res, "mirror", mx, my, unM);
            evenInPlaceOfOdd(res, "mirror", sMir, mx);
            res.triM = stage4(res, "mirror", sMir, mx);
            res.scpM = res.triM.scp; res.rzM = res.triM.rz;
            // reported, never enforced: for a knot the new quantities should be minus the stage-3 quantities of the mirror
            if (!eq(res.scpK, neg(mx.sc))) res.reports.add("scp(K) = " + res.scpK + ", but -sc(mirror) = " + neg(mx.sc));
            if (!eq(res.rzK, neg(mx.sZ))) res.reports.add("rz(K) = " + res.rzK + ", but -s_Z(mirror) = " + neg(mx.sZ));
            if (!eq(res.scpM, neg(kx.sc))) res.reports.add("scp(mirror) = " + res.scpM + ", but -sc(K) = " + neg(kx.sc));
            if (!eq(res.rzM, neg(kx.sZ))) res.reports.add("rz(mirror) = " + res.rzM + ", but -s_Z(K) = " + neg(kx.sZ));

            if (opt.checks) {
                // homology of the mirror against duality
                if (!dualHomology(res.khR, Homology.compute(sMir, 0))) res.warnings.add("reduced homology of the mirror is not dual to that of K");
                if (!dualHomology(res.okhR, Homology.compute(sMir, 1))) res.warnings.add("reduced odd homology of the mirror is not dual to that of K");
                // the mirror against the dual of the small triple of K ([DLS] Prop. 3.12, Lemma 4.11)
                Leo.Out dx = Leo.run(sRed.dual(), 0, 1, null);
                res.leoDual = dx;
                addProblems(res, "dual triple", dx);
                if (!eq(dx.sc, mx.sc) || !eq(dx.so, mx.so) || !eq(dx.sZ, mx.sZ) || !eq(dx.sQ, mx.sQ) || !eq(dx.s2, mx.s2) || !eq(dx.s3, mx.s3))
                    res.warnings.add("mirror diagram and dual triple disagree: sc " + mx.sc + "/" + dx.sc + ", so " + mx.so + "/" + dx.so + ", sZ " + mx.sZ + "/" + dx.sZ);
                // [DLS] Lemma 5.4, Cor. 5.5 and consequences
                if (kx.so != null && mx.so != null && kx.so + mx.so != 0 && kx.so + mx.so != -2) res.warnings.add("so(K) + so(mirror) = " + (kx.so + mx.so));
                if (kx.sc != null && mx.sc != null && kx.sc + mx.sc > 0) res.warnings.add("sc(K) + sc(mirror) > 0");
                if (kx.sZ != null && mx.sZ != null && kx.sZ + mx.sZ > 0) res.warnings.add("sZ(K) + sZ(mirror) > 0");
                // [DLS] Cor. 6.7
                if (kx.sc != null && mx.sc != null && kx.sc + mx.sc == 0) {
                    int c = kx.sc;
                    if (!eq(kx.sZ, c) || !eq(kx.so, c) || !eq(s0, c) || !eq(s2, c) || !eq(s3, c))
                        res.warnings.add("sc(K) = -sc(mirror) = " + c + " but the other invariants are not all equal to it");
                }
                // [DLS] Prop. 6.30: alternating knots
                if (isAlternatingName(pd.name)) {
                    if (s0 != null && (!eq(kx.sc, s0) || !eq(kx.so, s0) || !eq(kx.sZ, s0) || !eq(s2, s0) || !eq(s3, s0)
                            || !eq(mx.sc, -s0) || !eq(mx.so, -s0) || !eq(mx.sZ, -s0)))
                        res.warnings.add("alternating knot: the invariants are not all equal to s (and -s for the mirror)");
                }
            }

            // ---- [DLS] Thm 6.3 through the unreduced complexes
            if (withOddU) {
                Leo.Out u = Leo.run(sBN, 0, 1, sBN.chains);
                res.leoU = u;
                addProblems(res, "unreduced triple", u);
                if (!eq(u.rc, kx.sc) || !eq(u.scU, kx.sc)) res.warnings.add("unreduced: r_c = " + u.rc + ", s_c = " + u.scU + " but s~c = " + kx.sc);
                if (!eq(u.ro, kx.so) || !eq(u.soU, kx.so)) res.warnings.add("unreduced: r_o = " + u.ro + ", s_o = " + u.soU + " but s~o = " + kx.so);
                if (!eq(u.sZplus, kx.sZ) || !eq(u.sZminus, kx.sZ)) res.warnings.add("unreduced: s+_Z = " + u.sZplus + ", s-_Z = " + u.sZminus + " but s_Z = " + kx.sZ);
                if (!eq(u.sQplus, s0) || !eq(u.sQminus, s0) || !eq(u.s2plus, s2) || !eq(u.s2minus, s2) || !eq(u.s3plus, s3) || !eq(u.s3minus, s3))
                    res.warnings.add("unreduced: s+- over the fields do not agree with s");
            }

            // ---- the same procedure without any cancellation
            if (pd.n <= opt.noCancelMax) {
                Small raw = reducedFamily(cube, opt, res, "raw", 2, false);
                Leo.Out r = Leo.run(raw, 0, 1, raw.chains);
                addProblems(res, "triple without cancellation", r);
                if (!eq(r.sc, kx.sc) || !eq(r.so, kx.so) || !eq(r.sZ, kx.sZ) || !eq(r.sQ, kx.sQ) || !eq(r.s2, kx.s2) || !eq(r.s3, kx.s3))
                    res.warnings.add("without cancellation: sc " + r.sc + ", so " + r.so + ", sZ " + r.sZ + " but with the engine " + kx.sc + ", " + kx.so + ", " + kx.sZ);
                noCancel(res, "K", raw, res.triK);
                noCancel(res, "mirror", reducedFamily(cm, opt, res, "rawmir", 2, false), res.triM);
            }
        }
        res.millis = (System.nanoTime() - t0) / 1_000_000;
        return res;
    }

    /**
     * Information only: the same procedure with the even complex (the Khovanov part of member 0) in place of the odd
     * one. If this never made a difference, the knot data could not tell whether the odd complex is used at all.
     */
    private static void evenInPlaceOfOdd(Res res, String label, Small sm, Leo.Out x) {
        Leo.Out e = Leo.run(sm, 0, 0, null);
        if (e.levels.size() != x.levels.size()) return;
        boolean w = false;
        for (int i = 0; i < x.levels.size(); i++) if (!F2.sameSpan(x.levels.get(i).W, e.levels.get(i).W)) w = true;
        if (w) { res.oddMattersW++; res.info.append(' ').append(label).append(":W_odd!=W_even"); }
        if (!eq(e.sc, x.sc) || !eq(e.so, x.so)) {
            res.oddMattersValue++;
            res.info.append(' ').append(label).append(":even-for-odd gives sc=").append(e.sc).append(",so=").append(e.so);
        }
    }

    private static boolean eq(Integer a, Integer b) {
        return a != null && a.equals(b);
    }

    private static Integer neg(Integer a) {
        return a == null ? null : -a;
    }

    /** stage 4: Definitions A and B+ with the tracked tau, for the type X and the type Y odd complex */
    private static Tri.Out stage4(Res res, String label, Small sm, Leo.Out lx) {
        ArrayList<HashMap<Integer, BigInteger>> taus = sm.chainsTagged("tau");
        if (taus.size() != 1) {
            res.warnings.add(label + " (stage 4): expected one tracked tau, found " + taus.size());
            return new Tri.Out();
        }
        Tri.Out tx = Tri.run(sm, 0, 1, taus.get(0), sm.chainsOfDegree(0)), ty = Tri.run(sm, 0, 2, taus.get(0), null);
        for (String p : tx.problems) res.warnings.add(label + " (stage 4): " + p);
        for (String p : ty.problems) res.warnings.add(label + " (stage 4, type Y): " + p);
        if (!eq(tx.sc, lx.sc) || !eq(tx.sZ, lx.sZ))
            res.warnings.add(label + ": Definition A by the stage-4 code gives sc = " + tx.sc + ", s_Z = " + tx.sZ + ", the stage-3 code " + lx.sc + ", " + lx.sZ);
        if (!eq(ty.sc, tx.sc) || !eq(ty.scp, tx.scp) || !eq(ty.rz, tx.rz) || !eq(ty.sZ, tx.sZ))
            res.warnings.add(label + ": type X gives " + tx.values() + "; type Y gives " + ty.values());
        return tx;
    }

    /** check 1 of stage 4: the same quantities from the complexes without any cancellation */
    private static void noCancel(Res res, String label, Small raw, Tri.Out engine) {
        ArrayList<HashMap<Integer, BigInteger>> taus = raw.chainsTagged("tau");
        if (taus.size() != 1) { res.warnings.add(label + " without cancellation: no tracked tau"); return; }
        Tri.Out r = Tri.run(raw, 0, 1, taus.get(0), null);
        for (String p : r.problems) res.warnings.add(label + " without cancellation (stage 4): " + p);
        if (!eq(r.sc, engine.sc) || !eq(r.sZ, engine.sZ) || !eq(r.rz, engine.rz) || !eq(r.scp, engine.scp))
            res.warnings.add(label + " without cancellation: " + r.values() + ", but with the engine " + engine.values());
    }

    /** checks on one reduced triple: fields, type Y, and the relations that follow from the definitions */
    private static void checkTriple(Res res, String label, Leo.Out x, Leo.Out y, Integer[] s) {
        if (x.sc == null || x.so == null || x.sZ == null) { res.warnings.add(label + ": stage 3 gave no value"); return; }
        if (!eq(x.sQ, s[0]) || !eq(x.s2, s[1]) || !eq(x.s3, s[2]))
            res.warnings.add(label + ": s over the fields from the triple (" + x.sQ + "," + x.s2 + "," + x.s3 + ") differ from s (" + s[0] + "," + s[1] + "," + s[2] + ")");
        // information only: the subspaces W_q of the type X and the type Y complex may differ
        if (x.levels.size() == y.levels.size()) {
            StringBuilder sb = new StringBuilder();
            for (int i = 0; i < x.levels.size(); i++)
                if (!F2.sameSpan(x.levels.get(i).W, y.levels.get(i).W)) sb.append(sb.length() == 0 ? "" : ",").append(x.levels.get(i).q);
            if (sb.length() > 0) { res.info.append(' ').append(label).append(":W_X!=W_Y@q=").append(sb); res.wDiffer++; }
        }
        if (!eq(y.sc, x.sc) || !eq(y.so, x.so)) res.warnings.add(label + ": type X gives sc = " + x.sc + ", so = " + x.so + "; type Y gives sc = " + y.sc + ", so = " + y.so);
        if (x.sc > x.sZ || x.sc < x.sZ - 2) res.warnings.add(label + ": sc = " + x.sc + " is not in {sZ - 2, sZ}, sZ = " + x.sZ);
        if (x.s2 != null && (x.so > x.s2 || x.so < x.s2 - 2)) res.warnings.add(label + ": so = " + x.so + " is not in {s2 - 2, s2}");
        if (x.sc > x.so) res.warnings.add(label + ": sc > so");
        for (Integer f : new Integer[] {x.sQ, x.s2, x.s3}) if (f != null && x.sZ > f) res.warnings.add(label + ": sZ exceeds s over a field");
        if ((x.sc & 1) != 0 || (x.so & 1) != 0 || (x.sZ & 1) != 0) res.warnings.add(label + ": odd value");
    }
}
