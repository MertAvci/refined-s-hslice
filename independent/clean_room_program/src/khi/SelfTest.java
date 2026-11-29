package khi;

import java.math.BigInteger;
import java.util.ArrayList;

/**
 * Self-tests. Usage: java -cp khi.jar khi.SelfTest [knots.txt [maxCrossings]]
 * Without arguments only the algebraic tests run (abstract triples from [DLS] and a few built for the purpose).
 */
public final class SelfTest {
    static int passed = 0, failed = 0;

    static void check(boolean ok, String what) {
        if (ok) passed++;
        else { failed++; System.out.println("FAILED: " + what); }
    }

    static void eq(Object got, Object want, String what) {
        check(want == null ? got == null : want.equals(got), what + ": got " + got + ", expected " + want);
    }

    /** builder for abstract complexes */
    static final class B {
        final ArrayList<int[]> gens = new ArrayList<>();
        final ArrayList<long[]> entries = new ArrayList<>();   // member, from, to, value

        int gen(int t, int q) { gens.add(new int[] {t, q}); return gens.size() - 1; }

        /** entry of the even member (0) */
        B even(int from, int to, long v) { entries.add(new long[] {0, from, to, v}); return this; }

        /** entry of the odd member (1) */
        B odd(int from, int to, long v) { entries.add(new long[] {1, from, to, v}); return this; }

        Small build() {
            int n = gens.size();
            int[] t = new int[n], q = new int[n];
            for (int i = 0; i < n; i++) { t[i] = gens.get(i)[0]; q[i] = gens.get(i)[1]; }
            Small s = new Small(2, t, q);
            for (long[] e : entries) s.add((int) e[0], (int) e[1], (int) e[2], BigInteger.valueOf(e[3]));
            return s;
        }

        /** the unreduced triple obtained by replacing Z by Z[X]/(X^2) and Z[h] by the Bar-Natan ring */
        Small doubled() {
            int n = gens.size();
            int[] t = new int[2 * n], q = new int[2 * n];
            for (int i = 0; i < n; i++) {
                t[2 * i] = t[2 * i + 1] = gens.get(i)[0];
                q[2 * i] = gens.get(i)[1] + 1;
                q[2 * i + 1] = gens.get(i)[1] - 1;
            }
            Small s = new Small(2, t, q);
            for (long[] e : entries) {
                s.add((int) e[0], 2 * (int) e[1], 2 * (int) e[2], BigInteger.valueOf(e[3]));
                s.add((int) e[0], 2 * (int) e[1] + 1, 2 * (int) e[2] + 1, BigInteger.valueOf(e[3]));
            }
            return s;
        }
    }

    static Leo.Out leo(Small s, String name) {
        check(s.isComplex(0) && s.isComplex(1), name + ": d^2 = 0");
        check(s.congruentMod2(0, 1), name + ": odd and even agree mod 2");
        Leo.Out o = Leo.run(s, 0, 1, null);
        check(o.problems.isEmpty(), name + ": no problems " + o.problems);
        return o;
    }

    static void reducedValues(Small s, String name, Integer sc, Integer so, Integer sZ, Integer sQ, Integer s2, Integer s3) {
        Leo.Out o = leo(s, name);
        eq(o.rho, 1, name + ": rank of H^0");
        if (sc != null) eq(o.sc, sc, name + ": s~c");
        if (so != null) eq(o.so, so, name + ": s~o");
        if (sZ != null) eq(o.sZ, sZ, name + ": s_Z");
        if (sQ != null) eq(o.sQ, sQ, name + ": s_Q");
        if (s2 != null) eq(o.s2, s2, name + ": s_F2");
        if (s3 != null) eq(o.s3, s3, name + ": s_F3");
        // the same through the filtered basis algorithm
        if (sQ != null) eq(java.util.Arrays.toString(SInv.survivors(s, 0, 0)), "[" + sQ + "]", name + ": s_Q by filtered basis");
        if (s2 != null) eq(java.util.Arrays.toString(SInv.survivors(s, 0, 2)), "[" + s2 + "]", name + ": s_F2 by filtered basis");
        if (s3 != null) eq(java.util.Arrays.toString(SInv.survivors(s, 0, 3)), "[" + s3 + "]", name + ": s_F3 by filtered basis");
    }

    static void unreducedValues(Small s, String name, Integer rc, Integer sc, Integer ro, Integer so) {
        Leo.Out o = leo(s, name);
        eq(o.rho, 2, name + ": rank of H^0");
        if (rc != null) eq(o.rc, rc, name + ": r_c");
        if (sc != null) eq(o.scU, sc, name + ": s_c");
        if (ro != null) eq(o.ro, ro, name + ": r_o");
        if (so != null) eq(o.soU, so, name + ": s_o");
    }

    static void algebraic() {
        // the reduced unknot and its shifts
        for (int sh = -4; sh <= 4; sh += 2) {
            B b = new B();
            b.gen(0, sh);
            reducedValues(b.build(), "shifted unknot {" + sh + "}", sh, sh, sh, sh, sh, sh);
            unreducedValues(b.doubled(), "unreduced shifted unknot {" + sh + "}", sh, sh, sh, sh);
        }
        // [DLS] Example 4.12: the unreduced unknot
        {
            B b = new B();
            b.gen(0, 0);
            unreducedValues(b.doubled(), "[DLS] Example 4.12", 0, 0, 0, 0);
        }
        // [DLS] Example 4.13: C: x -> 2^n z; D: x -> h y.  s_F2 = 0, s~o = s~c = 0; for the dual s~o = s~c = -2.
        for (int n = 1; n <= 3; n++) {
            B b = new B();
            int x = b.gen(-1, 0), y = b.gen(0, 2), z = b.gen(0, 0);
            b.odd(x, z, 1L << n).even(x, y, 1);
            reducedValues(b.build(), "[DLS] Example 4.13, n=" + n, 0, 0, null, null, 0, null);
            reducedValues(b.build().dual(), "[DLS] Example 4.13, n=" + n + ", dual", -2, -2, null, null, 0, null);
            // last paragraph of the example: the unreduced version has the same invariants
            unreducedValues(b.doubled(), "[DLS] Example 4.13, n=" + n + ", unreduced", 0, 0, 0, 0);
            unreducedValues(b.doubled().dual(), "[DLS] Example 4.13, n=" + n + ", unreduced, dual", -2, -2, -2, -2);
        }
        // [DLS] Example 4.14: C: x -> 2a + 2b; D: x -> 2a + h c, a -> h e, c -> -2 e.
        // s_F2 = 0, s~o = s~c = 0; for the dual s~o = 0 and s~c = -2.
        {
            B b = new B();
            int x = b.gen(-1, 0), a = b.gen(0, 0), bb = b.gen(0, 0), c = b.gen(0, 2), e = b.gen(1, 2);
            b.odd(x, a, 2).odd(x, bb, 2);
            b.even(x, a, 2).even(x, c, 1).even(a, e, 1).even(c, e, -2);
            reducedValues(b.build(), "[DLS] Example 4.14", 0, 0, null, null, 0, null);
            reducedValues(b.build().dual(), "[DLS] Example 4.14, dual", -2, 0, null, null, 0, null);
            unreducedValues(b.doubled(), "[DLS] Example 4.14, unreduced", 0, 0, 0, 0);
            unreducedValues(b.doubled().dual(), "[DLS] Example 4.14, unreduced, dual", -2, -2, 0, 0);
        }
        // [DLS] proof of Prop. 3.22: D^0 = Z[h] x + Z[h]{2} y, D^1 = Z[h]{2} w, d(x, y) = h x + p y.
        // s_F = 2 if char F = p and 0 otherwise.
        for (int p : new int[] {2, 3, 5}) {
            B b = new B();
            int x = b.gen(0, 0), y = b.gen(0, 2), w = b.gen(1, 2);
            b.even(x, w, 1).even(y, w, p).odd(y, w, p);
            reducedValues(b.build(), "[DLS] Prop. 3.22, p=" + p, null, null, 0, 0, p == 2 ? 2 : 0, p == 3 ? 2 : 0);
        }
        // [DLS] Remark 6.4 (unreduced): two generators of the Bar-Natan ring in degree -1, three in degree 0,
        // maps h and 3. s_F2 = 4, but r_c = s_c = 0.
        {
            B b = new B();
            // a copy of the Bar-Natan ring {k} is spanned over Z[h] by 1 (degree k) and X (degree k - 2)
            int p1 = b.gen(-1, 3), px = b.gen(-1, 1), q1 = b.gen(-1, 1), qx = b.gen(-1, -1);
            int r1 = b.gen(0, 5), rx = b.gen(0, 3), s1 = b.gen(0, 3), sx = b.gen(0, 1), t1 = b.gen(0, 1), tx = b.gen(0, -1);
            b.even(p1, r1, 1).even(px, rx, 1).even(p1, s1, 3).even(px, sx, 3);
            b.even(q1, s1, 1).even(qx, sx, 1).even(q1, t1, 3).even(qx, tx, 3);
            b.odd(p1, s1, 3).odd(px, sx, 3).odd(q1, t1, 3).odd(qx, tx, 3);
            Small s = b.build();
            unreducedValues(s, "[DLS] Remark 6.4", 0, 0, null, null);
            Leo.Out o = Leo.run(s, 0, 1, null);
            eq(o.s2plus, 4, "[DLS] Remark 6.4: s+ over F2");
            eq(o.s2minus, 4, "[DLS] Remark 6.4: s- over F2");
            eq(java.util.Arrays.toString(SInv.survivors(s, 0, 2)), "[3, 5]", "[DLS] Remark 6.4: filtration degrees over F2");
        }
        // [DLS] Remark 5.3 (unreduced): D from Example 3.16 with k = 2, shifted by -2, C = D at h = 0.
        // r_c = s_c = 0 for the triple and for its dual.
        {
            B b = new B();
            int u1 = b.gen(-1, -3), ux = b.gen(-1, -5);
            int a1 = b.gen(0, -1), ax = b.gen(0, -3), b1 = b.gen(0, 1), bx = b.gen(0, -1);
            // d(1) = (X - h, h^2): u1 -> ax - h a1 + h^2 b1, ux -> h^2 bx
            b.even(u1, ax, 1).even(u1, a1, -1).even(u1, b1, 1).even(ux, bx, 1);
            b.odd(u1, ax, 1);
            unreducedValues(b.build(), "[DLS] Remark 5.3", 0, 0, null, null);
            unreducedValues(b.build().dual(), "[DLS] Remark 5.3, dual", 0, 0, null, null);
        }
        // a triple built for the purpose: y in (-1, 0), e1 in (0, 0), e2 in (0, 2); even d y = 3 e1 + h e2, odd d y = 3 e1.
        // By hand: s_Q = s_F2 = 2, s_F3 = 0, s_Z = 0, s~c = 0, s~o = 2.
        {
            B b = new B();
            int y = b.gen(-1, 0), e1 = b.gen(0, 0), e2 = b.gen(0, 2);
            b.even(y, e1, 3).even(y, e2, 1).odd(y, e1, 3);
            reducedValues(b.build(), "triple with 3 e1 + h e2", 0, 2, 0, 2, 2, 0);
        }
    }


    // ---------------------------------------------------------------- stage 4: Definitions A and B+ with a tracked tau

    static java.util.HashMap<Integer, BigInteger> vec(long... pairs) {
        java.util.HashMap<Integer, BigInteger> v = new java.util.HashMap<>();
        for (int i = 0; i < pairs.length; i += 2) v.put((int) pairs[i], BigInteger.valueOf(pairs[i + 1]));
        return v;
    }

    static Tri.Out tri(Small s, java.util.HashMap<Integer, BigInteger> tau, String name, int rank, Integer sc, Integer sZ, Integer rz, Integer scp) {
        Tri.Out o = Tri.run(s, 0, 1, tau, null);
        check(o.problems.isEmpty(), name + ": no problems " + o.problems);
        eq(o.rank, rank, name + ": rank of H^0");
        eq(o.sc, sc, name + ": sc");
        eq(o.sZ, sZ, name + ": s_Z");
        eq(o.rz, rz, name + ": rz");
        eq(o.scp, scp, name + ": scp");
        eq(o.rzDual, rz, name + ": rz through the dual triple");
        eq(o.scpDual, scp, name + ": scp through the dual triple");
        return o;
    }

    /** rank 1: Definition A against the stage-3 code, and B+ of T against Definition A of the dual triple (stage-3 code) */
    static void duality(Small s, java.util.HashMap<Integer, BigInteger> tau, java.util.HashMap<Integer, BigInteger> tauDual, String name) {
        Leo.Out l = Leo.run(s, 0, 1, null), ld = Leo.run(s.dual(), 0, 1, null);
        Tri.Out o = Tri.run(s, 0, 1, tau, null), od = Tri.run(s.dual(), 0, 1, tauDual, null);
        check(o.problems.isEmpty() && od.problems.isEmpty(), name + ": no problems " + o.problems + od.problems);
        eq(o.sc, l.sc, name + ": sc equals the stage-3 value");
        eq(o.sZ, l.sZ, name + ": s_Z equals the stage-3 value");
        eq(od.sc, ld.sc, name + ", dual: sc equals the stage-3 value");
        eq(od.sZ, ld.sZ, name + ", dual: s_Z equals the stage-3 value");
        eq(o.scp, ld.sc == null ? null : -ld.sc, name + ": scp = -sc of the dual");
        eq(o.rz, ld.sZ == null ? null : -ld.sZ, name + ": rz = -s_Z of the dual");
        eq(od.scp, l.sc == null ? null : -l.sc, name + ", dual: scp = -sc of the triple");
        eq(od.rz, l.sZ == null ? null : -l.sZ, name + ", dual: rz = -s_Z of the triple");
    }

    static void stage4Algebraic() {
        // T1: y in (-1,0), e1 in (0,0), e2 in (0,2); even d y = 3 e1 + h e2, odd d y = 3 e1; tau = e1.
        // By hand: (i) of B+ needs phi(3 e1 + e2) = 0, so phi = k (1, -3), which is not 0 on F_2: rz = 2; phi(e2) is odd
        // and a(e2) is free: scp = 2.
        {
            B b = new B();
            int y = b.gen(-1, 0), e1 = b.gen(0, 0), e2 = b.gen(0, 2);
            b.even(y, e1, 3).even(y, e2, 1).odd(y, e1, 3);
            tri(b.build(), vec(e1, 1), "T1", 1, 0, 0, 2, 2);
            duality(b.build(), vec(e1, 1), vec(e1, 1, e2, -3), "T1");
        }
        // T2 = T1 with z in (-1,2), even d z = 0, odd d z = 2 e2: now a must vanish on 2 e2, so a(e2) = 0 while
        // phi(e2) is odd: level 2 fails, level 4 holds with zero data. rz = 2, scp = 4.
        {
            B b = new B();
            int y = b.gen(-1, 0), e1 = b.gen(0, 0), e2 = b.gen(0, 2), z = b.gen(-1, 2);
            b.even(y, e1, 3).even(y, e2, 1).odd(y, e1, 3).odd(z, e2, 2);
            tri(b.build(), vec(e1, 1), "T2", 1, 0, 0, 2, 4);
        }
        // T3: e1 in (0,0), e2 in (0,2), no differentials: H^0 = Z^2. With tau = e1 only level 0 contains +-[tau]
        // (a test "some primitive class" would wrongly accept level 2); with tau = e2 everything sits at 2.
        {
            B b = new B();
            int e1 = b.gen(0, 0), e2 = b.gen(0, 2);
            tri(b.build(), vec(e1, 1), "T3, tau = e1", 2, 0, 0, 0, 0);
            tri(b.build(), vec(e2, 1), "T3, tau = e2", 2, 2, 2, 2, 2);
        }
        // T4: e1, e2 in (0,0), w in (1,0); even: no differential; odd d e2 = 2 w. H^0 = Z^2, W_0 = F2 e1, so
        // L_0 = {a e1 + b e2 : b even}: it contains e1 but is not everything (a test "onto H^0" would wrongly reject
        // level 0 for tau = e1). For tau = e2 level 0 fails and level -2 holds. B+ holds at 0 for both.
        {
            B b = new B();
            int e1 = b.gen(0, 0), e2 = b.gen(0, 0), w = b.gen(1, 0);
            b.odd(e2, w, 2);
            tri(b.build(), vec(e1, 1), "T4, tau = e1", 2, 0, 0, 0, 0);
            tri(b.build(), vec(e2, 1), "T4, tau = e2", 2, -2, 0, 0, 0);
        }
        // rank 1: the abstract triples of stage 3, each with a cycle generating H^0 and one generating H^0 of the dual
        for (int n = 1; n <= 3; n++) {
            B b = new B();
            int x = b.gen(-1, 0), y = b.gen(0, 2), z = b.gen(0, 0);
            b.odd(x, z, 1L << n).even(x, y, 1);
            duality(b.build(), vec(z, 1), vec(z, 1), "[DLS] Example 4.13, n=" + n);
        }
        {
            B b = new B();
            int x = b.gen(-1, 0), a = b.gen(0, 0), bb = b.gen(0, 0), c = b.gen(0, 2), e = b.gen(1, 2);
            b.odd(x, a, 2).odd(x, bb, 2);
            b.even(x, a, 2).even(x, c, 1).even(a, e, 1).even(c, e, -2);
            duality(b.build(), vec(bb, 1), vec(bb, 1), "[DLS] Example 4.14");
        }
        for (int p : new int[] {2, 3, 5}) {
            B b = new B();
            int x = b.gen(0, 0), y = b.gen(0, 2), w = b.gen(1, 2);
            b.even(x, w, 1).even(y, w, p).odd(y, w, p);
            duality(b.build(), vec(x, p, y, -1), vec(y, 1), "[DLS] Prop. 3.22, p=" + p);
        }
    }


    // ---------------------------------------------------------------- stage 4: link diagrams

    static void rejected(String line, String expect, String what) {
        try {
            PD.parseLink(line);
            check(false, what + ": the line was accepted");
        } catch (IllegalArgumentException e) {
            check(e.getMessage().contains(expect), what + ": rejected with \"" + e.getMessage() + "\", expected a message containing \"" + expect + "\"");
        }
    }

    static void stage4Diagrams() {
        String tl2a = "TL2_a#0 = PD[X[2,0,3,1],X[1,3,0,2]] ; COMPONENTS[[0,1],[2,3]] ; BASE 0";
        String tl2b = "TL2_b#1 = PD[X[0,3,1,2],X[3,0,2,1]] ; COMPONENTS[[0,1],[2,3]] ; BASE 2";
        String tu3a = "TU3_a#1 = PD[X[4,2,5,3],X[8,1,9,2],X[9,6,10,5],X[0,6,1,7],X[3,10,0,11],X[7,8,4,11]] ; COMPONENTS[[0,1,2,3],[4,5,6,7],[8,9,10,11]] ; BASE 4";
        PD a = PD.parseLink(tl2a), b = PD.parseLink(tl2b), u = PD.parseLink(tu3a);
        eq(a.n + "/" + a.ncomp + "/" + a.npieces + "/" + a.base, "2/2/1/0", "TL2_a: crossings/components/pieces/base");
        eq(a.nMinus, 2, "TL2_a: both crossings are negative (the two-edge components are oriented by their under-passages)");
        eq(b.nPlus, 2, "TL2_b: both crossings are positive");
        eq(b.base, 2, "TL2_b#1: base edge");
        eq(java.util.Arrays.deepToString(a.mirror().x), java.util.Arrays.deepToString(b.x), "the mirror of TL2_a is TL2_b, crossing by crossing");
        eq(java.util.Arrays.deepToString(a.mirror().mirror().x), java.util.Arrays.deepToString(a.x), "mirror twice is the identity");
        eq(u.ncomp + "/" + u.base + "/" + u.comp[u.base], "3/4/1", "TU3_a#1: components/base/base component");
        eq(java.util.Arrays.toString(u.otherSide().pos), java.util.Arrays.toString(u.pos), "the other side keeps the signs");
        u.faces();
        // a split diagram: the trefoil beside the negative Hopf link
        PD s = PD.parseLink("K3a1+TL2_a = PD[X[2,0,3,5],X[0,4,1,3],X[4,2,5,1],X[8,6,9,7],X[7,9,6,8]] ; COMPONENTS[[0,1,2,3,4,5],[6,7],[8,9]] ; BASE 0");
        eq(s.npieces + "/" + s.nPlus + "/" + s.nMinus, "2/3/2", "K3a1+TL2_a: pieces/positive/negative crossings");
        PD p0 = s.piece(s.pieceOfEdge[0]), p1 = s.piece(s.pieceOfEdge[6]);
        eq(p0.n + "/" + p0.ncomp + "/" + p0.base, "3/1/0", "the knot piece");
        eq(java.util.Arrays.deepToString(p1.x) + "/" + p1.ncomp + "/" + p1.base, java.util.Arrays.deepToString(a.x) + "/2/-1", "the Hopf piece, relabelled, without basepoint");
        eq(java.util.Arrays.toString(p0.pos), java.util.Arrays.toString(PD.parse("K3a1 = PD[X[2,0,3,5],X[0,4,1,3],X[4,2,5,1]]").pos), "the knot piece has the signs of the knot");
        s.faces();
        // moves keep the orientation data consistent (the constructor re-derives all signs and rejects otherwise)
        for (int e = 0; e < 2 * s.n; e++)
            for (int v = 0; v < 4; v++) {
                PD k = s.r1(e, v);
                check(k.n == s.n + 1 && k.ncomp == s.ncomp && k.npieces == s.npieces && k.comp[k.base] == s.comp[s.base]
                        && k.nPlus - k.nMinus == s.nPlus - s.nMinus + ((v & 1) == 0 ? 1 : -1), "R1 on edge " + e + ", variant " + v);
            }
        int fingers = 0, joins = 0;
        for (int e = 0; e < 2 * s.n; e++)
            for (int f = 0; f < 2 * s.n; f++)
                for (int o = 0; o < 2; o++) {
                    if (e == f) continue;
                    if (s.pieceOfEdge[e] == s.pieceOfEdge[f]) {
                        PD r = s.r2(e, f, o == 0);
                        if (r == null) continue;
                        fingers++;
                        check(r.n == s.n + 2 && r.npieces == 2 && r.nPlus - r.nMinus == s.nPlus - s.nMinus && r.comp[r.base] == s.comp[s.base], "R2 inside a piece, edges " + e + ", " + f);
                    } else {
                        for (int side = 0; side < 4; side++) {
                            PD r = s.r2Between(e, f, o == 0, (side & 1) != 0, (side & 2) != 0);
                            joins++;
                            check(r.n == s.n + 2 && r.npieces == 1 && r.nPlus - r.nMinus == s.nPlus - s.nMinus && r.comp[r.base] == s.comp[s.base], "R2 between the pieces, edges " + e + ", " + f);
                        }
                    }
                }
        check(fingers > 0 && joins > 0, "Reidemeister II moves were found (" + fingers + " inside pieces, " + joins + " between pieces)");
        PD rv = u.reverse();
        eq(rv.nPlus + "/" + rv.comp[rv.base], u.nPlus + "/" + u.comp[u.base], "reversing every component keeps the signs and the base component");
        // lines that must be rejected
        rejected("bad1 = PD[X[5,3,4,2],X[8,1,9,2],X[9,6,10,5],X[0,6,1,7],X[3,10,0,11],X[7,8,4,11]] ; COMPONENTS[[0,1,2,3],[4,5,6,7],[8,9,10,11]] ; BASE 0",
                "runs against its component's order", "an under-strand against the order of its component");
        rejected("bad2 = PD[X[4,2,5,3],X[8,1,9,2],X[9,6,10,5],X[0,6,1,7],X[3,10,0,11],X[7,8,4,2]] ; COMPONENTS[[0,1,2,3],[4,5,6,7],[8,9,10,11]] ; BASE 0",
                "ends at crossings, not two", "an edge with three ends");
        rejected("bad3 = PD[X[2,0,3,1],X[1,3,0,2]] ; COMPONENTS[[0,1],[2,3]] ; BASE 7", "is not an edge", "a base that is not an edge");
        rejected("bad4 = PD[X[2,0,3,1],X[1,3,0,2]] ; COMPONENTS[[0,1],[2]] ; BASE 0", "COMPONENTS lists", "components that miss an edge");
        rejected("bad5 = PD[X[4,2,5,3],X[8,1,9,2],X[9,6,10,5],X[0,6,1,7],X[3,10,0,11],X[7,8,4,11]] ; COMPONENTS[[0,1,2,3],[4,6,5,7],[8,9,10,11]] ; BASE 0",
                "not consecutive in a component", "a component listed in the wrong order");
    }


    // ---------------------------------------------------------------- stage 4: the link pipeline on small diagrams

    static void stage4Links() {
        Link.PieceCache cache = new Link.PieceCache();
        Link.Options o = new Link.Options();
        o.deep = true;
        o.noCancelMax = 6;
        // the positive Hopf link, by hand: unreduced q^0 + q^2 + t^2 q^4 + t^2 q^6; reduced (X on the marked circle, q + 1)
        // q^1 + t^2 q^5; no torsion; the odd homology has the same ranks.
        Link.Res h = Link.compute(PD.parseLink("TL2_b#0 = PD[X[0,3,1,2],X[3,0,2,1]] ; COMPONENTS[[0,1],[2,3]] ; BASE 0"), o, cache);
        check(h.warnings.isEmpty() && h.reports.isEmpty(), "positive Hopf link: no warnings " + h.warnings + h.reports);
        eq(h.v.khU.freeJson() + h.v.khU.torsionJson(), "[[0,0,1],[0,2,1],[2,4,1],[2,6,1]][]", "positive Hopf link: unreduced homology");
        eq(h.v.khR.freeJson() + h.v.khR.torsionJson(), "[[0,1,1],[2,5,1]][]", "positive Hopf link: reduced homology");
        eq(h.v.okhU.freeJson() + h.v.okhU.torsionJson(), "[[0,0,1],[0,2,1],[2,4,1],[2,6,1]][]", "positive Hopf link: unreduced odd homology");
        eq(h.v.okhR.freeJson() + h.v.okhR.torsionJson(), "[[0,1,1],[2,5,1]][]", "positive Hopf link: reduced odd homology");
        eq(h.route, "cube", "a connected diagram goes through the explicit cube");
        check(h.toJson().contains("\"xy_agree\":true") && !h.toJson().contains("placements_agree") && !h.toJson().contains("cube_agree"), "flags of a connected line: " + h.toJson());
        // split diagrams: the product route against the explicit cube of the union, and both placements
        String[] split = {
            "K3a1+TL2_a = PD[X[2,0,3,5],X[0,4,1,3],X[4,2,5,1],X[8,6,9,7],X[7,9,6,8]] ; COMPONENTS[[0,1,2,3,4,5],[6,7],[8,9]] ; BASE 0",
            "K3a1+TL2_a#hopf = PD[X[2,0,3,5],X[0,4,1,3],X[4,2,5,1],X[8,6,9,7],X[7,9,6,8]] ; COMPONENTS[[0,1,2,3,4,5],[6,7],[8,9]] ; BASE 6",
            "K4a1+K3a1 = PD[X[2,0,3,7],X[0,5,1,6],X[4,1,5,2],X[6,4,7,3],X[10,8,11,13],X[8,12,9,11],X[12,10,13,9]] ; COMPONENTS[[0,1,2,3,4,5,6,7],[8,9,10,11,12,13]] ; BASE 3",
            "TL2_b+TL2_a = PD[X[0,3,1,2],X[3,0,2,1],X[6,4,7,5],X[5,7,4,6]] ; COMPONENTS[[0,1],[2,3],[4,5],[6,7]] ; BASE 2",
            // three pieces (the input file has none): the product is formed twice, and there are three other placements
            "K3a1+TL2_a+TL2_b = PD[X[2,0,3,5],X[0,4,1,3],X[4,2,5,1],X[8,6,9,7],X[7,9,6,8],X[10,13,11,12],X[13,10,12,11]] ; COMPONENTS[[0,1,2,3,4,5],[6,7],[8,9],[10,11],[12,13]] ; BASE 0",
            "K3a1+TL2_a+TL2_b#hopf = PD[X[2,0,3,5],X[0,4,1,3],X[4,2,5,1],X[8,6,9,7],X[7,9,6,8],X[10,13,11,12],X[13,10,12,11]] ; COMPONENTS[[0,1,2,3,4,5],[6,7],[8,9],[10,11],[12,13]] ; BASE 8",
        };
        for (String line : split) {
            Link.Res r = Link.compute(PD.parseLink(line), o, cache);
            check(r.warnings.isEmpty() && r.reports.isEmpty(), r.name + ": no warnings " + r.warnings + r.reports);
            eq(r.route, "product", r.name + ": a split diagram goes through the product route");
            eq(r.cubeAgree, Boolean.TRUE, r.name + ": the explicit cube gives the same homologies and numbers");
            check(r.v.d.placements && r.v.m.placements && r.v.d.nPlacements == (1 << (r.pieces - 1)) - 1, r.name + ": the other placements of the pieces without basepoint give the same numbers (" + r.v.d.nPlacements + " others)");
            check(r.toJson().contains("\"route\":\"product\",\"placements_agree\":true,\"cube_agree\":true"), r.name + ": flags " + r.toJson());
        }
        // a line that must be rejected carries an error field
        try {
            PD.parseLink("bad = PD[X[2,0,3,1],X[1,3,0,2]] ; COMPONENTS[[0,1],[2,3]] ; BASE 9");
            check(false, "a bad line was accepted");
        } catch (IllegalArgumentException e) {
            Link.Res r = new Link.Res();
            r.name = "bad";
            r.error = e.toString();
            check(r.toJson().startsWith("{\"name\":\"bad\",\"error\":"), "error line: " + r.toJson());
        }
    }

    public static void main(String[] args) throws Exception {
        algebraic();
        stage4Algebraic();
        stage4Diagrams();
        stage4Links();
        if (args.length > 0) KnotTests.run(args);
        System.out.println("self-test: " + passed + " checks passed, " + failed + " failed");
        if (failed > 0) System.exit(1);
    }
}
