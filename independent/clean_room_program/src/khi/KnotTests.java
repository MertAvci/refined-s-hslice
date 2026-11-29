package khi;

import java.io.BufferedReader;
import java.io.FileReader;
import java.util.ArrayList;
import java.util.Random;

/**
 * Self-tests on knot diagrams. Arguments: knots.txt [maxCrossings [maxNoCancel [every]]].
 * For every "every"-th knot with at most maxCrossings crossings:
 *   - the full computation with the deep checks and the unreduced check of [DLS] Thm 6.3 gives no warning;
 *   - the same invariants come out for another basepoint, the reversed orientation, the diagram seen from the other
 *     side, a diagram with a Reidemeister I kink, a diagram with a Reidemeister II finger, reversed crossing arrows,
 *     and with big-integer arithmetic forced;
 *   - the mirror diagram gives the mirrored values;
 *   - one crossing change moves s, s~c and s~o by at most 2 ([DLS] Lemma 6.10);
 *   - K # mirror(K) gives 0 for every invariant (small knots; [DLS] Thm 3.8);
 *   - up to maxNoCancel crossings: the stage-3 procedure without any cancellation gives the same values.
 */
final class KnotTests {
    private KnotTests() { }

    private static Knot.Res run(PD pd, Knot.Options o, String what) {
        Knot.Res r = Knot.compute(pd, o);
        SelfTest.check(r.warnings.isEmpty(), what + " " + pd.name + ": warnings " + r.warnings);
        return r;
    }

    private static Knot.Options opts() {
        Knot.Options o = new Knot.Options();
        o.stages = 3;
        return o;
    }

    static void run(String[] args) throws Exception {
        int maxN = args.length > 1 ? Integer.parseInt(args[1]) : 9;
        int maxRaw = args.length > 2 ? Integer.parseInt(args[2]) : 7;
        int every = args.length > 3 ? Integer.parseInt(args[3]) : 1;
        ArrayList<PD> pds = new ArrayList<>();
        try (BufferedReader br = new BufferedReader(new FileReader(args[0]))) {
            String l;
            int c = 0;
            while ((l = br.readLine()) != null) {
                l = l.trim();
                if (l.isEmpty()) continue;
                PD pd = PD.parse(l);
                if (pd.n <= maxN && (c++ % every) == 0) pds.add(pd);
            }
        }
        Random rnd = new Random(20261127L);
        int count = 0, oddW = 0, oddV = 0;
        PD trefoil = null;
        int trefoilS = 0;
        for (PD pd : pds) if (pd.n == 3) { trefoil = pd; trefoilS = Knot.compute(pd, opts()).s[0]; break; }
        for (PD pd : pds) {
            Knot.Options full = opts();
            full.deep = true;
            full.unreduced = true;
            full.noCancelMax = maxRaw;
            Knot.Res base = run(pd, full, "full checks");
            String inv = base.invariants();

            Knot.Options o = opts();
            int m = 2 * pd.n;
            SelfTest.eq(run(pd.shift(1 + rnd.nextInt(m - 1)), o, "basepoint").invariants(), inv, pd.name + ": another basepoint");
            SelfTest.eq(run(pd.reverse(), o, "reverse").invariants(), inv, pd.name + ": reversed orientation");
            SelfTest.eq(run(pd.otherSide(), o, "other side").invariants(), inv, pd.name + ": seen from the other side");
            PD kink = pd.r1(rnd.nextInt(m), rnd.nextInt(4));
            SelfTest.eq(run(kink, o, "R1").invariants(), inv, pd.name + ": Reidemeister I (" + kink.name + ")");
            PD fing = null;
            for (int tries = 0; tries < 200 && fing == null; tries++) fing = pd.r2(rnd.nextInt(m), rnd.nextInt(m), rnd.nextBoolean());
            if (fing != null) SelfTest.eq(run(fing, o, "R2").invariants(), inv, pd.name + ": Reidemeister II (" + fing.name + ")");
            else SelfTest.check(false, pd.name + ": no Reidemeister II move found");
            Knot.Options oa = opts();
            oa.arrowMask = rnd.nextLong();
            SelfTest.eq(run(pd, oa, "arrows").invariants(), inv, pd.name + ": reversed arrows");
            Knot.Options ob = opts();
            ob.limit = 1;
            SelfTest.eq(run(pd, ob, "big integers").invariants(), inv, pd.name + ": forced BigInteger arithmetic");

            // the mirror from another diagram of it (moved basepoint, seen from the other side), so that nothing is recomputed verbatim
            Knot.Res mir = run(pd.mirror().otherSide().shift(1 + rnd.nextInt(m - 1)), o, "mirror");
            oddW += base.oddMattersW;
            oddV += base.oddMattersValue;
            SelfTest.check(mir.scK.equals(base.scM) && mir.scM.equals(base.scK) && mir.soK.equals(base.soM) && mir.soM.equals(base.soK)
                    && mir.sZK.equals(base.sZM) && mir.sZM.equals(base.sZK) && mir.s[0] == -base.s[0] && mir.s[1] == -base.s[1] && mir.s[2] == -base.s[2],
                    pd.name + ": mirror diagram gives mirrored values");

            int k = rnd.nextInt(pd.n);
            Knot.Options oc = opts();
            oc.checks = true;
            Knot.Res cc = run(pd.changeCrossing(k), oc, "crossing change");   // another knot, with all its own checks
            boolean near = Math.abs(cc.scK - base.scK) <= 2 && Math.abs(cc.soK - base.soK) <= 2 && Math.abs(cc.scM - base.scM) <= 2 && Math.abs(cc.soM - base.soM) <= 2;
            for (int i = 0; i < 3; i++) near &= Math.abs(cc.s[i] - base.s[i]) <= 2;
            SelfTest.check(near, pd.name + ": crossing change " + k + " moves an invariant by more than 2");

            if (pd.n <= 6) {
                Knot.Res sum = run(pd.connectedSum(pd.mirror()), o, "sum with the mirror");
                boolean zero = sum.s[0] == 0 && sum.s[1] == 0 && sum.s[2] == 0 && sum.scK == 0 && sum.scM == 0 && sum.soK == 0 && sum.soM == 0 && sum.sZK == 0 && sum.sZM == 0;
                SelfTest.check(zero, pd.name + " # mirror: not all invariants vanish: " + sum.invariants().replaceAll("\"kh.*?\\]\\],", ""));
            }
            // [DLS] Thm 3.8 and Prop. 6.30: a connected sum with an alternating knot A shifts every invariant by s(A).
            // Tested with the trefoil on the knots whose s~c or s~o is not s (they are the interesting ones).
            boolean special = base.scK != base.s[0] || base.scM != -base.s[0] || base.soK != base.s[1] || base.soM != -base.s[1];
            if (special && pd.n <= 10 && trefoil != null) {
                Knot.Res sum = run(pd.connectedSum(trefoil), o, "sum with the trefoil");
                int sh = trefoilS;
                boolean ok = sum.warnings.isEmpty() && sum.scK == base.scK + sh && sum.scM == base.scM - sh && sum.soK == base.soK + sh && sum.soM == base.soM - sh
                        && sum.sZK == base.sZK + sh && sum.sZM == base.sZM - sh && sum.s[0] == base.s[0] + sh && sum.s[1] == base.s[1] + sh && sum.s[2] == base.s[2] + sh;
                SelfTest.check(ok, pd.name + " # trefoil: invariants are not shifted by s(trefoil): " + sum.invariants().replaceAll("\"kh.*?\\]\\],", "") + " " + sum.warnings);
                System.out.println("    " + pd.name + ": sc " + base.scK + "/" + base.scM + ", so " + base.soK + "/" + base.soM + ", s " + base.s[0] + "; sum with the trefoil: sc " + sum.scK + "/" + sum.scM + ", so " + sum.soK + "/" + sum.soM + ", s " + sum.s[0]);
            }
            count++;
            if (count % 20 == 0) System.out.println("... " + count + "/" + pds.size() + " knots tested (" + SelfTest.failed + " failures)");
        }
        System.out.println("knot tests: " + count + " knots; triples where the odd complex gives other W_q than the even one: " + oddW
                + "; where the even complex in place of the odd one would change s~c or s~o: " + oddV);
    }
}
