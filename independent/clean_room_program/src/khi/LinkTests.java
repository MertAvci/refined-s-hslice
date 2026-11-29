package khi;

import java.io.BufferedReader;
import java.io.FileReader;
import java.util.ArrayList;
import java.util.Random;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;

/**
 * Stage 4, check 3: invariance tests on link diagrams. Arguments: links.txt [maxCrossings [threads]].
 * For every line with at most maxCrossings crossings the four homologies and the six numbers must be the same for
 *   - a diagram with a Reidemeister I kink;
 *   - a diagram with a Reidemeister II finger inside one piece;
 *   - for a split diagram: a Reidemeister II move between the two pieces (the result is connected);
 *   - the basepoint moved to another edge of its component;
 *   - the diagram seen from the other side;
 *   - every component reversed;
 *   - reversed crossing arrows, and forced big-integer arithmetic;
 * and the mirror diagram must give the mirrored numbers. Failures are reported; nothing is adjusted.
 */
final class LinkTests {
    private LinkTests() { }

    private static final Object LOCK = new Object();

    private static void same(Link.Res r, String inv, String what) {
        synchronized (LOCK) {
            SelfTest.check(r.warnings.isEmpty(), what + ": warnings " + r.warnings);
            SelfTest.check(r.reports.isEmpty(), what + ": reports " + r.reports);
            SelfTest.eq(r.invariants(), inv, what);
        }
    }

    private static void one(PD pd, Link.PieceCache cache, long seed, StringBuilder out) {
        Random rnd = new Random(seed);
        Link.Options o = new Link.Options();
        Link.Res base = Link.compute(pd, o, cache);
        String inv = base.invariants();
        synchronized (LOCK) {
            SelfTest.check(base.warnings.isEmpty(), pd.name + ": warnings " + base.warnings);
            SelfTest.check(base.reports.isEmpty(), pd.name + ": reports " + base.reports);
        }
        int m = 2 * pd.n;
        PD kink = pd.r1(rnd.nextInt(m), rnd.nextInt(4));
        same(Link.compute(kink, o, cache), inv, pd.name + ": Reidemeister I (" + kink.name + ")");
        PD fing = null;
        for (int tries = 0; tries < 400 && fing == null; tries++) {
            int e = rnd.nextInt(m), f = rnd.nextInt(m);
            if (e != f && pd.pieceOfEdge[e] == pd.pieceOfEdge[f]) fing = pd.r2(e, f, rnd.nextBoolean());
        }
        if (fing != null) same(Link.compute(fing, o, cache), inv, pd.name + ": Reidemeister II inside a piece (" + fing.name + ")");
        else synchronized (LOCK) { SelfTest.check(false, pd.name + ": no Reidemeister II move found"); }
        if (pd.npieces > 1) {
            int e, f;
            do { e = rnd.nextInt(m); f = rnd.nextInt(m); } while (pd.pieceOfEdge[e] == pd.pieceOfEdge[f]);
            PD join = pd.r2Between(e, f, rnd.nextBoolean(), rnd.nextBoolean(), rnd.nextBoolean());
            same(Link.compute(join, o, cache), inv, pd.name + ": Reidemeister II between the pieces (" + join.name + ", connected: " + (join.npieces == 1) + ")");
        }
        int c = pd.comp[pd.base], len = pd.hi[c] - pd.lo[c] + 1;
        if (len > 1) {
            int nb = pd.lo[c] + (pd.base - pd.lo[c] + 1 + rnd.nextInt(len - 1)) % len;
            same(Link.compute(pd.withBase(nb), o, cache), inv, pd.name + ": basepoint moved from edge " + pd.base + " to edge " + nb);
        }
        same(Link.compute(pd.otherSide(), o, cache), inv, pd.name + ": seen from the other side");
        same(Link.compute(pd.reverse(), o, cache), inv, pd.name + ": every component reversed");
        Link.Options oa = new Link.Options();
        oa.arrowMask = rnd.nextLong();
        same(Link.compute(pd, oa, cache), inv, pd.name + ": reversed arrows");
        Link.Options ob = new Link.Options();
        ob.limit = 1;
        same(Link.compute(pd, ob, cache), inv, pd.name + ": forced BigInteger arithmetic");
        // the mirror from another diagram of it, so that nothing is recomputed verbatim
        Link.Res mir = Link.compute(pd.mirror().otherSide(), o, cache);
        synchronized (LOCK) {
            SelfTest.check(mir.warnings.isEmpty(), pd.name + ": mirror: warnings " + mir.warnings);
            SelfTest.eq(mir.v.numbers(), base.v.m.values() + " mirror: " + base.v.d.values(), pd.name + ": the mirror diagram gives the mirrored numbers");
            out.append("    ").append(pd.name).append(" (").append(pd.n).append(" crossings, ").append(pd.npieces > 1 ? "split" : "connected").append("): ok\n");
        }
    }

    public static void main(String[] args) throws Exception {
        int maxN = args.length > 1 ? Integer.parseInt(args[1]) : 12;
        int threads = args.length > 2 ? Integer.parseInt(args[2]) : 4;
        ArrayList<PD> pds = new ArrayList<>();
        try (BufferedReader br = new BufferedReader(new FileReader(args[0]))) {
            String l;
            while ((l = br.readLine()) != null) {
                l = l.trim();
                if (l.isEmpty()) continue;
                PD pd = PD.parseLink(l);
                if (pd.n <= maxN) pds.add(pd);
            }
        }
        Link.PieceCache cache = new Link.PieceCache();
        ExecutorService pool = Executors.newFixedThreadPool(threads);
        ArrayList<Future<?>> futs = new ArrayList<>();
        StringBuilder out = new StringBuilder();
        long seed = 20261128L;
        for (PD pd : pds) {
            final long s = seed++;
            futs.add(pool.submit(() -> {
                try {
                    one(pd, cache, s, out);
                } catch (Throwable t) {
                    synchronized (LOCK) { SelfTest.check(false, pd.name + ": " + t); }
                }
            }));
        }
        int done = 0;
        for (Future<?> f : futs) {
            f.get();
            if (++done % 10 == 0) System.out.println("... " + done + "/" + pds.size() + " links tested (" + SelfTest.failed + " failures)");
        }
        pool.shutdownNow();
        System.out.print(out);
        System.out.println("link tests: " + pds.size() + " lines with at most " + maxN + " crossings; " + SelfTest.passed + " checks passed, " + SelfTest.failed + " failed");
        if (SelfTest.failed > 0) System.exit(1);
    }
}
