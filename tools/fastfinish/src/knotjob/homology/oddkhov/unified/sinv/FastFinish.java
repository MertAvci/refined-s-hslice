package knotjob.homology.oddkhov.unified.sinv;

import java.io.BufferedReader;
import java.io.FileReader;
import java.io.IOException;
import java.math.BigInteger;
import java.util.ArrayList;
import java.util.List;
import java.util.concurrent.CountDownLatch;
import java.util.function.Function;
import knotjob.AbortInfo;
import knotjob.dialogs.DialogWrap;
import knotjob.homology.Arrow;
import knotjob.homology.Generator;
import knotjob.homology.evenkhov.EvenArrow;
import knotjob.homology.evenkhov.EvenGenerator;
import knotjob.homology.evenkhov.sinv.GradedComplex;
import knotjob.homology.oddkhov.unified.UnifiedChainComplex;
import knotjob.homology.oddkhov.unified.UnifiedGenerator;
import knotjob.rings.BigInt;
import knotjob.rings.ModN;
import knotjob.rings.Ring;

/**
 * Runs the last step of KnotJob's -scr computation (CompleteSInvariant.lipSarkize: getChanger, the graded invariant,
 * then CompleteChanger.completeInvariant) on a complex written by Dump.java, over a chosen ring, using KnotJob's own
 * classes. getChanger is copied from CompleteSInvariant (same generator and arrow order).
 *
 *   exact : BigInt, exactly what KnotJob does (slow when the integers grow).
 *   p2    : 2-adic (PAdic, p = 2) for everything.
 *   auto  : the graded invariant over the p-adics for p = 2 and every odd prime p < 212, combined into the integral
 *           one (each entry of the graded invariant is the order of a graded group; an entry is nontrivial iff some
 *           prime divides it, so the integral number of entries is the largest p-local number); then
 *           completeInvariant 2-adically with that integral anchor.
 *
 * Usage: FastFinish MODE DUMP...   (one output line per dump)
 */
public class FastFinish {

    static final class G {
        final int h, q;
        final int[] bot;
        final BigInteger[] a, b;   // arrow value a + b*xi (BigIntXi)

        G(int h, int q, int n) {
            this.h = h;
            this.q = q;
            bot = new int[n];
            a = new BigInteger[n];
            b = new BigInteger[n];
        }
    }

    static boolean mirror, reduce;
    static List<List<G>> levels;

    static void read(String file) throws IOException {
        levels = new ArrayList<>();
        try (BufferedReader r = new BufferedReader(new FileReader(file), 1 << 20)) {
            String[] head = r.readLine().split(" ");
            if (!head[0].equals("KJDUMP")) throw new IOException("not a dump: " + file);
            mirror = Boolean.parseBoolean(head[2].substring("mirror=".length()));
            reduce = Boolean.parseBoolean(head[3].substring("reduce=".length()));
            int nl = Integer.parseInt(head[4].substring("levels=".length()));
            for (int k = 0; k < nl; k++) {
                String[] l = r.readLine().split(" ");
                int n = Integer.parseInt(l[2]);
                List<G> gens = new ArrayList<>(n);
                for (int j = 0; j < n; j++) {
                    String[] g = r.readLine().split(" ");
                    int na = Integer.parseInt(g[3]);
                    G gen = new G(Integer.parseInt(g[1]), Integer.parseInt(g[2]), na);
                    for (int i = 0; i < na; i++) {
                        String[] ar = r.readLine().split(" ");
                        gen.bot[i] = Integer.parseInt(ar[1]);
                        gen.a[i] = new BigInteger(ar[2], 16);
                        gen.b[i] = new BigInteger(ar[3], 16);
                    }
                    gens.add(gen);
                }
                levels.add(gens);
            }
            if (!"END".equals(r.readLine())) throw new IOException("dump is truncated: " + file);
        }
    }

    // Copy of CompleteSInvariant.getChanger, generic in the ring R.
    static <R extends Ring<R>> CompleteChanger<R, ModN> changer(R unt, Function<BigInteger, R> conv,
            DialogWrap frame, AbortInfo abInf) {
        int stage = mirror ? 4 : 0;
        ArrayList<ArrayList<Generator<R>>> grGens = new ArrayList<>();
        ArrayList<ArrayList<Generator<R>>> bnGens = new ArrayList<>();
        ArrayList<ArrayList<Generator<R>>> odGens = new ArrayList<>();
        ArrayList<ArrayList<Generator<R>>> btGens = new ArrayList<>();
        for (int k = 0; k < levels.size(); k++) {
            grGens.add(new ArrayList<>());
            bnGens.add(new ArrayList<>());
            odGens.add(new ArrayList<>());
            btGens.add(new ArrayList<>());
            for (G gen : levels.get(k)) {
                EvenGenerator<R> grGen = new EvenGenerator<R>(0, gen.h, gen.q);
                UnifiedGenerator<R> bnGen = new UnifiedGenerator<R>(gen.h, gen.q);
                UnifiedGenerator<R> odGen = new UnifiedGenerator<R>(gen.h, gen.q);
                UnifiedGenerator<R> btGen = new UnifiedGenerator<R>(gen.h, gen.q);
                grGens.get(k).add(grGen);
                bnGens.get(k).add(bnGen);
                odGens.get(k).add(odGen);
                btGens.get(k).add(btGen);
                for (int j = 0; j < gen.bot.length; j++) {
                    int p = gen.bot[j];
                    R valEv = conv.apply(gen.a[j].add(gen.b[j]));            // BigIntXi.reduction(true)
                    createEvenArrow((EvenGenerator<R>) grGens.get(k - 1).get(p), grGen, valEv);
                    createArrow(bnGens.get(k - 1).get(p), bnGen, valEv);
                    createArrow(btGens.get(k - 1).get(p), btGen, valEv);
                    if (levels.get(k - 1).get(p).q == gen.q) {
                        R valOd = conv.apply(gen.a[j].subtract(gen.b[j]));   // BigIntXi.reduction(false)
                        createArrow(odGens.get(k - 1).get(p), odGen, valOd);
                    }
                }
                createInOutArrow(odGen, btGen, unt);
            }
        }
        UnifiedChainComplex<R> bnComplex = new UnifiedChainComplex<R>(bnGens, unt, reduce, false, frame, abInf);
        UnifiedChainComplex<R> odComplex = new UnifiedChainComplex<R>(odGens, unt, reduce, false, frame, abInf);
        UnifiedChainComplex<R> btComplex = new UnifiedChainComplex<R>(btGens, unt, reduce, false, frame, abInf);
        GradedComplex<R> grComplex = new GradedComplex<R>(grGens, unt, frame, abInf);
        return new CompleteChanger<R, ModN>(stage, grComplex, bnComplex, odComplex, btComplex,
                unt, new ModN(1, 2), reduce, false, frame, abInf);
    }

    // Only the graded complex of getChanger (same generators, same arrows, same order): enough for the graded
    // invariant, a quarter of the work.
    static <R extends Ring<R>> GradedComplex<R> gradedComplex(R unt, Function<BigInteger, R> conv, DialogWrap frame,
            AbortInfo abInf) {
        ArrayList<ArrayList<Generator<R>>> grGens = new ArrayList<>();
        for (int k = 0; k < levels.size(); k++) {
            grGens.add(new ArrayList<>());
            for (G gen : levels.get(k)) {
                EvenGenerator<R> grGen = new EvenGenerator<R>(0, gen.h, gen.q);
                grGens.get(k).add(grGen);
                for (int j = 0; j < gen.bot.length; j++)
                    createEvenArrow((EvenGenerator<R>) grGens.get(k - 1).get(gen.bot[j]), grGen,
                            conv.apply(gen.a[j].add(gen.b[j])));
            }
        }
        return new GradedComplex<R>(grGens, unt, frame, abInf);
    }

    static <R extends Ring<R>> void createInOutArrow(UnifiedGenerator<R> oGen, UnifiedGenerator<R> iGen, R val) {
        Arrow<R> arrow = new Arrow<R>(oGen, iGen, val);
        oGen.addOutArrow(arrow);
        iGen.addInArrow(arrow);
    }

    static <R extends Ring<R>> void createEvenArrow(EvenGenerator<R> bGen, EvenGenerator<R> tGen, R val) {
        if (val.isZero()) return;
        EvenArrow<R> arrow = new EvenArrow<R>(bGen, tGen);
        arrow.setValue(val);
        bGen.addBotArrow(arrow);
        tGen.addTopArrow(arrow);
    }

    static <R extends Ring<R>> void createArrow(Generator<R> bGen, Generator<R> tGen, R val) {
        if (val.isZero()) return;
        Arrow<R> arrow = new Arrow<R>(bGen, tGen, val);
        bGen.addBotArrow(arrow);
        tGen.addTopArrow(arrow);
    }

    // Copies of CompleteSInvariant.gradedInfo / kommas: {s, anchor}, anchor = s - 2*(number of entries).
    static int[] gradedInfo(String str) {
        int[] grd = new int[2];
        int k = str.indexOf("(");
        if (k < 0) {
            grd[0] = Integer.parseInt(str);
            grd[1] = grd[0];
        } else {
            grd[0] = Integer.parseInt(str.substring(0, k - 1));
            int p = 0;
            for (int i = 1; i < str.length(); i++) if (str.charAt(i) == ',') p++;
            grd[1] = grd[0] - 2 * p - 2;
        }
        return grd;
    }

    static int entries(String grI) {
        int[] g = gradedInfo(grI);
        return (g[0] - g[1]) / 2;
    }

    // Precision cap (in p-adic digits) for prime p: the input entries are exact integers; carry at least twice their
    // largest p-adic valuation plus a margin, and at least ~256 bits.
    static PPrec.Ctx ctx(int p) {
        BigInteger bp = BigInteger.valueOf(p);
        int vin = 0;
        for (List<G> lev : levels)
            for (G g : lev)
                for (int j = 0; j < g.bot.length; j++)
                    for (BigInteger v : new BigInteger[] {g.a[j].add(g.b[j]), g.a[j].subtract(g.b[j])}) {
                        if (v.signum() == 0) continue;
                        int e = 0;
                        if (p == 2) e = v.getLowestSetBit();
                        else
                            while (v.mod(bp).signum() == 0) {
                                v = v.divide(bp);
                                e++;
                            }
                        vin = Math.max(vin, e);
                    }
        int minDigits = (int) Math.ceil(256 / (Math.log(p) / Math.log(2)));
        return new PPrec.Ctx(p, Math.max(2 * vin + 32, minDigits));
    }

    static List<Integer> oddPrimes(int below) {
        List<Integer> ps = new ArrayList<>();
        for (int n = 3; n < below; n += 2) {
            boolean prime = true;
            for (int d = 3; d * d <= n; d += 2) if (n % d == 0) prime = false;
            if (prime) ps.add(n);
        }
        return ps;
    }

    public static void main(String[] args) throws Exception {
        String mode = args[0];
        DialogWrap frame = new DialogWrap(new CountDownLatch(1), null);
        for (int f = 1; f < args.length; f++) {
            long t0 = System.currentTimeMillis();
            read(args[f]);
            int red = reduce ? 0 : 1;
            String grI, extra = "";
            int[] gr;
            Integer comp;
            if (mode.equals("exact")) {
                CompleteChanger<BigInt, ModN> ch = changer(new BigInt(BigInteger.ONE), BigInt::new, frame,
                        frame.getAbortInfo());
                grI = ch.gradedInvariant();
                gr = gradedInfo(grI);
                comp = ch.completeInvariant(gr[1] + red);
            } else if (mode.equals("odd") || mode.startsWith("odd=")) {   // only the odd-prime check of the graded invariant
                StringBuilder hits = new StringBuilder();
                long minZero = Long.MAX_VALUE, maxVal = 0;
                String g = "";
                List<Integer> primes = oddPrimes(212);
                if (mode.startsWith("odd=")) {   // e.g. odd=3,5,7
                    primes = new ArrayList<>();
                    for (String x : mode.substring(4).split(",")) primes.add(Integer.parseInt(x));
                }
                for (int p : primes) {
                    PPrec.Ctx z = ctx(p);
                    GradedComplex<PPrec> gc = gradedComplex(z.of(BigInteger.ONE), z::of, frame, frame.getAbortInfo());
                    gc.smithNormalizeZero();
                    g = gc.getGrading();
                    if (entries(g) > 0) hits.append(' ').append(p).append(':').append(g);
                    minZero = Math.min(minZero, z.minZeroPrec);
                    maxVal = Math.max(maxVal, z.maxNonzeroVal);
                    System.err.println("p = " + p + ": graded " + g + " (" + (System.currentTimeMillis() - t0) / 1000 + " s)");
                }
                System.out.println(args[f] + " | " + mode + " | mirror=" + mirror + " | graded (last prime) " + g
                        + " | primes with nontrivial entries:" + (hits.length() == 0 ? " none" : hits)
                        + " | min precision at a zero " + minZero + ", max valuation of a nonzero " + maxVal + " | "
                        + (System.currentTimeMillis() - t0) + " ms");
                continue;
            } else if (mode.equals("p2") || mode.equals("auto")) {
                int oddMax = 0;
                long oddMinZero = Long.MAX_VALUE, oddMaxVal = 0;
                StringBuilder hits = new StringBuilder();
                if (mode.equals("auto")) {
                    for (int p : oddPrimes(212)) {
                        PPrec.Ctx z = ctx(p);
                        GradedComplex<PPrec> gc = gradedComplex(z.of(BigInteger.ONE), z::of, frame, frame.getAbortInfo());
                        gc.smithNormalizeZero();
                        String g = gc.getGrading();
                        int e = entries(g);
                        if (e > 0) hits.append(' ').append(p).append(':').append(g);
                        oddMax = Math.max(oddMax, e);
                        oddMinZero = Math.min(oddMinZero, z.minZeroPrec);
                        oddMaxVal = Math.max(oddMaxVal, z.maxNonzeroVal);
                    }
                    extra = " | odd primes < 212 with nontrivial entries:" + (hits.length() == 0 ? " none" : hits)
                            + " (min precision at a zero " + (oddMinZero == Long.MAX_VALUE ? "none" : oddMinZero)
                            + ", max valuation of a nonzero " + oddMaxVal + ")";
                }
                PPrec.Ctx z = ctx(2);
                CompleteChanger<PPrec, ModN> ch = changer(z.of(BigInteger.ONE), z::of, frame, frame.getAbortInfo());
                grI = ch.gradedInvariant();
                gr = gradedInfo(grI);
                gr[1] = gr[0] - 2 * Math.max(entries(grI), oddMax);
                comp = ch.completeInvariant(gr[1] + red);
                extra = " | 2-adic: " + z.stats() + extra;
            } else throw new IllegalArgumentException("mode must be exact, p2 or auto");
            Integer value = comp == null ? null : comp - red;
            System.out.println(args[f] + " | " + mode + " | mirror=" + mirror + " | graded " + grI + " | s=" + gr[0]
                    + " anchor=" + gr[1] + " | value " + value + " (printed as " + (value == null ? null
                    : (mirror ? "second slot " + (-value) : "first slot " + value)) + ")" + extra + " | "
                    + (System.currentTimeMillis() - t0) + " ms");
        }
    }
}
