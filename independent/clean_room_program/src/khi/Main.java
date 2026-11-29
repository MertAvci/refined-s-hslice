package khi;

import java.io.BufferedReader;
import java.io.FileReader;
import java.io.PrintStream;
import java.util.ArrayList;
import java.util.List;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;

/**
 * Command line: java -jar khi.jar [options] input.txt > out.jsonl
 * The input file holds knot lines "name = PD[...]" (stages 1 to 3 and the stage-4 fields of knots) or link lines
 * "NAME = PD[...] ; COMPONENTS[[...],...] ; BASE e" (stage 4).
 */
public final class Main {
    /** what the main loop needs from one input line */
    private static final class Line {
        String name, json, info = "";
        List<String> warnings = new ArrayList<>(), reports = new ArrayList<>();
        long millis;
        boolean link, error, product, xyDiffer, placementsDiffer, cubeChecked, cubeDiffer;
        int wDiffer, oddMattersW, oddMattersValue;
    }

    public static void main(String[] args) throws Exception {
        Knot.Options opt = new Knot.Options();
        Link.Options lopt = new Link.Options();
        opt.stages = 3;
        int threads = Math.max(1, Runtime.getRuntime().availableProcessors() - 2);
        String file = null, only = null, logFile = null;
        for (String a : args) {
            if (a.startsWith("--threads=")) threads = Integer.parseInt(a.substring(10));
            else if (a.startsWith("--stages=")) opt.stages = Integer.parseInt(a.substring(9));
            else if (a.startsWith("--knot=")) only = a.substring(7);
            else if (a.startsWith("--name=")) only = a.substring(7);
            else if (a.startsWith("--log=")) logFile = a.substring(6);
            else if (a.equals("--deep")) { opt.deep = true; lopt.deep = true; }
            else if (a.equals("--unreduced-check")) opt.unreduced = true;
            else if (a.startsWith("--no-cancel-max=")) { opt.noCancelMax = Integer.parseInt(a.substring(16)); lopt.noCancelMax = opt.noCancelMax; }
            else if (a.equals("--no-checks")) { opt.checks = false; lopt.checks = false; }
            else if (a.equals("--quotient")) opt.quotient = true;
            else if (a.startsWith("--cube-ref-max=")) lopt.cubeRefMax = Integer.parseInt(a.substring(15));
            else if (a.startsWith("--cube-ref-gens=")) lopt.cubeRefGens = Long.parseLong(a.substring(16));
            else if (a.startsWith("--")) { System.err.println("unknown option " + a); System.exit(2); }
            else file = a;
        }
        if (file == null) {
            System.err.println("usage: java -jar khi.jar [--threads=N] [--stages=1|2|3] [--name=NAME] [--log=FILE] [--deep] [--unreduced-check] [--no-cancel-max=N] [--no-checks]"
                    + " [--quotient] [--cube-ref-max=N] [--cube-ref-gens=N] input.txt > out.jsonl");
            System.exit(2);
        }
        ArrayList<String> lines = new ArrayList<>();
        try (BufferedReader br = new BufferedReader(new FileReader(file))) {
            String l;
            while ((l = br.readLine()) != null) {
                l = l.trim();
                if (l.isEmpty() || l.startsWith("#")) continue;
                if (only != null && !l.substring(0, Math.max(0, l.indexOf('='))).trim().equals(only)) continue;
                lines.add(l);
            }
        }
        // large diagrams need much more memory per line: fewer of them at a time
        long heapMb = Runtime.getRuntime().maxMemory() >> 20;
        PrintStream log = logFile != null ? new PrintStream(logFile) : System.err;
        ExecutorService pool = Executors.newFixedThreadPool(threads);
        java.util.concurrent.Semaphore mem = new java.util.concurrent.Semaphore((int) Math.min(heapMb, Integer.MAX_VALUE));
        ArrayList<Future<Line>> futs = new ArrayList<>();
        final Knot.Options fopt = opt;
        final Link.Options flopt = lopt;
        final Link.PieceCache cache = new Link.PieceCache();
        for (String l : lines) {
            futs.add(pool.submit(() -> {
                int need = 0;
                Line out = new Line();
                out.name = l.substring(0, Math.max(0, l.indexOf('='))).trim();
                out.link = PD.isLinkLine(l);
                try {
                    if (!out.link) {
                        PD pd = PD.parse(l);
                        Cube cube = new Cube(pd);
                        // memory of the sparse complexes of one knot: about 1 kB per unreduced generator (measured: below
                        // 0.85 kB). The dense algebra on the small complexes is not counted.
                        need = (int) Math.min(heapMb, 32 + Link.generators(cube) * 1000 / (1 << 20));
                        mem.acquire(need);
                        Knot.Res r = Knot.compute(cube, fopt);
                        out.json = r.toJson();
                        out.warnings = r.warnings;
                        out.reports = r.reports;
                        out.info = r.info.toString();
                        out.millis = r.millis;
                        out.wDiffer = r.wDiffer; out.oddMattersW = r.oddMattersW; out.oddMattersValue = r.oddMattersValue;
                    } else {
                        PD pd = PD.parseLink(l);
                        // the largest cube that this line builds: a piece (product route) or the whole diagram
                        long gens = 0;
                        if (pd.npieces > 1) for (int q = 0; q < pd.npieces; q++) gens = Math.max(gens, Link.generators(new Cube(pd.piece(q))));
                        boolean whole = pd.npieces == 1 || pd.n <= flopt.cubeRefMax;
                        if (whole || (flopt.cubeRefGens > 0 && pd.n <= 22)) {
                            long g = Link.generators(new Cube(pd));
                            if (whole || g <= flopt.cubeRefGens) gens = Math.max(gens, g);
                        }
                        need = (int) Math.min(heapMb, 32 + gens * 1300 / (1 << 20));
                        mem.acquire(need);
                        Link.Res r = Link.compute(pd, flopt, cache);
                        out.json = r.toJson();
                        out.warnings = r.warnings;
                        out.reports = r.reports;
                        out.info = r.info.toString();
                        out.millis = r.millis;
                        out.product = "product".equals(r.route);
                        out.xyDiffer = !(r.v.xyHomology && r.v.d.xy && r.v.m.xy);
                        out.placementsDiffer = r.pieces > 1 && !(r.v.d.placements && r.v.m.placements);
                        out.cubeChecked = r.cubeAgree != null;
                        out.cubeDiffer = r.cubeAgree != null && !r.cubeAgree;
                    }
                } catch (Throwable t) {
                    // one failing line (bad input, out of memory, a failed consistency check) must not stop the others
                    out.error = true;
                    out.warnings = new ArrayList<>();
                    out.warnings.add("computation failed: " + t);
                    if (out.link) {
                        Link.Res r = new Link.Res();
                        r.name = out.name;
                        r.error = t.toString();
                        out.json = r.toJson();
                    } else {
                        Knot.Res r = new Knot.Res();
                        r.name = out.name;
                        r.error = t.toString();
                        out.json = r.toJson();
                    }
                } finally {
                    mem.release(need);
                }
                return out;
            }));
        }
        int warn = 0, rep = 0, done = 0, wxy = 0, oddW = 0, oddV = 0, links = 0, errors = 0, product = 0, xyDiffer = 0, placeDiffer = 0, cubeChecked = 0, cubeDiffer = 0;
        long t0 = System.currentTimeMillis();
        try {
            for (Future<Line> f : futs) {
                Line r = f.get();
                System.out.println(r.json);
                done++;
                wxy += r.wDiffer; oddW += r.oddMattersW; oddV += r.oddMattersValue;
                if (r.link) links++;
                if (r.error) errors++;
                if (r.product) product++;
                if (r.xyDiffer) xyDiffer++;
                if (r.placementsDiffer) placeDiffer++;
                if (r.cubeChecked) cubeChecked++;
                if (r.cubeDiffer) cubeDiffer++;
                for (String w : r.warnings) { log.println("WARNING " + r.name + ": " + w); warn++; }
                for (String w : r.reports) { log.println("REPORT " + r.name + ": " + w); rep++; }
                log.println(r.name + " " + r.millis + " ms" + r.info);
                if (done % 100 == 0) log.println("... " + done + "/" + futs.size() + " lines, " + (System.currentTimeMillis() - t0) / 1000 + " s");
            }
        } finally {
            pool.shutdownNow();
        }
        if (fopt.stages >= 3 && links < done)
            log.println("triples (K and mirror) with W_q differing between type X and type Y: " + wxy
                    + "; with W_q differing between the odd and the even complex: " + oddW
                    + "; where the even complex in place of the odd one changes s~c or s~o: " + oddV);
        if (links > 0)
            log.println("links: " + links + " lines; errors: " + errors + "; product route: " + product + "; also on the explicit cube: " + cubeChecked
                    + ", of which disagreeing: " + cubeDiffer + "; type X and type Y differ: " + xyDiffer + "; placements differ: " + placeDiffer);
        log.println("done: " + done + " lines, " + warn + " warnings, " + rep + " reports, " + (System.currentTimeMillis() - t0) / 1000 + " s");
        log.flush();
        System.out.flush();
        if (warn > 0) System.exit(1);
    }
}
