package knotjob.homology.oddkhov.unified.sinv;

import java.io.BufferedWriter;
import java.io.FileWriter;
import java.io.PrintWriter;
import java.lang.reflect.Field;
import java.math.BigInteger;
import java.util.ArrayList;
import java.util.IdentityHashMap;
import knotjob.homology.Arrow;
import knotjob.homology.Generator;
import knotjob.homology.QGenerator;
import knotjob.rings.BigIntXi;

/**
 * In-process twin of Dump.java (same file format), used only for validation runs with the patched copy
 * KnotJob_dump.jar: its CompleteSInvariant.lipSarkize calls write(...) first when the system property kj.dump is set.
 * Files: <kj.dump>_<n>.txt, n = 1, 2, ... in call order (per knot: pass 1, then pass 2).
 */
public final class DumpWriter {
    private static int n = 0;
    private static Field fv, fx;

    static synchronized void write(SUniComplex<BigIntXi> c, boolean mirror, boolean reduce) {
        try {
            if (fv == null) {
                fv = BigIntXi.class.getDeclaredField("value");
                fv.setAccessible(true);
                fx = BigIntXi.class.getDeclaredField("xiValue");
                fx.setAccessible(true);
            }
            String out = System.getProperty("kj.dump") + "_" + (++n) + ".txt";
            try (PrintWriter w = new PrintWriter(new BufferedWriter(new FileWriter(out), 1 << 20))) {
                w.println("KJDUMP 1 mirror=" + mirror + " reduce=" + reduce + " levels=" + c.generatorSize());
                IdentityHashMap<Object, Integer> prev = new IdentityHashMap<>();
                for (int k = 0; k < c.generatorSize(); k++) {
                    ArrayList<Generator<BigIntXi>> gens = c.getGenerators(k);
                    w.println("L " + k + " " + gens.size());
                    IdentityHashMap<Object, Integer> cur = new IdentityHashMap<>();
                    for (int j = 0; j < gens.size(); j++) {
                        QGenerator<BigIntXi> g = (QGenerator<BigIntXi>) gens.get(j);
                        cur.put(g, j);
                        ArrayList<Arrow<BigIntXi>> top = g.getTopArrows();
                        w.println("G " + g.hdeg() + " " + g.qdeg() + " " + top.size());
                        for (Arrow<BigIntXi> a : top) {
                            Integer bi = prev.get(a.getBotGenerator());
                            if (bi == null) throw new IllegalStateException("bottom generator not in level " + (k - 1));
                            BigIntXi v = a.getValue();
                            w.println("A " + bi + " " + ((BigInteger) fv.get(v)).toString(16) + " "
                                    + ((BigInteger) fx.get(v)).toString(16));
                        }
                    }
                    prev = cur;
                }
                w.println("END");
            }
        } catch (Exception e) {
            throw new RuntimeException(e);
        }
    }
}
