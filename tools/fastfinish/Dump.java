// Writes the complex that KnotJob's -scr computation hands to its last step (the argument `theComplex` of
// CompleteSInvariant.lipSarkize) to a text file for FastFinish, through the JVM's debug port (JDI). Read-only.
//
//   java Dump.java live  PORT OUT      the run is already inside lipSarkize (e.g. DGm): its thread is paused only
//                                      for the moment it takes to read the argument; the complex is then read while
//                                      the run continues (nothing modifies it any more: getChanger copied it).
//   java Dump.java break PORT PREFIX   the target JVM was started with suspend=y: stop at every lipSarkize call,
//                                      write PREFIX_<n>.txt (n = 1, 2, ...), continue.
//
// Format: "KJDUMP 1 mirror=<b> reduce=<b> levels=<L>", then per level "L <k> <n>", per generator "G <h> <q> <a>"
// followed by its a top arrows (from level k-1, in KnotJob's order) "A <index of bottom generator> <hex> <hex>"
// (the arrow's BigIntXi value: value, xiValue), and a final "END".
import com.sun.jdi.*;
import com.sun.jdi.connect.*;
import com.sun.jdi.event.*;
import com.sun.jdi.request.*;
import java.io.*;
import java.math.BigInteger;
import java.util.*;

public class Dump {
    static final Map<String, Field> FIELDS = new HashMap<>();

    static Field f(ObjectReference o, String name) {
        String key = o.referenceType().name() + "#" + name;
        return FIELDS.computeIfAbsent(key, kk -> {
            for (Field x : o.referenceType().allFields()) if (x.name().equals(name)) return x;
            throw new IllegalStateException("no field " + key);
        });
    }

    static List<ObjectReference> elements(ObjectReference list) {   // java.util.ArrayList
        Field sizeF = f(list, "size"), dataF = f(list, "elementData");
        Map<Field, Value> v = list.getValues(List.of(sizeF, dataF));
        int n = ((IntegerValue) v.get(sizeF)).value();
        List<ObjectReference> out = new ArrayList<>(n);
        if (n > 0) for (Value x : ((ArrayReference) v.get(dataF)).getValues(0, n)) out.add((ObjectReference) x);
        return out;
    }

    static BigInteger big(ObjectReference b) {   // java.math.BigInteger: signum + big-endian int[] mag
        Field sF = f(b, "signum"), mF = f(b, "mag");
        Map<Field, Value> v = b.getValues(List.of(sF, mF));
        int signum = ((IntegerValue) v.get(sF)).value();
        ArrayReference mag = (ArrayReference) v.get(mF);
        int n = mag.length();
        if (signum == 0 || n == 0) return BigInteger.ZERO;
        byte[] bytes = new byte[4 * n];
        int i = 0;
        for (Value w : mag.getValues()) {
            int x = ((IntegerValue) w).value();
            bytes[i++] = (byte) (x >>> 24);
            bytes[i++] = (byte) (x >>> 16);
            bytes[i++] = (byte) (x >>> 8);
            bytes[i++] = (byte) x;
        }
        BigInteger m = new BigInteger(1, bytes);
        return signum < 0 ? m.negate() : m;
    }

    static void walk(ObjectReference complex, boolean mirror, boolean reduce, String out) throws IOException {
        long t0 = System.currentTimeMillis(), arrows = 0;
        List<ObjectReference> levels = elements((ObjectReference) complex.getValue(f(complex, "generators")));
        try (PrintWriter w = new PrintWriter(new BufferedWriter(new FileWriter(out), 1 << 20))) {
            w.println("KJDUMP 1 mirror=" + mirror + " reduce=" + reduce + " levels=" + levels.size());
            // Keys are the mirrors themselves, held strongly: an object's ID is only stable while the debugger holds a
            // mirror for it (JDI disposes IDs of collected mirrors, and the target may then hand out a new ID).
            Map<ObjectReference, Integer> prev = new HashMap<>();
            StringBuilder sizes = new StringBuilder();
            for (int k = 0; k < levels.size(); k++) {
                List<ObjectReference> gens = elements(levels.get(k));
                w.println("L " + k + " " + gens.size());
                sizes.append(gens.size()).append(' ');
                Map<ObjectReference, Integer> cur = new HashMap<>();
                for (int j = 0; j < gens.size(); j++) {
                    if (j % 100 == 0) {
                        w.flush();
                        System.err.println("level " + k + ", generator " + j + " of " + gens.size() + ", " + arrows
                                + " arrows, " + (System.currentTimeMillis() - t0) / 1000 + " s");
                    }
                    ObjectReference g = gens.get(j);
                    cur.put(g, j);
                    Field hF = f(g, "hdeg"), qF = f(g, "qdeg"), tF = f(g, "tMor");
                    Map<Field, Value> gv = g.getValues(List.of(hF, qF, tF));
                    List<ObjectReference> top = elements((ObjectReference) gv.get(tF));
                    w.println("G " + ((IntegerValue) gv.get(hF)).value() + " " + ((IntegerValue) gv.get(qF)).value()
                            + " " + top.size());
                    for (ObjectReference a : top) {
                        Field bF = f(a, "bObj"), vF = f(a, "value");
                        Map<Field, Value> av = a.getValues(List.of(bF, vF));
                        Integer bi = prev.get((ObjectReference) av.get(bF));
                        if (bi == null) throw new IllegalStateException("bottom generator not in level " + (k - 1)
                                + " (level " + k + ", generator " + j + ")");
                        ObjectReference val = (ObjectReference) av.get(vF);   // BigIntXi
                        if (val == null) {   // OddArrow: getValue() = chronologies.get(0).getValue()
                            ObjectReference c0 = elements((ObjectReference) a.getValue(f(a, "chronologies"))).get(0);
                            val = (ObjectReference) c0.getValue(f(c0, "value"));
                        }
                        Field xF = f(val, "value"), yF = f(val, "xiValue");
                        Map<Field, Value> xv = val.getValues(List.of(xF, yF));
                        w.println("A " + bi + " " + big((ObjectReference) xv.get(xF)).toString(16) + " "
                                + big((ObjectReference) xv.get(yF)).toString(16));
                        arrows++;
                    }
                }
                prev = cur;
            }
            w.println("END");
            System.out.println(out + ": mirror=" + mirror + " reduce=" + reduce + ", generators per level "
                    + sizes.toString().trim() + ", " + arrows + " arrows, " + (System.currentTimeMillis() - t0) + " ms");
        }
    }

    static VirtualMachine attach(String port) throws Exception {
        AttachingConnector c = Bootstrap.virtualMachineManager().attachingConnectors().stream()
                .filter(x -> x.name().equals("com.sun.jdi.SocketAttach")).findFirst().orElseThrow();
        Map<String, Connector.Argument> args = c.defaultArguments();
        args.get("hostname").setValue("127.0.0.1");
        args.get("port").setValue(port);
        return c.attach(args);
    }

    public static void main(String[] a) throws Exception {
        VirtualMachine vm = attach(a[1]);
        try {
            if (a[0].equals("live")) live(vm, a[2]);
            else if (a[0].equals("break")) brk(vm, a[2]);
            else throw new IllegalArgumentException("mode must be live or break");
        } finally {
            try { vm.dispose(); } catch (VMDisconnectedException e) { }
        }
    }

    static void live(VirtualMachine vm, String out) throws Exception {
        ObjectReference complex = null;
        boolean mirror = false, reduce = false;
        for (ThreadReference t : vm.allThreads()) {
            if (!t.name().startsWith("Thread-")) continue;
            t.suspend();
            try {
                for (StackFrame fr : t.frames()) {
                    Method m = fr.location().method();
                    if (!m.name().equals("lipSarkize") || !m.declaringType().name().endsWith("CompleteSInvariant"))
                        continue;
                    List<Value> args = fr.getArgumentValues();
                    complex = (ObjectReference) args.get(0);
                    mirror = ((BooleanValue) args.get(1)).value();
                    ObjectReference self = fr.thisObject();
                    reduce = ((BooleanValue) self.getValue(f(self, "reduce"))).value();
                    complex.disableCollection();
                    break;
                }
            } finally {
                t.resume();
            }
            if (complex != null) break;
        }
        if (complex == null) throw new IllegalStateException("no thread is inside CompleteSInvariant.lipSarkize");
        // No enableCollection() afterwards: VirtualMachine.dispose() re-enables collection on the target, and a
        // blocking call here hung once after an error.
        walk(complex, mirror, reduce, out);
    }

    static void brk(VirtualMachine vm, String prefix) throws Exception {
        EventRequestManager erm = vm.eventRequestManager();
        String cls = "knotjob.homology.oddkhov.unified.sinv.CompleteSInvariant";
        ClassPrepareRequest cpr = erm.createClassPrepareRequest();
        cpr.addClassFilter(cls);
        cpr.setSuspendPolicy(EventRequest.SUSPEND_ALL);
        cpr.enable();
        for (ReferenceType rt : vm.classesByName(cls)) setBreak(erm, rt);
        vm.resume();
        int n = 0;
        while (true) {
            EventSet es;
            try {
                es = vm.eventQueue().remove();
            } catch (VMDisconnectedException e) {
                break;
            }
            boolean done = false;
            for (Event e : es) {
                if (e instanceof ClassPrepareEvent cpe) setBreak(erm, cpe.referenceType());
                else if (e instanceof BreakpointEvent be) {
                    StackFrame fr = be.thread().frame(0);
                    List<Value> args = fr.getArgumentValues();
                    ObjectReference self = fr.thisObject();
                    boolean reduce = ((BooleanValue) self.getValue(f(self, "reduce"))).value();
                    walk((ObjectReference) args.get(0), ((BooleanValue) args.get(1)).value(), reduce,
                            prefix + "_" + (++n) + ".txt");
                } else if (e instanceof VMDeathEvent || e instanceof VMDisconnectEvent) done = true;
            }
            if (done) break;
            es.resume();
        }
    }

    static void setBreak(EventRequestManager erm, ReferenceType rt) {
        for (Method m : rt.methodsByName("lipSarkize")) {
            BreakpointRequest br = erm.createBreakpointRequest(m.location());
            br.setSuspendPolicy(EventRequest.SUSPEND_ALL);
            br.enable();
        }
    }
}
