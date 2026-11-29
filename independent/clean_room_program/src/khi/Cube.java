package khi;

/**
 * The cube of resolutions. Vertex v is a bitmask: bit i is the resolution of crossing i. For X[a,b,c,d] the
 * 0-resolution joins a-b and c-d, the 1-resolution joins a-d and b-c. The circles of a resolution are numbered by
 * their smallest edge label.
 */
public final class Cube {
    public final PD pd;
    public final int n, ne, nv;
    /** number of circles of each vertex */
    public final byte[] nc;
    /** circ[v][e] = index of the circle of vertex v that contains edge e */
    public final byte[][] circ;

    public Cube(PD pd) {
        this.pd = pd;
        n = pd.n;
        ne = 2 * n;
        if (n > 22) throw new IllegalArgumentException("too many crossings for an explicit cube: " + n);
        nv = 1 << n;
        nc = new byte[nv];
        circ = new byte[nv][ne];
        int[] par = new int[ne];
        int[] idx = new int[ne];
        for (int v = 0; v < nv; v++) {
            for (int e = 0; e < ne; e++) par[e] = e;
            for (int k = 0; k < n; k++) {
                int a = pd.x[k][0], b = pd.x[k][1], c = pd.x[k][2], d = pd.x[k][3];
                if ((v >> k & 1) == 0) { union(par, a, b); union(par, c, d); }
                else { union(par, a, d); union(par, b, c); }
            }
            int next = 0;
            for (int e = 0; e < ne; e++) idx[e] = -1;
            byte[] cv = circ[v];
            for (int e = 0; e < ne; e++) {
                int r = find(par, e);
                if (idx[r] < 0) idx[r] = next++;
                cv[e] = (byte) idx[r];
            }
            nc[v] = (byte) next;
        }
    }

    private static int find(int[] par, int e) {
        while (par[e] != e) { par[e] = par[par[e]]; e = par[e]; }
        return e;
    }

    private static void union(int[] par, int a, int b) {
        int ra = find(par, a), rb = find(par, b);
        if (ra != rb) par[Math.max(ra, rb)] = Math.min(ra, rb);
    }

    /** the oriented resolution: 0 at positive crossings, 1 at negative ones */
    public int orientedVertex() {
        int v = 0;
        for (int k = 0; k < n; k++) if (!pd.pos[k]) v |= 1 << k;
        return v;
    }
}
