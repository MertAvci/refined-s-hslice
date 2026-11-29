package khi;

import java.math.BigInteger;
import java.util.ArrayList;

/** Exact dense linear algebra over Z (BigInteger) and over prime fields (long). Matrices are arrays [row][column]. */
final class ZM {
    static final BigInteger ZERO = BigInteger.ZERO, ONE = BigInteger.ONE, TWO = BigInteger.valueOf(2);

    private ZM() { }

    static BigInteger[][] zeros(int m, int n) {
        BigInteger[][] A = new BigInteger[m][n];
        for (BigInteger[] r : A) java.util.Arrays.fill(r, ZERO);
        return A;
    }

    static BigInteger[][] identity(int n) {
        BigInteger[][] A = zeros(n, n);
        for (int i = 0; i < n; i++) A[i][i] = ONE;
        return A;
    }

    static BigInteger[][] copy(BigInteger[][] A) {
        BigInteger[][] B = new BigInteger[A.length][];
        for (int i = 0; i < A.length; i++) B[i] = A[i].clone();
        return B;
    }

    /** product A (m x k) times B (k x n) */
    static BigInteger[][] mul(BigInteger[][] A, BigInteger[][] B, int m, int k, int n) {
        BigInteger[][] C = zeros(m, n);
        for (int i = 0; i < m; i++)
            for (int l = 0; l < k; l++) {
                BigInteger a = A[i][l];
                if (a.signum() == 0) continue;
                for (int j = 0; j < n; j++) {
                    BigInteger b = B[l][j];
                    if (b.signum() != 0) C[i][j] = C[i][j].add(a.multiply(b));
                }
            }
        return C;
    }

    static BigInteger[][] transpose(BigInteger[][] A, int m, int n) {
        BigInteger[][] T = new BigInteger[n][m];
        for (int i = 0; i < m; i++) for (int j = 0; j < n; j++) T[j][i] = A[i][j];
        return T;
    }

    /** nearest-integer quotient a / b */
    static BigInteger roundDiv(BigInteger a, BigInteger b) {
        BigInteger[] qr = a.divideAndRemainder(b);
        BigInteger q = qr[0], r = qr[1];
        if (r.abs().shiftLeft(1).compareTo(b.abs()) > 0) q = (a.signum() * b.signum() >= 0) ? q.add(ONE) : q.subtract(ONE);
        return q;
    }

    /** Result of a column echelon reduction: H = A U with U unimodular, V = U^-1, the first rank columns of H are
     *  independent and the others are zero. The columns rank..n-1 of U form a basis of the integer kernel of A. */
    static final class Ech {
        BigInteger[][] H, U, V;
        int rank, m, n;

        /** kernel basis: result[k] is the k-th basis vector (length n) */
        BigInteger[][] kernel() {
            BigInteger[][] K = new BigInteger[n - rank][n];
            for (int k = rank; k < n; k++) for (int i = 0; i < n; i++) K[k - rank][i] = U[i][k];
            return K;
        }
    }

    static Ech colEchelon(BigInteger[][] A, int m, int n, boolean wantV) {
        Ech e = new Ech();
        e.m = m;
        e.n = n;
        BigInteger[][] H = new BigInteger[m][];
        for (int i = 0; i < m; i++) H[i] = A[i].clone();
        BigInteger[][] U = identity(n);
        BigInteger[][] V = wantV ? identity(n) : null;
        int r = 0;
        for (int i = 0; i < m && r < n; i++) {
            while (true) {
                int p = -1, nz = 0;
                BigInteger best = null;
                for (int j = r; j < n; j++) {
                    BigInteger h = H[i][j];
                    if (h.signum() == 0) continue;
                    nz++;
                    BigInteger ab = h.abs();
                    if (best == null || ab.compareTo(best) < 0) { best = ab; p = j; }
                }
                if (nz == 0) break;
                if (nz == 1) {
                    if (p != r) {
                        for (int k = 0; k < m; k++) { BigInteger tmp = H[k][p]; H[k][p] = H[k][r]; H[k][r] = tmp; }
                        for (int k = 0; k < n; k++) { BigInteger tmp = U[k][p]; U[k][p] = U[k][r]; U[k][r] = tmp; }
                        if (V != null) { BigInteger[] tmp = V[p]; V[p] = V[r]; V[r] = tmp; }
                    }
                    r++;
                    break;
                }
                BigInteger hp = H[i][p];
                for (int j = r; j < n; j++) {
                    if (j == p || H[i][j].signum() == 0) continue;
                    BigInteger qq = roundDiv(H[i][j], hp);
                    if (qq.signum() == 0) continue;
                    for (int k = i; k < m; k++) {
                        BigInteger x = H[k][p];
                        if (x.signum() != 0) H[k][j] = H[k][j].subtract(qq.multiply(x));
                    }
                    for (int k = 0; k < n; k++) {
                        BigInteger x = U[k][p];
                        if (x.signum() != 0) U[k][j] = U[k][j].subtract(qq.multiply(x));
                    }
                    if (V != null) {
                        BigInteger[] vp = V[p], vj = V[j];
                        for (int k = 0; k < n; k++) {
                            BigInteger x = vj[k];
                            if (x.signum() != 0) vp[k] = vp[k].add(qq.multiply(x));
                        }
                    }
                }
            }
        }
        e.H = H;
        e.U = U;
        e.V = V;
        e.rank = r;
        return e;
    }

    /** basis of the integer kernel of A (m x n); result[k] is a vector of length n */
    static BigInteger[][] kernel(BigInteger[][] A, int m, int n) {
        return colEchelon(A, m, n, false).kernel();
    }

    static int rank(BigInteger[][] A, int m, int n) {
        return colEchelon(A, m, n, false).rank;
    }

    /** the nonzero invariant factors d1 | d2 | ... of A (all positive) */
    static ArrayList<BigInteger> snf(BigInteger[][] A0, int m, int n) {
        BigInteger[][] A = new BigInteger[m][];
        for (int i = 0; i < m; i++) A[i] = A0[i].clone();
        ArrayList<BigInteger> res = new ArrayList<>();
        int r = 0;
        while (r < m && r < n) {
            int pi = -1, pj = -1;
            BigInteger best = null;
            for (int i = r; i < m; i++)
                for (int j = r; j < n; j++) {
                    BigInteger h = A[i][j];
                    if (h.signum() == 0) continue;
                    BigInteger ab = h.abs();
                    if (best == null || ab.compareTo(best) < 0) { best = ab; pi = i; pj = j; }
                }
            if (best == null) break;
            if (pi != r) { BigInteger[] tmp = A[pi]; A[pi] = A[r]; A[r] = tmp; }
            if (pj != r) for (int i = 0; i < m; i++) { BigInteger tmp = A[i][pj]; A[i][pj] = A[i][r]; A[i][r] = tmp; }
            boolean again = true;
            while (again) {
                again = false;
                for (int i = r + 1; i < m && !again; i++) {
                    if (A[i][r].signum() == 0) continue;
                    BigInteger qq = A[i][r].divide(A[r][r]);
                    for (int j = r; j < n; j++) A[i][j] = A[i][j].subtract(qq.multiply(A[r][j]));
                    if (A[i][r].signum() != 0) { BigInteger[] tmp = A[i]; A[i] = A[r]; A[r] = tmp; again = true; }
                }
                if (again) continue;
                for (int j = r + 1; j < n && !again; j++) {
                    if (A[r][j].signum() == 0) continue;
                    BigInteger qq = A[r][j].divide(A[r][r]);
                    for (int i = r; i < m; i++) A[i][j] = A[i][j].subtract(qq.multiply(A[i][r]));
                    if (A[r][j].signum() != 0) {
                        for (int i = 0; i < m; i++) { BigInteger tmp = A[i][j]; A[i][j] = A[i][r]; A[i][r] = tmp; }
                        again = true;
                    }
                }
                if (again) continue;
                BigInteger piv = A[r][r];
                outer:
                for (int i = r + 1; i < m; i++)
                    for (int j = r + 1; j < n; j++)
                        if (A[i][j].mod(piv.abs()).signum() != 0) {
                            for (int k = r; k < n; k++) A[r][k] = A[r][k].add(A[i][k]);
                            again = true;
                            break outer;
                        }
            }
            res.add(A[r][r].abs());
            r++;
        }
        return res;
    }

    static BigInteger gcd(BigInteger a, BigInteger b) {
        return a.gcd(b);
    }

    // ---------------------------------------------------------------- prime fields

    static long[][] modP(BigInteger[][] A, int m, int n, long p) {
        long[][] B = new long[m][n];
        BigInteger bp = BigInteger.valueOf(p);
        for (int i = 0; i < m; i++) for (int j = 0; j < n; j++) B[i][j] = A[i][j].signum() == 0 ? 0 : A[i][j].mod(bp).longValue();
        return B;
    }

    static long invMod(long a, long p) {
        return BigInteger.valueOf(a).modInverse(BigInteger.valueOf(p)).longValue();
    }

    /** basis of the kernel of A (m x n) over F_p; the matrix A is destroyed. result[k] has length n. */
    static long[][] kernelModP(long[][] A, int m, int n, long p) {
        int[] pivCol = new int[m];
        int r = 0;
        boolean[] isPiv = new boolean[n];
        for (int j = 0; j < n && r < m; j++) {
            int pr = -1;
            for (int i = r; i < m; i++) if (A[i][j] != 0) { pr = i; break; }
            if (pr < 0) continue;
            long[] tmp = A[pr]; A[pr] = A[r]; A[r] = tmp;
            long inv = invMod(A[r][j], p);
            for (int k = j; k < n; k++) A[r][k] = A[r][k] * inv % p;
            for (int i = 0; i < m; i++) {
                if (i == r || A[i][j] == 0) continue;
                long f = A[i][j];
                for (int k = j; k < n; k++) A[i][k] = ((A[i][k] - f * A[r][k]) % p + p) % p;
            }
            pivCol[r] = j;
            isPiv[j] = true;
            r++;
        }
        long[][] K = new long[n - r][n];
        int c = 0;
        for (int j = 0; j < n; j++) {
            if (isPiv[j]) continue;
            K[c][j] = 1;
            for (int i = 0; i < r; i++) K[c][pivCol[i]] = (p - A[i][j]) % p;
            c++;
        }
        return K;
    }

    static int rankModP(long[][] A, int m, int n, long p) {
        int r = 0;
        for (int j = 0; j < n && r < m; j++) {
            int pr = -1;
            for (int i = r; i < m; i++) if (A[i][j] != 0) { pr = i; break; }
            if (pr < 0) continue;
            long[] tmp = A[pr]; A[pr] = A[r]; A[r] = tmp;
            long inv = invMod(A[r][j], p);
            for (int i = r + 1; i < m; i++) {
                if (A[i][j] == 0) continue;
                long f = A[i][j] * inv % p;
                for (int k = j; k < n; k++) A[i][k] = ((A[i][k] - f * A[r][k]) % p + p) % p;
            }
            r++;
        }
        return r;
    }

    /** prime power decomposition of d > 1 as a list of {prime power} values, e.g. 12 -> 4, 3 */
    static ArrayList<BigInteger> primaryParts(BigInteger d) {
        ArrayList<BigInteger> res = new ArrayList<>();
        BigInteger rest = d;
        for (long p = 2; p < 1_000_000 && rest.compareTo(ONE) > 0; p++) {
            BigInteger bp = BigInteger.valueOf(p);
            if (bp.multiply(bp).compareTo(rest) > 0) break;
            if (rest.mod(bp).signum() != 0) continue;
            BigInteger pw = ONE;
            while (rest.mod(bp).signum() == 0) { rest = rest.divide(bp); pw = pw.multiply(bp); }
            res.add(pw);
        }
        if (rest.compareTo(ONE) > 0) res.add(rest);
        return res;
    }
}
