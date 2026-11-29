package knotjob.homology.oddkhov.unified.sinv;

import java.math.BigInteger;
import knotjob.rings.Ring;

/**
 * The p-adic integers, truncated mod p^k, as a KnotJob Ring. Used by FastFinish to run KnotJob's own final-step
 * algebra without integer growth: every entry fits in a long.
 *   p = 2  : residues mod 2^64 (plain long arithmetic, k = 64).
 *   p odd  : residues in [0, p^k) with p^k < 2^31, so products fit in a long.
 * Units are the elements of valuation 0. The order used for pivots (isBigger) is the p-adic valuation, abs(0)
 * returns the canonical associate p^v (KnotJob uses abs(0) to "make all values positive"), and abs(2) the parity
 * (p = 2 only; for odd p the parity is not defined and abs(2) throws).
 * div follows the Euclidean convention of KnotJob's BigInt: if r divides this, the exact quotient; otherwise 0
 * (the remainder is then this itself, which has smaller valuation than r).
 */
public final class PAdic implements Ring<PAdic> {
    final int p;    // the prime
    final int k;    // precision: residues mod p^k
    final long m;   // p^k for odd p (unused for p = 2)
    final long x;   // the residue

    private PAdic(int p, int k, long m, long x) {
        this.p = p;
        this.k = k;
        this.m = m;
        this.x = x;
    }

    public static PAdic zero(int p) {
        if (p == 2) return new PAdic(2, 64, 0, 0);
        int k = 0;
        long m = 1;
        while (m * p < (1L << 31)) {
            m *= p;
            k++;
        }
        return new PAdic(p, k, m, 0);
    }

    public PAdic of(BigInteger v) {
        if (p == 2) return make(v.longValue());          // the low 64 bits = v mod 2^64
        return make(v.mod(BigInteger.valueOf(m)).longValue());
    }

    private PAdic make(long y) {
        return new PAdic(p, k, m, y);
    }

    int val() {
        if (x == 0) return k;
        if (p == 2) return Long.numberOfTrailingZeros(x);
        int v = 0;
        long y = x;
        while (y % p == 0) {
            y /= p;
            v++;
        }
        return v;
    }

    private long pow(int e) {
        long y = 1;
        for (int i = 0; i < e; i++) y *= p;
        return y;
    }

    private long inv(long u) {   // inverse of a unit
        if (p == 2) {             // Newton iteration: correct mod 2^3 at the start, precision doubles each step
            long y = u;
            for (int i = 0; i < 6; i++) y *= 2 - u * y;
            return y;
        }
        long a = ((u % m) + m) % m, b = m, s0 = 1, s1 = 0;
        while (b != 0) {
            long q = a / b, t = a - q * b;
            a = b;
            b = t;
            t = s0 - q * s1;
            s0 = s1;
            s1 = t;
        }
        if (a != 1) throw new ArithmeticException("not a unit mod " + m + ": " + u);
        return ((s0 % m) + m) % m;
    }

    @Override
    public PAdic add(PAdic r) {
        return p == 2 ? make(x + r.x) : make((x + r.x) % m);
    }

    @Override
    public PAdic multiply(PAdic r) {
        return p == 2 ? make(x * r.x) : make((x * r.x) % m);
    }

    @Override
    public PAdic negate() {
        return p == 2 ? make(-x) : make(x == 0 ? 0 : m - x);
    }

    @Override
    public PAdic getZero() {
        return make(0);
    }

    @Override
    public boolean isZero() {
        return x == 0;
    }

    @Override
    public boolean isInvertible() {
        return val() == 0;
    }

    @Override
    public PAdic invert() {
        if (!isInvertible()) throw new ArithmeticException("not a unit: " + this);
        return make(inv(x));
    }

    @Override
    public boolean isBigger(PAdic r) {
        return val() > r.val();
    }

    @Override
    public PAdic div(PAdic r) {
        if (r.isZero()) throw new ArithmeticException("division by zero");
        int a = val(), b = r.val();
        if (a < b) return getZero();
        if (p == 2) return make((x >>> b) * inv(r.x >>> b));
        long pb = pow(b);
        return make((x / pb) % m * inv(r.x / pb) % m);
    }

    @Override
    public boolean divides(PAdic r) {   // same conventions as BigInt.divides
        if (r.isZero()) return !isZero();
        if (isZero()) return false;
        return val() <= r.val();
    }

    @Override
    public PAdic abs(int i) {
        if (i == 0) {
            int v = val();
            return v >= k ? getZero() : make(p == 2 ? (1L << v) : pow(v));
        }
        if (i == 2 && p == 2) return make(x & 1);
        throw new UnsupportedOperationException("abs(" + i + ") is not defined for p = " + p);
    }

    @Override
    public String toString() {
        if (x == 0) return "0";
        int v = val();
        long canon = p == 2 ? (1L << v) : pow(v);
        String c = (p == 2 && v == 63) ? "2^63" : String.valueOf(canon);
        return x == canon ? c : c + "*u";   // "*u": a unit multiple of p^v
    }
}
