package knotjob.homology.oddkhov.unified.sinv;

import java.math.BigInteger;
import knotjob.rings.Ring;

/**
 * p-adic integers with tracked absolute precision, as a KnotJob Ring (replaces PAdic, whose fixed 64-bit truncation
 * broke KnotJob's isolation tests). An element is x mod p^n: it is known to n digits. Exact inputs get n = cap.
 *   add:      n = min(n1, n2)
 *   multiply: n = min(n1 + v2, n2 + v1, cap)          (v = valuation)
 *   invert:   n unchanged (units only)
 *   div:      exact quotient when v(this) >= v(r), with n = min(n_this - v(r), n_r - 2 v(r) + v(this));
 *             otherwise 0 (Euclidean convention of KnotJob's BigInt: the remainder is this, of smaller valuation)
 * isZero means "zero to its known precision". KnotJob's algorithms need exact zeros (d^2 = 0 makes some entries
 * vanish); with tracked precision those entries come out as zero to their precision instead of as rounding junk.
 * Soundness check: STATS records the smallest precision at which an element was found to be zero and the largest
 * valuation of a nonzero element; the computation equals the exact p-local one if the first stays well above the
 * second (a value that is zero to n digits is either exactly zero or has valuation >= n).
 * Ordering (isBigger) is by valuation; abs(0) gives the canonical associate p^v; abs(2) the parity (p = 2 only).
 */
public final class PPrec implements Ring<PPrec> {

    public static final class Ctx {
        final int p, cap;
        final BigInteger bp;
        final BigInteger[] pw;   // p^0 .. p^cap
        long minZeroPrec = Long.MAX_VALUE, maxNonzeroVal = 0;

        public Ctx(int p, int cap) {
            this.p = p;
            this.cap = cap;
            bp = BigInteger.valueOf(p);
            pw = new BigInteger[cap + 1];
            pw[0] = BigInteger.ONE;
            for (int i = 1; i <= cap; i++) pw[i] = pw[i - 1].multiply(bp);
        }

        public PPrec of(BigInteger v) {
            return new PPrec(this, v.mod(pw[cap]), cap);
        }

        public String stats() {
            return "min precision at a zero = " + (minZeroPrec == Long.MAX_VALUE ? "none" : minZeroPrec)
                    + ", max valuation of a nonzero = " + maxNonzeroVal + " (cap " + cap + ")";
        }
    }

    final Ctx c;
    final BigInteger x;   // in [0, p^n)
    final int n;          // absolute precision
    private int v = -1;   // valuation, computed once

    private PPrec(Ctx c, BigInteger x, int n) {
        this.c = c;
        this.x = x;
        this.n = n;
    }

    private PPrec make(BigInteger y, int prec) {
        int m = Math.max(0, Math.min(prec, c.cap));
        return new PPrec(c, y.mod(c.pw[m]), m);
    }

    int val() {
        if (v >= 0) return v;
        if (x.signum() == 0) return v = n;
        if (c.p == 2) return v = x.getLowestSetBit();
        int e = 0;
        BigInteger y = x;
        while (true) {
            BigInteger[] qr = y.divideAndRemainder(c.bp);
            if (qr[1].signum() != 0) return v = e;
            y = qr[0];
            e++;
        }
    }

    @Override
    public PPrec add(PPrec r) {
        return make(x.add(r.x), Math.min(n, r.n));
    }

    @Override
    public PPrec multiply(PPrec r) {
        int v1 = val(), v2 = r.val();
        return make(x.multiply(r.x), (int) Math.min(Math.min((long) n + v2, (long) r.n + v1), c.cap));
    }

    @Override
    public PPrec negate() {
        return make(x.negate(), n);
    }

    @Override
    public PPrec getZero() {
        return new PPrec(c, BigInteger.ZERO, c.cap);
    }

    @Override
    public boolean isZero() {
        boolean z = x.signum() == 0;
        if (z) {
            if (n < c.minZeroPrec) c.minZeroPrec = n;
        } else {
            int v = val();
            if (v > c.maxNonzeroVal) c.maxNonzeroVal = v;
        }
        return z;
    }

    @Override
    public boolean isInvertible() {
        return x.signum() != 0 && val() == 0;
    }

    @Override
    public PPrec invert() {
        if (!isInvertible()) throw new ArithmeticException("not a unit: " + this);
        return make(x.modInverse(c.pw[n]), n);
    }

    @Override
    public boolean isBigger(PPrec r) {
        return val() > r.val();
    }

    @Override
    public PPrec div(PPrec r) {
        if (r.x.signum() == 0) throw new ArithmeticException("division by zero");
        int a = val(), b = r.val();
        if (a < b) return getZero();
        int nq = Math.min(n - b, r.n - 2 * b + a);
        if (nq <= 0) return make(BigInteger.ZERO, 0);
        BigInteger s = x.divide(c.pw[b]);
        BigInteger t = r.x.divide(c.pw[b]);
        BigInteger mod = c.pw[Math.min(nq, c.cap)];
        return make(s.multiply(t.modInverse(mod)), nq);
    }

    @Override
    public boolean divides(PPrec r) {   // same conventions as BigInt.divides
        if (r.isZero()) return !isZero();
        if (isZero()) return false;
        return val() <= r.val();
    }

    @Override
    public PPrec abs(int i) {
        if (i == 0) return x.signum() == 0 ? this : new PPrec(c, c.pw[val()], n);
        if (i == 2 && c.p == 2) return new PPrec(c, x.testBit(0) ? BigInteger.ONE : BigInteger.ZERO, n);
        throw new UnsupportedOperationException("abs(" + i + ") is not defined for p = " + c.p);
    }

    @Override
    public String toString() {
        if (x.signum() == 0) return "0";
        BigInteger canon = c.pw[val()];
        return x.equals(canon) ? canon.toString() : canon + "*u";
    }
}
