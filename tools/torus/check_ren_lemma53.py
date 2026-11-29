"""Direct check of the elementary inequalities of [Ren24, Lemma 5.3] that Prop. 5.1 uses (review item M2, 28 Nov 2026).
Ren's functions (his §2.1): h_max(T(n,n)) = floor(n^2/2), h_max(T(n+1,n)) = floor(n^2/2) + floor(n/2);
q_{n,n}(0) = n^2 - 2n; q_{n,n}(h) = n^2 + 2 ceil(h/2) - 2p for 2(p+1)(q-1) < h <= 2pq (p+q = n, p >= q > 0);
q_{n+1,n}(2pq+1) = q_{n,n}(2pq+1) + n - 3; q_{n+1,n}(h) = q_{n,n}(h) + n - 1 for other h <= h_max(T(n,n));
q_{n+1,n}(h) = floor(n^2/2) + 2h - 1 for h_max(T(n,n)) <= h <= h_max(T(n+1,n)); +inf outside.
Shifts: f[k](h) = f(h-k), f{k}(h) = f(h)+k.  Checks, for every n <= N:
 (16a) q_{n-2,n-2}[2n-2]{6n-8} = q_{n,n} for h >= 2n-2;
 (16b) q_{n-1,n-2}[2n-2]{6n-6} >= q_{n+1,n} for h <= h_max(T(n+1,n)) - 1;
 (16d) q_{n,n-1}{n-1} >= q_{n,n}, strict at h = 2pq (p >= q > 0) and at h = 2pq-1 (p >= q > 1);
 (16f) q_{n,n-1}[2]{4} >= q_{n,n-1} for h <= h_max(T(n,n-1)).
Usage: python check_ren_lemma53.py N"""
import sys
INF = float('inf')
hnn = lambda n: n * n // 2
hn1 = lambda n: n * n // 2 + n // 2
parts = lambda n: [(n - q, q) for q in range(1, n // 2 + 1)]

def qnn(n, h):
    if h < 0 or h > hnn(n): return INF
    if h == 0: return n * n - 2 * n
    for p, q in parts(n):
        if 2 * (p + 1) * (q - 1) < h <= 2 * p * q:
            return n * n + 2 * (-(-h // 2)) - 2 * p
    raise ValueError((n, h))

def qn1(n, h):                                   # q_{n+1,n}
    if h < 0 or h > hn1(n): return INF
    if h <= hnn(n):
        if any(h == 2 * p * q + 1 for p, q in parts(n)): return qnn(n, h) + n - 3
        return qnn(n, h) + n - 1
    return n * n // 2 + 2 * h - 1

N = int(sys.argv[1]); bad = []
for n in range(3, N + 1):
    for h in range(0, hnn(n) + 3):
        if h >= 2 * n - 2 and qnn(n - 2, h - (2 * n - 2)) + 6 * n - 8 != qnn(n, h): bad.append(('16a', n, h))
        if n >= 4:
            for hb in (h, h + hn1(n) - hnn(n)):
                if hb <= hn1(n) - 1 and qn1(n - 2, hb - (2 * n - 2)) + 6 * n - 6 < qn1(n, hb): bad.append(('16b', n, hb))
        lhs = qn1(n - 1, h) + n - 1
        if lhs < qnn(n, h): bad.append(('16d', n, h))
        if h <= hn1(n - 1) and qn1(n - 1, h - 2) + 4 < qn1(n - 1, h): bad.append(('16f', n, h))
    for p, q in parts(n):
        for h, need in ((2 * p * q, q > 0), (2 * p * q - 1, q > 1)):
            if need and not qn1(n - 1, h) + n - 1 > qnn(n, h): bad.append(('16d strict', n, h))
print(f'n = 3..{N}: failures {len(bad)}', bad[:10])
