"""Small exact linear algebra over Z (Smith form with transforms) and F_2."""


def snf(A, m=None, n=None):
    """Smith normal form with transforms.  A: list of m rows of length n.

    Returns (U, S, V, Uinv, Vinv, r) with U A V = S (S diagonal s_0 | s_1 | ...,
    s_i > 0 for i < r, zero rows/cols beyond r), U, V unimodular."""
    if m is None:
        m = len(A)
    if n is None:
        n = len(A[0]) if m else 0
    S = [list(row) for row in A]
    U = [[int(i == j) for j in range(m)] for i in range(m)]
    Uinv = [[int(i == j) for j in range(m)] for i in range(m)]
    V = [[int(i == j) for j in range(n)] for i in range(n)]
    Vinv = [[int(i == j) for j in range(n)] for i in range(n)]

    def row_add(i, j, q):      # row_i += q row_j
        if q == 0:
            return
        Si, Sj = S[i], S[j]
        for c in range(n):
            if Sj[c]:
                Si[c] += q * Sj[c]
        Ui, Uj = U[i], U[j]
        for c in range(m):
            if Uj[c]:
                Ui[c] += q * Uj[c]
        for row in Uinv:           # col_j -= q col_i
            if row[i]:
                row[j] -= q * row[i]

    def row_swap(i, j):
        if i == j:
            return
        S[i], S[j] = S[j], S[i]
        U[i], U[j] = U[j], U[i]
        for row in Uinv:
            row[i], row[j] = row[j], row[i]

    def col_add(i, j, q):      # col_i += q col_j
        if q == 0:
            return
        for row in S:
            if row[j]:
                row[i] += q * row[j]
        for row in V:
            if row[j]:
                row[i] += q * row[j]
        Vi, Vj = Vinv[i], Vinv[j]   # row_j -= q row_i
        for c in range(n):
            if Vi[c]:
                Vj[c] -= q * Vi[c]

    def col_swap(i, j):
        if i == j:
            return
        for row in S:
            row[i], row[j] = row[j], row[i]
        for row in V:
            row[i], row[j] = row[j], row[i]
        Vinv[i], Vinv[j] = Vinv[j], Vinv[i]

    t = 0
    while t < min(m, n):
        # pivot: smallest nonzero |entry| in S[t:, t:]
        best = None
        for i in range(t, m):
            row = S[i]
            for j in range(t, n):
                v = row[j]
                if v and (best is None or abs(v) < best[0]):
                    best = (abs(v), i, j)
                    if best[0] == 1:
                        break
            if best is not None and best[0] == 1:
                break
        if best is None:
            break
        _, i0, j0 = best
        row_swap(t, i0)
        col_swap(t, j0)
        while True:
            p = S[t][t]
            changed = False
            for i in range(t + 1, m):
                if S[i][t]:
                    q = S[i][t] // p
                    row_add(i, t, -q)
                    if S[i][t]:
                        changed = True
            for j in range(t + 1, n):
                if S[t][j]:
                    q = S[t][j] // p
                    col_add(j, t, -q)
                    if S[t][j]:
                        changed = True
            if changed:
                # move smallest nonzero of row/col t to the pivot
                best = (abs(S[t][t]), t, t)
                for i in range(t + 1, m):
                    if S[i][t] and abs(S[i][t]) < best[0]:
                        best = (abs(S[i][t]), i, t)
                for j in range(t + 1, n):
                    if S[t][j] and abs(S[t][j]) < best[0]:
                        best = (abs(S[t][j]), t, j)
                _, i1, j1 = best
                row_swap(t, i1)
                col_swap(t, j1)
                continue
            # row and column cleared; divisibility of the rest
            p = S[t][t]
            bad = None
            for i in range(t + 1, m):
                for j in range(t + 1, n):
                    if S[i][j] % p:
                        bad = i
                        break
                if bad is not None:
                    break
            if bad is None:
                break
            row_add(t, bad, 1)
        if S[t][t] < 0:
            # negate row t
            S[t] = [-x for x in S[t]]
            U[t] = [-x for x in U[t]]
            for row in Uinv:
                row[t] = -row[t]
        t += 1
    r = t
    return U, S, V, Uinv, Vinv, r


def matvec(M, v):
    return [sum(a * b for a, b in zip(row, v)) for row in M]


def vecmat(v, M):
    n = len(M[0]) if M else 0
    out = [0] * n
    for a, row in zip(v, M):
        if a:
            for j, b in enumerate(row):
                if b:
                    out[j] += a * b
    return out


def solve_int(A, b, m, n):
    """Solve A x = b over Z (A: m x n).  Returns ('ok', x) or
    ('no', w, N): w^T A == 0 mod N (N=0: exactly) and w.b != 0 mod N."""
    if m == 0:
        return ('ok', [0] * n)
    U, S, V, Uinv, Vinv, r = snf(A, m, n)
    c = matvec(U, b)
    y = [0] * n
    for i in range(m):
        if i < r:
            s = S[i][i]
            if c[i] % s:
                return ('no', U[i], s)
            y[i] = c[i] // s
        else:
            if c[i]:
                return ('no', U[i], 0)
    x = matvec(V, y) if n else []
    return ('ok', x)


def int_kernel(A, m, n):
    """Z-basis of {x : A x = 0} (columns r.. of V) and a left inverse."""
    if n == 0:
        return [], []
    if m == 0:
        basis = [[int(i == j) for i in range(n)] for j in range(n)]
        return basis, basis
    U, S, V, Uinv, Vinv, r = snf(A, m, n)
    basis = [[V[i][j] for i in range(n)] for j in range(r, n)]
    linv = [Vinv[j] for j in range(r, n)]
    return basis, linv


def solve_row_mod(A, c, M, m, n):
    """Find integer w (length m) with w^T A == c (mod M), A: m x n.
    Returns w or None."""
    if m == 0:
        return [] if all(x % M == 0 for x in c) else None
    U, S, V, Uinv, Vinv, r = snf(A, m, n)
    cV = vecmat(c, V)                # (c^T V)_j
    u = [0] * m
    for j in range(n):
        if j < r:
            s = S[j][j]
            # solve s * u_j == cV_j (mod M)
            from math import gcd
            g = gcd(s, M)
            if cV[j] % g:
                return None
            s1, c1, M1 = s // g, (cV[j] // g) % (M // g), M // g
            if M1 == 1:
                u[j] = 0
            else:
                u[j] = (c1 * pow(s1, -1, M1)) % M1
        else:
            if cV[j] % M:
                return None
    w = vecmat(u, U)
    return [x % M for x in w]


# ---------------------------------------------------------------- F2 ----
def f2_reduce_basis(vectors):
    """vectors: list of python ints (bitsets).  Returns echelon basis as dict
    pivotbit -> (vector, combination bitset over input indices)."""
    basis = {}
    for idx, v in enumerate(vectors):
        comb = 1 << idx
        while v:
            p = v.bit_length() - 1
            if p in basis:
                bv, bc = basis[p]
                v ^= bv
                comb ^= bc
            else:
                basis[p] = (v, comb)
                break
    return basis


def f2_express(basis, t):
    """Express t in the span; returns combination bitset or None."""
    comb = 0
    while t:
        p = t.bit_length() - 1
        if p not in basis:
            return None
        bv, bc = basis[p]
        t ^= bv
        comb ^= bc
    return comb


def f2_separating_functional(vectors, t, dim):
    """Find lambda (bitset) with lambda.v == 0 for all v in vectors and
    lambda.t == 1 (requires t not in span).  Solves a small F2 system."""
    # unknown lambda in F2^dim; equations: rows = vectors + [t]; rhs 0..0,1
    rows = [(v, 0) for v in vectors] + [(t, 1)]
    piv = {}
    for v, rhs in rows:
        while v:
            p = v.bit_length() - 1
            if p in piv:
                pv, pr = piv[p]
                v ^= pv
                rhs ^= pr
            else:
                piv[p] = (v, rhs)
                break
        else:
            if rhs:
                return None
    # back-substitute: free variables = 0
    lam = 0
    for p in sorted(piv):
        v, rhs = piv[p]
        # v has leading bit p; other bits < p already determined
        rest = v & ~(1 << p)
        val = rhs ^ (bin(rest & lam).count('1') & 1)
        if val:
            lam |= 1 << p
    return lam


def f2_dot(a, b):
    return bin(a & b).count('1') & 1
