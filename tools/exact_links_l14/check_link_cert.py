#!/usr/bin/env python3
"""Independent checker for exact_links_cert_v1 certificates of sc~(L,k).

Usage:  check_link_cert.py CERT.json [CERT2.json ...]

The checker does not trust any matrix: it rebuilds, with its own code and the
Python standard library only,
  * the orientation and crossing signs (from the COMPONENTS order),
  * the circles of every resolution (union-find), numbered by smallest label,
  * the reduced even complex D~ (Bar-Natan, h = 1) in degrees -1, 0, 1,
  * the face types A, C, X, Y of the whole cube (A/C from the two composites on
    the empty wedge, X/Y from the ladybug rule), and checks that the stored
    edge assignment eps is of type X (A, X faces even; C, Y faces odd),
  * the reduced odd complex C~ = (C_o . X){+1} in degrees 0 -> 1,
  * the canonical class tau,
and then verifies, with exact integer, mod 2 and mod 2^k arithmetic:
  (A)   value v is completely reduced-full: z = tau + d w, z in F_v, a odd
        integral cocycle in C~^{0,v}, f(a) - lead_v(z) = d_gr(rho) mod 2;
  (B/C) v+2, v+4, ... are not: a functional w (mod N, N = 0 meaning over Z)
        supported in filtration < q1 with w o d^{-1} = 0 and w(tau) != 0, for
        q1 = v+2, or q1 = v+4 together with a (B_ii) certificate at v+2
        (z0 = tau + d y0 in F_{v+2}; lambda on gr_{v+2} with lambda o d_gr = 0,
        lambda(lead z0) = 1; wB with wB o d^{-1} = 0 mod 2^kB and
        wB = 2^{kB-1} lambda on degree v+2, 0 above; wo with
        wo o d_odd = 2^{ko-1} lambda o f mod 2^ko).
Exit status 0 iff every certificate is accepted.
"""
import sys
import json


def fail(msg):
    raise AssertionError(msg)


# --------------------------------------------------------------------------
class Diag:
    def __init__(self, pd, comps, base):
        self.pd = [tuple(c) for c in pd]
        self.n = len(self.pd)
        self.where = {}
        for x, c in enumerate(self.pd):
            for s, e in enumerate(c):
                self.where.setdefault(e, []).append((x, s))
        for e, w in self.where.items():
            if len(w) != 2:
                fail('label %s does not occur twice' % e)
        labels = sorted(self.where)
        if sorted(e for c in comps for e in c) != labels:
            fail('components do not partition the labels')
        # head (incoming end) of every edge from the component order
        self.head = {}
        for comp in comps:
            m = len(comp)
            for j, e in enumerate(comp):
                nxt = comp[(j + 1) % m]
                cands = [(x, s) for (x, s) in self.where[e]
                         if self.pd[x][(s + 2) % 4] == nxt and
                         (x, (s + 2) % 4) in self.where[nxt]]
                if len(cands) == 2:
                    # ambiguous (2-edge component): use slot 0 = incoming,
                    # slot 2 = outgoing of the under-strand
                    c2 = [c for c in cands if c[1] == 0] or \
                         [c for c in cands if c[1] != 2 and
                          any(o[1] == 2 for o in cands)]
                    if len(c2) != 1:
                        fail('cannot orient edge %s' % e)
                    cands = c2
                if len(cands) != 1:
                    fail('component order not consistent with PD at edge %s' % e)
                self.head[e] = cands[0]
        for x, c in enumerate(self.pd):
            if self.head[c[0]] != (x, 0):
                fail('slot 0 of crossing %d is not incoming' % x)
            if self.head[c[2]] == (x, 2):
                fail('slot 2 of crossing %d is incoming' % x)
        self.sign = []
        for x, c in enumerate(self.pd):
            in3 = self.head[c[3]] == (x, 3)
            in1 = self.head[c[1]] == (x, 1)
            if in3 == in1:
                fail('over strand at crossing %d not oriented' % x)
            self.sign.append(1 if in3 else -1)
        self.npos = sum(1 for s in self.sign if s > 0)
        self.nneg = self.n - self.npos
        self.base = base
        self.ncomp = len(comps)
        self._circ = {}

    def pairs(self, x, r):
        return ((0, 1), (2, 3)) if r == 0 else ((0, 3), (1, 2))

    def circles(self, I):
        """Union-find circles of D(I): returns (list of frozensets of labels
        ordered by min label, dict label -> circle index)."""
        got = self._circ.get(I)
        if got is not None:
            return got
        parent = {e: e for e in self.where}

        def find(e):
            while parent[e] != e:
                parent[e] = parent[parent[e]]
                e = parent[e]
            return e
        for x, c in enumerate(self.pd):
            for s, t in self.pairs(x, (I >> x) & 1):
                a, b = find(c[s]), find(c[t])
                if a != b:
                    parent[a] = b
        groups = {}
        for e in self.where:
            groups.setdefault(find(e), set()).add(e)
        circ = sorted((frozenset(g) for g in groups.values()), key=min)
        idx = {}
        for i, g in enumerate(circ):
            for e in g:
                idx[e] = i
        got = (circ, idx)
        self._circ[I] = got
        return got

    def traverse(self, I, start_label):
        """Cyclic list of passages (x, s_in, s_out) along the circle of D(I)
        containing start_label."""
        x, s = self.where[start_label][0]
        seq = []
        start = (x, s)
        while True:
            r = (I >> x) & 1
            t = None
            for a, b in self.pairs(x, r):
                if s == a:
                    t = b
                elif s == b:
                    t = a
            seq.append((x, s, t))
            e = self.pd[x][t]
            o = self.where[e]
            x, s = o[1] if o[0] == (x, t) else o[0]
            if (x, s) == start:
                return seq


def popc(v):
    return bin(v).count('1')


# --------------------------------------------------------------------------
class Cube:
    def __init__(self, D):
        self.D = D
        self.cache = {}

    def edge(self, I, k):
        key = (I, k)
        if key in self.cache:
            return self.cache[key]
        D = self.D
        J = I | (1 << k)
        c = D.pd[k]
        circ0, idx0 = D.circles(I)
        circ1, idx1 = D.circles(J)
        A, B = idx0[c[0]], idx0[c[2]]
        P, Q = idx1[c[0]], idx1[c[1]]          # 1-arcs {0,3} and {1,2}
        rep = {}
        for i, g in enumerate(circ0):
            if i not in (A, B):
                rep[i] = idx1[min(g)]
        if A != B:
            if P != Q:
                fail('merge expected')
            res = ('merge', A, B, P, rep, len(circ0))
        else:
            if P == Q:
                fail('split expected')
            res = ('split', A, P, Q, rep, len(circ0))
        self.cache[key] = res
        return res


def wedge_sort(lst):
    if len(set(lst)) < len(lst):
        return None, 0
    sgn = 1
    for i in range(len(lst)):
        for j in range(i + 1, len(lst)):
            if lst[i] > lst[j]:
                sgn = -sgn
    return tuple(sorted(lst)), sgn


def odd_map(e, wedge):
    """ORS map on a wedge (tuple of circle indices, any order)."""
    if e[0] == 'merge':
        _, A, B, P, rep, _ = e
        img = [P if c in (A, B) else rep[c] for c in wedge]
        t, s = wedge_sort(img)
        return {t: s} if s else {}
    _, A, P, Q, rep, _ = e
    lift = [P if c == A else rep[c] for c in wedge]
    out = {}
    for head, cf in ((P, 1), (Q, -1)):
        t, s = wedge_sort([head] + lift)
        if s:
            out[t] = out.get(t, 0) + cf * s
    return out


def odd_apply(e, elem):
    out = {}
    for w, c in elem.items():
        for t, s in odd_map(e, w).items():
            out[t] = out.get(t, 0) + c * s
    return {t: c for t, c in out.items() if c}


def even_map(e, Xset):
    """Bar-Natan (h=1) map on a labelling given as frozenset of X-circles."""
    if e[0] == 'merge':
        _, A, B, P, rep, _ = e
        rest = frozenset(rep[c] for c in Xset if c not in (A, B))
        if A in Xset or B in Xset:
            return {rest | {P}: 1}          # 1X = X1 = X, XX = hX = X
        return {rest: 1}
    _, A, P, Q, rep, _ = e
    rest = frozenset(rep[c] for c in Xset if c != A)
    if A in Xset:
        return {rest | {P, Q}: 1}           # D(X) = X X
    return {rest | {P}: 1, rest | {Q}: 1, rest: -1}   # D(1) = 1X + X1 - h 11


def ladybug(D, I, k1, k2):
    """Type of a ladybug face, evaluated from the disk containing the arc at
    the LARGER crossing k2 (the rule is symmetric in the two arcs)."""
    circ, idx = D.circles(I)
    lab = D.pd[k1][0]
    seq = D.traverse(I, lab)
    ends = {}
    for i, (x, si, so) in enumerate(seq):
        if x in (k1, k2):
            end = 'T' if {si, so} == {0, 1} else ('H' if {si, so} == {2, 3} else None)
            if end is None:
                fail('ladybug: unexpected arc')
            # crossing centre lies on the left iff s_out follows s_in ccw
            left = (so - si) % 4 == 1
            ends[(x, end)] = (i, left)
    if len(ends) != 4:
        fail('ladybug arcs not on one circle')
    m = len(seq)
    ia, la = ends[(k2, 'T')]
    if ends[(k2, 'H')][1] != la:
        fail('arc leaves circle on both sides')
    step = 1 if la else -1
    i = ia
    tb, hb = ends[(k1, 'T')][0], ends[(k1, 'H')][0]
    for _ in range(m):
        i = (i + step) % m
        if i == tb:
            return 'X'
        if i == hb:
            return 'Y'
    fail('ladybug walk failed')


def check_eps(D, cube, eps_str):
    n = D.n
    if len(eps_str) != n << n:
        fail('eps has wrong length')

    def eps(I, k):
        return 1 if eps_str[I * n + k] == '1' else 0
    counts = {'A': 0, 'C': 0, 'X': 0, 'Y': 0}
    for I in range(1 << n):
        for k1 in range(n):
            if (I >> k1) & 1:
                continue
            for k2 in range(k1 + 1, n):
                if (I >> k2) & 1:
                    continue
                p1 = odd_apply(cube.edge(I | (1 << k1), k2),
                               odd_apply(cube.edge(I, k1), {(): 1}))
                p2 = odd_apply(cube.edge(I | (1 << k2), k1),
                               odd_apply(cube.edge(I, k2), {(): 1}))
                if not p1 and not p2:
                    t = ladybug(D, I, k1, k2)
                elif p1 == p2:
                    t = 'C'
                elif p1 == {w: -c for w, c in p2.items()}:
                    t = 'A'
                else:
                    fail('unclassifiable face')
                counts[t] += 1
                parity = (eps(I, k1) + eps(I | (1 << k1), k2) + eps(I, k2)
                          + eps(I | (1 << k2), k1)) % 2
                want = 0 if t in ('A', 'X') else 1
                if parity != want:
                    fail('eps is not a type-X edge assignment (face %d,%d,%d type %s)'
                         % (I, k1, k2, t))
    return eps, counts


# --------------------------------------------------------------------------
class Even:
    """Reduced even complex in degrees -1, 0, 1 (keys (I, frozenset X-circles))."""

    def __init__(self, D, cube):
        self.D, self.cube = D, cube
        n, nn, npos = D.n, D.nneg, D.npos
        self.q = {}
        self.h = {}
        for I in range(1 << n):
            h = popc(I) - nn
            if h < -1 or h > 1:
                continue
            circ, idx = D.circles(I)
            pb = idx[D.base]
            c = len(circ)
            for m in range(1 << c):
                if not (m >> pb) & 1:
                    continue
                Xs = frozenset(j for j in range(c) if (m >> j) & 1)
                key = (I, Xs)
                self.h[key] = h
                self.q[key] = c - 2 * len(Xs) + popc(I) + npos - 2 * nn + 1

    def d(self, key):
        memo = self.__dict__.setdefault('_memo', {})
        if key in memo:
            return memo[key]
        memo[key] = res = self._d(key)
        return res

    def _d(self, key):
        I, Xs = key
        out = {}
        for k in range(self.D.n):
            if (I >> k) & 1:
                continue
            sg = -1 if popc(I & ((1 << k) - 1)) % 2 else 1
            J = I | (1 << k)
            for t, c in even_map(self.cube.edge(I, k), Xs).items():
                kk = (J, t)
                out[kk] = out.get(kk, 0) + sg * c
        return {kk: c for kk, c in out.items() if c}

    def dvec(self, vec):
        out = {}
        for key, c in vec.items():
            for kk, v in self.d(key).items():
                out[kk] = out.get(kk, 0) + c * v
        return {kk: c for kk, c in out.items() if c}


def odd_d(D, cube, eps, key):
    I, W = key
    out = {}
    for k in range(D.n):
        if (I >> k) & 1:
            continue
        sg = -1 if eps(I, k) else 1
        J = I | (1 << k)
        for t, c in odd_map(cube.edge(I, k), tuple(sorted(W))).items():
            kk = (J, frozenset(t))
            out[kk] = out.get(kk, 0) + sg * c
    return {kk: c for kk, c in out.items() if c}


def canonical_tau(D):
    Io = 0
    for x, s in enumerate(D.sign):
        if s < 0:
            Io |= 1 << x
    circ, idx = D.circles(Io)
    nbr = {i: set() for i in range(len(circ))}
    for x, c in enumerate(D.pd):
        p1, p2 = D.pairs(x, (Io >> x) & 1)
        a, b = idx[c[p1[0]]], idx[c[p2[0]]]
        if a == b:
            fail('oriented resolution has a crossing on one circle')
        nbr[a].add(b)
        nbr[b].add(a)
    colour = {idx[D.base]: 1}
    todo = [idx[D.base]]
    while todo:
        u = todo.pop()
        for v in nbr[u]:
            if v in colour:
                if colour[v] == colour[u]:
                    fail('not bipartite')
            else:
                colour[v] = 3 - colour[u]
                todo.append(v)
    if len(colour) != len(circ):
        fail('diagram not connected: canonical class needs the nesting rule')
    E1 = [i for i in colour if colour[i] == 1]
    E2 = [i for i in colour if colour[i] == 2]
    tau = {}
    for s in range(1 << len(E2)):
        T = [E2[j] for j in range(len(E2)) if (s >> j) & 1]
        tau[(Io, frozenset(E1 + T))] = (-1) ** len(T)
    return tau


# --------------------------------------------------------------------------
def conv_vec(D, entries, coeff=True):
    out = {}
    for ent in entries:
        I, m = ent[0], ent[1]
        Xs = frozenset(j for j in range(m.bit_length()) if (m >> j) & 1)
        out[(I, Xs)] = ent[2] if coeff else 1
    return out


def check_cert(path):
    cert = json.load(open(path))
    if cert.get('format') != 'exact_links_cert_v1':
        fail('unknown format')
    D = Diag(cert['pd'], cert['components'], cert['base'])
    if (D.npos, D.nneg) != (cert['n_plus'], cert['n_minus']):
        fail('crossing signs differ from certificate')
    cube = Cube(D)
    eps, counts = check_eps(D, cube, cert['eps'])
    E = Even(D, cube)
    v = cert['value']
    if (v - (D.ncomp + 1)) % 2:
        fail('value has the wrong parity')
    # tau
    tau = canonical_tau(D)
    if any(k not in E.q or E.h[k] != 0 for k in tau):
        fail('tau not in the reduced complex')
    if E.dvec(tau):
        fail('tau is not a cocycle')
    if tau != conv_vec(D, cert['tau']):
        fail('stored tau differs from the recomputed canonical class')
    gens_m1 = [k for k in E.q if E.h[k] == -1]

    def plus(a, b, s=1):
        out = dict(a)
        for k, c in b.items():
            out[k] = out.get(k, 0) + s * c
        return {k: c for k, c in out.items() if c}

    def odd_cocycle_check(avec, q):
        acc = {}
        for key, c in avec.items():
            I, W = key
            if key not in E.q or E.h[key] != 0 or E.q[key] != q:
                fail('odd vector outside C~^{0,q}')
            for kk, vv in odd_d(D, cube, eps, key).items():
                acc[kk] = acc.get(kk, 0) + c * vv
        return all(c == 0 for c in acc.values())

    # ---- (A)
    A = cert['A']
    q = A['q']
    if q != v:
        fail('A.q != value')
    z, w = conv_vec(D, A['z']), conv_vec(D, A['w'])
    if any(k not in E.h or E.h[k] != -1 for k in w):
        fail('A.w not in D~^{-1}')
    if plus(tau, E.dvec(w)) != z:
        fail('A: z != tau + d w')
    if any(E.q[k] < q for k in z):
        fail('A: z not in F_v')
    a = conv_vec(D, A['a'])
    if not odd_cocycle_check(a, q):
        fail('A: a is not an odd cocycle')
    rho = conv_vec(D, A['rho'], coeff=False)
    lhs = {}
    for k, c in a.items():
        lhs[k] = (lhs.get(k, 0) + c) % 2
    for k, c in z.items():
        if E.q[k] == q:
            lhs[k] = (lhs.get(k, 0) + c) % 2
    rhs = {}
    for k in rho:
        if E.h.get(k) != -1 or E.q[k] != q:
            fail('A: rho outside gr_v D~^{-1}')
        for kk, c in E.d(k).items():
            if E.q[kk] == q:
                rhs[kk] = (rhs.get(kk, 0) + c) % 2
    if {k for k, c in lhs.items() if c} != {k for k, c in rhs.items() if c}:
        fail('A: f(a) - lead_v(z) != d_gr(rho) mod 2')

    # ---- (i) fails at q1
    F = cert['i_fail']
    q1, N = F['q'], F['N']
    wf = conv_vec(D, F['w'])
    if any(E.h.get(k) != 0 or E.q[k] >= q1 for k in wf):
        fail('i_fail: functional not supported in degree 0, filtration < q1')
    for y in gens_m1:
        s = sum(wf.get(k, 0) * c for k, c in E.d(y).items())
        if (N and s % N) or (not N and s):
            fail('i_fail: functional does not vanish on coboundaries')
    s = sum(wf.get(k, 0) * c for k, c in tau.items())
    if (N and s % N == 0) or (not N and s == 0):
        fail('i_fail: functional vanishes on tau')

    if q1 == v + 2:
        if 'B_ii' in cert:
            fail('unexpected B_ii')
        how = '(i) fails for all q >= v+2'
    elif q1 == v + 4:
        B = cert['B_ii']
        q2 = B['q']
        if q2 != v + 2:
            fail('B_ii.q != v+2')
        z0, y0 = conv_vec(D, B['z0']), conv_vec(D, B['y0'])
        if any(E.h.get(k) != -1 for k in y0):
            fail('B_ii: y0 not in degree -1')
        if plus(tau, E.dvec(y0)) != z0:
            fail('B_ii: z0 != tau + d y0')
        if any(E.q[k] < q2 for k in z0):
            fail('B_ii: z0 not in F_{v+2}')
        lam = set(conv_vec(D, B['lam'], coeff=False))
        if any(E.h.get(k) != 0 or E.q[k] != q2 for k in lam):
            fail('B_ii: lambda not on gr_{v+2} D~^0')
        if sum(1 for k in lam if z0.get(k, 0) % 2) % 2 != 1:
            fail('B_ii: lambda(lead z0) != 1')
        for y in gens_m1:
            if E.q[y] != q2:
                continue
            if sum(c for k, c in E.d(y).items() if k in lam and E.q[k] == q2) % 2:
                fail('B_ii: lambda does not kill graded coboundaries')
        kB = B['kB']
        MB, hB = 1 << kB, 1 << (kB - 1)
        wB = conv_vec(D, B['wB'])
        if any(E.h.get(k) != 0 for k in wB):
            fail('B_ii: wB not on D~^0')
        for k in E.q:
            if E.h[k] == 0 and E.q[k] >= q2:
                want = hB if (E.q[k] == q2 and k in lam) else 0
                if (wB.get(k, 0) - want) % MB:
                    fail('B_ii: wB != 2^(k-1) lambda on F_{v+2}')
        for y in gens_m1:
            if sum(wB.get(k, 0) * c for k, c in E.d(y).items()) % MB:
                fail('B_ii: wB does not vanish on coboundaries mod 2^kB')
        ko = B['ko']
        Mo, ho = 1 << ko, 1 << (ko - 1)
        wo = conv_vec(D, B['wo'])
        for k in wo:
            if E.h.get(k) != 1 or E.q[k] != q2:
                fail('B_ii: wo not on C~^{1,v+2}')
        for key in E.q:
            if E.h[key] != 0 or E.q[key] != q2:
                continue
            s = sum(wo.get(kk, 0) * c for kk, c in odd_d(D, cube, eps, key).items())
            want = ho if key in lam else 0
            if (s - want) % Mo:
                fail('B_ii: wo o d_odd != 2^(k-1) lambda o f')
        how = '(ii) fails at v+2 and (i) fails for all q >= v+4'
    else:
        fail('i_fail.q must be v+2 or v+4')
    return v, how, counts


def main(argv):
    ok = True
    for path in argv:
        try:
            v, how, counts = check_cert(path)
            print('%s: ACCEPTED  sc~ = %d  [%s; faces %s]' % (path, v, how, counts))
        except AssertionError as e:
            ok = False
            print('%s: REJECTED  %s' % (path, e))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
