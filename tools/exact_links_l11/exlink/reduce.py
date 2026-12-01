"""Gaussian elimination (cancellation of unit entries) with a replayable log.

One step cancels an entry phi = d(b)_c = +-1 with b in degree i, c in degree
i+1 (and, for filtered complexes, q(b) == q(c)).  Writing d(b) = phi c + gamma
and delta(x) = coefficient of c in d(x) (x != b), the new complex has
D' = D - gamma phi^{-1} delta and the maps
    f : C -> C'   f(b) = 0, f(c) = -phi^{-1} gamma, identity otherwise,
    g : C' -> C   g(x) = x - phi^{-1} delta(x) b  (x in degree i), inclusion otherwise,
    h : C -> C    h(c) = -phi^{-1} b, zero otherwise,
satisfy f g = id, g f - id = d h + h d.  For filtered complexes with
q(b) = q(c) all three are filtered.  Composites over the log:
    F = f_N ... f_1,  G = g_1 ... g_N,  H = sum_k G_{k-1} h_k F_{k-1},
with G F - id = dH + Hd.
"""


def _dot(a, b):
    if len(a) > len(b):
        a, b = b, a
    s = 0
    for k, v in a.items():
        w = b.get(k)
        if w:
            s += v * w
    return s


class Reduction:
    def __init__(self, C, filtered=True, verbose=False):
        self.C = C
        N = len(C)
        hdeg, qdeg = C.hdeg, C.qdeg
        dout = [dict(r) for r in C.dout]
        din = [dict() for _ in range(N)]
        for i in range(N):
            for j, v in dout[i].items():
                din[j][i] = v
        alive = [True] * N
        log = []
        # work queue: generators whose outgoing row may contain a pivot
        order = sorted(range(N), key=lambda i: (hdeg[i], qdeg[i], i))
        queue = list(reversed(order))
        inq = [True] * N
        while queue:
            b = queue.pop()
            inq[b] = False
            if not alive[b]:
                continue
            rowb = dout[b]
            best = None
            for c, v in rowb.items():
                if (v == 1 or v == -1) and (not filtered or qdeg[c] == qdeg[b]):
                    cost = (len(din[c]) - 1) * (len(rowb) - 1)
                    if best is None or cost < best[0]:
                        best = (cost, c, v)
                        if cost == 0:
                            break
            if best is None:
                continue
            _, c, phi = best
            gamma = {y: v for y, v in rowb.items() if y != c}
            delta = {x: v for x, v in din[c].items() if x != b}
            for x, dx in delta.items():
                rowx = dout[x]
                f = dx * phi
                for y, gy in gamma.items():
                    nv = rowx.get(y, 0) - f * gy
                    if nv:
                        rowx[y] = nv
                        din[y][x] = nv
                    else:
                        if y in rowx:
                            del rowx[y]
                            del din[y][x]
                if not inq[x]:
                    inq[x] = True
                    queue.append(x)
            for g in (b, c):
                for y in dout[g]:
                    din[y].pop(g, None)
                for x in din[g]:
                    dout[x].pop(g, None)
                dout[g] = {}
                din[g] = {}
                alive[g] = False
            log.append((hdeg[b], b, c, phi, gamma, delta))
        self.log = log
        self.alive = alive
        self.dout = dout
        self.din = din
        self.gens = [i for i in range(N) if alive[i]]
        if verbose:
            print('reduction: %d -> %d generators, %d steps' % (N, len(self.gens), len(log)))

    # ---------------- vector passes ----------------
    def F(self, vec, deg):
        """Image under F of a vector in hom degree deg (original -> reduced)."""
        v = {k: x for k, x in vec.items() if x}
        for (i, b, c, phi, gamma, delta) in self.log:
            if i + 1 == deg:
                vc = v.pop(c, 0)
                if vc:
                    f = vc * phi
                    for y, g in gamma.items():
                        nv = v.get(y, 0) - f * g
                        if nv:
                            v[y] = nv
                        else:
                            v.pop(y, None)
            elif i == deg:
                v.pop(b, None)
        return v

    def G(self, vec, deg):
        """Image under G of a vector of the reduced complex (-> original)."""
        v = {k: x for k, x in vec.items() if x}
        for (i, b, c, phi, gamma, delta) in reversed(self.log):
            if i == deg:
                s = _dot(delta, v)
                if s:
                    v[b] = -phi * s
        return v

    def H(self, vec, deg):
        """H applied to an original vector of degree deg (result in deg-1)."""
        v = {k: x for k, x in vec.items() if x}
        ws = {}
        for k, (i, b, c, phi, gamma, delta) in enumerate(self.log):
            if i + 1 == deg:
                vc = v.pop(c, 0)
                if vc:
                    ws[k] = -phi * vc
                    f = vc * phi
                    for y, g in gamma.items():
                        nv = v.get(y, 0) - f * g
                        if nv:
                            v[y] = nv
                        else:
                            v.pop(y, None)
            elif i == deg:
                v.pop(b, None)
        acc = {}
        for k in range(len(self.log) - 1, -1, -1):
            i, b, c, phi, gamma, delta = self.log[k]
            if i == deg - 1:
                s = _dot(delta, acc)
                if s:
                    acc[b] = -phi * s
                if k in ws:
                    nv = acc.get(b, 0) + ws[k]
                    if nv:
                        acc[b] = nv
                    else:
                        acc.pop(b, None)
        return acc

    # ---------------- functional passes ----------------
    def FT(self, om, deg):
        """om o F for a functional om on the reduced complex in degree deg."""
        w = {k: x for k, x in om.items() if x}
        for (i, b, c, phi, gamma, delta) in reversed(self.log):
            if i + 1 == deg:
                s = _dot(gamma, w)
                if s:
                    w[c] = -phi * s
            elif i == deg:
                w.pop(b, None)
        return w

    def GT(self, om, deg):
        """om o G for a functional om on the original complex in degree deg."""
        w = {k: x for k, x in om.items() if x}
        for (i, b, c, phi, gamma, delta) in self.log:
            if i == deg:
                wb = w.pop(b, 0)
                if wb:
                    for x, dx in delta.items():
                        nv = w.get(x, 0) - phi * dx * wb
                        if nv:
                            w[x] = nv
                        else:
                            w.pop(x, None)
            elif i + 1 == deg:
                w.pop(c, None)
        return w

    def HT(self, om, deg):
        """om o H for a functional om on original degree deg-1 (result: degree deg)."""
        ell = {k: x for k, x in om.items() if x}
        ms = {}
        for k, (i, b, c, phi, gamma, delta) in enumerate(self.log):
            if i == deg - 1:
                eb = ell.pop(b, 0)
                if eb:
                    ms[k] = -phi * eb
                    for x, dx in delta.items():
                        nv = ell.get(x, 0) - phi * dx * eb
                        if nv:
                            ell[x] = nv
                        else:
                            ell.pop(x, None)
            elif i + 1 == deg - 1:
                ell.pop(c, None)
        S = {}
        for k in range(len(self.log) - 1, -1, -1):
            i, b, c, phi, gamma, delta = self.log[k]
            if i + 1 == deg:
                s = _dot(gamma, S)
                if s:
                    S[c] = -phi * s
                if k in ms:
                    nv = S.get(c, 0) + ms[k]
                    if nv:
                        S[c] = nv
                    else:
                        S.pop(c, None)
            elif i == deg:
                S.pop(b, None)
        return S

    # ---------------- reduced complex access ----------------
    def gens_in(self, deg):
        return [i for i in self.gens if self.C.hdeg[i] == deg]

    def matrix(self, src, tgt):
        """Dense matrix (list of rows) of d' from generator list src to tgt:
        rows indexed by tgt, columns by src."""
        ti = {t: r for r, t in enumerate(tgt)}
        M = [[0] * len(src) for _ in tgt]
        for cidx, s in enumerate(src):
            for t, v in self.dout[s].items():
                r = ti.get(t)
                if r is not None:
                    M[r][cidx] = v
        return M
