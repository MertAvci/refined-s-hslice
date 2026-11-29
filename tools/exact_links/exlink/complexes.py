"""Even (Bar-Natan, h=1) and odd (Ozsvath-Rasmussen-Szabo) Khovanov complexes.

Generators are pairs (I, mask): I = vertex of the cube (bit x = smoothing at
crossing x), mask = subset of the circles of D(I) (bit j set <=> circle j is
labelled X in the even complex, resp. circle j occurs in the wedge in the odd
complex).  Gradings (cohomological):
    hdeg = |I| - n_-,
    q    = (#circles - 2|mask|) + |I| + n_+ - 2 n_-   (+1 for the reduced complexes).
The reduced complexes are spanned by the masks containing the basepoint circle
(X_p D for the even complex, C_o . X for the odd complex).
"""
from .diagram import RES_PARTNER


def popcount(x):
    return bin(x).count('1')


def sort_sign(lst):
    """Return (sorted tuple, sign of the sorting permutation); 0 if repeated."""
    lst = list(lst)
    if len(set(lst)) != len(lst):
        return None, 0
    sgn = 1
    # insertion sort counting swaps
    a = lst[:]
    for i in range(1, len(a)):
        j = i
        while j > 0 and a[j - 1] > a[j]:
            a[j - 1], a[j] = a[j], a[j - 1]
            sgn = -sgn
            j -= 1
    return tuple(a), sgn


class Cube:
    """Resolution data of a diagram, cached per vertex."""

    def __init__(self, D):
        self.D = D
        self.n = D.n
        self._res = {}
        self._edge = {}

    def res(self, I):
        r = self._res.get(I)
        if r is None:
            circles, col = self.D.resolution(I)
            reps = []
            for passages in circles:
                x, s_in, s_out = passages[0]
                reps.append(self.D.pd[x][s_in])
            r = (circles, col, reps)
            self._res[I] = r
        return r

    def ncirc(self, I):
        return len(self.res(I)[0])

    def circle_of_label(self, I, lab):
        return self.res(I)[1][lab]

    def edge(self, I, k):
        """Edge I -> I + e_k (bit k of I is 0).

        Returns dict with kind 'm' (merge) or 's' (split), circles involved and
        the image map of the other circles.  For a split, a1 is the circle of
        D(I') through the 1-smoothing arc {0,3} at k and a2 the one through
        {1,2}; the (rotated) arrow points from a1 to a2, so F(1) = a1 - a2.
        For the 0-smoothing arc at k (used for ladybug types) the arrow points
        from the arc {0,1} (tail) to the arc {2,3} (head).
        """
        key = (I, k)
        e = self._edge.get(key)
        if e is not None:
            return e
        assert not (I >> k) & 1
        J = I | (1 << k)
        D = self.D
        cr = D.pd[k]
        circles, col, reps = self.res(I)
        circles2, col2, reps2 = self.res(J)
        cA = col[cr[0]]          # circle through the 0-arc {0,1}
        cA1 = col[cr[1]]
        cB = col[cr[2]]          # circle through the 0-arc {2,3}
        cB1 = col[cr[3]]
        assert cA == cA1 and cB == cB1
        a1 = col2[cr[0]]         # 1-arc {0,3}
        a1b = col2[cr[3]]
        a2 = col2[cr[1]]         # 1-arc {1,2}
        a2b = col2[cr[2]]
        assert a1 == a1b and a2 == a2b
        img = []
        for j in range(len(circles)):
            if j in (cA, cB):
                img.append(None)
            else:
                img.append(col2[reps[j]])
        if cA != cB:
            assert a1 == a2, 'merge must give one circle'
            e = {'kind': 'm', 'cA': cA, 'cB': cB, 'c': a1, 'img': img,
                 'nc': len(circles), 'nc2': len(circles2)}
            assert len(circles2) == len(circles) - 1
        else:
            assert a1 != a2, 'split must give two circles'
            e = {'kind': 's', 'c': cA, 'a1': a1, 'a2': a2, 'img': img,
                 'nc': len(circles), 'nc2': len(circles2)}
            assert len(circles2) == len(circles) + 1
        self._edge[key] = e
        return e


# ----------------------------------------------------------------------------
# even maps
def even_edge_map(e, mask, deformed):
    """Bar-Natan map (h=1 if deformed, else Khovanov) on a basis element.

    mask: bit j = X on circle j.  Returns list of (newmask, coeff)."""
    img = e['img']
    base = 0
    for j, t in enumerate(img):
        if t is not None and (mask >> j) & 1:
            base |= 1 << t
    if e['kind'] == 'm':
        xa = (mask >> e['cA']) & 1
        xb = (mask >> e['cB']) & 1
        c = e['c']
        if xa == 0 and xb == 0:
            return [(base, 1)]
        if xa + xb == 1:
            return [(base | (1 << c), 1)]
        # X * X = h X
        return [(base | (1 << c), 1)] if deformed else []
    else:
        a1, a2 = e['a1'], e['a2']
        if (mask >> e['c']) & 1:
            return [(base | (1 << a1) | (1 << a2), 1)]
        out = [(base | (1 << a1), 1), (base | (1 << a2), 1)]
        if deformed:
            out.append((base, -1))
        return out


# ----------------------------------------------------------------------------
# odd maps on wedge basis (mask = set of circles, wedge in increasing order)
def mask_to_list(mask):
    out = []
    j = 0
    while mask:
        if mask & 1:
            out.append(j)
        mask >>= 1
        j += 1
    return out


def odd_edge_map_list(e, S):
    """Unsigned ORS map F_e on the wedge of the circles in list S (any order).

    Returns list of (sorted tuple, coeff)."""
    img = e['img']
    if e['kind'] == 'm':
        cA, cB, c = e['cA'], e['cB'], e['c']
        lst = []
        for j in S:
            lst.append(c if j in (cA, cB) else img[j])
        t, sg = sort_sign(lst)
        if sg == 0:
            return []
        return [(t, sg)]
    else:
        c, a1, a2 = e['c'], e['a1'], e['a2']
        lift = [a1 if j == c else img[j] for j in S]
        out = []
        for a, s0 in ((a1, 1), (a2, -1)):
            t, sg = sort_sign([a] + lift)
            if sg != 0:
                out.append((t, s0 * sg))
        return out


def odd_edge_map(e, mask):
    S = mask_to_list(mask)
    res = []
    for t, cf in odd_edge_map_list(e, S):
        m = 0
        for j in t:
            m |= 1 << j
        res.append((m, cf))
    return res


def apply_odd_elem(e, elem):
    out = {}
    for S, cf in elem.items():
        for t, c2 in odd_edge_map_list(e, list(S)):
            out[t] = out.get(t, 0) + cf * c2
    return {k: v for k, v in out.items() if v}


# ----------------------------------------------------------------------------
# face types and edge assignments
def ladybug_type(cube, I00, k1, k2):
    """Type 'X' or 'Y' of a ladybug face, by the rule derived from the
    pictures of [SSS, (2.?)] / [ORS, Fig. 2]: let Delta be the disk of
    S^2 - Z containing the arc A (crossing k1), orient Z as the boundary of
    Delta (Delta on the left), walk along Z from the tail of A; the face is X
    if the first endpoint of B (crossing k2) reached is its tail, Y if it is
    its head.  Checked against the same rule with the roles of A and B swapped.
    """
    circles, col, reps = cube.res(I00)
    pos = {}   # (k, 'tail'/'head') -> (circle, index, side)
    for ci, passages in enumerate(circles):
        for idx, (x, s_in, s_out) in enumerate(passages):
            if x not in (k1, k2):
                continue
            arc = frozenset((s_in, s_out))
            if arc == frozenset((0, 1)):
                end = 'tail'
            elif arc == frozenset((2, 3)):
                end = 'head'
            else:
                raise AssertionError('not a 0-smoothing arc')
            side = 'L' if s_out == (s_in + 1) % 4 else 'R'
            assert s_out in ((s_in + 1) % 4, (s_in - 1) % 4)
            pos[(x, end)] = (ci, idx, side)
    Z = {pos[(k, e)][0] for k in (k1, k2) for e in ('tail', 'head')}
    assert len(Z) == 1, 'ladybug arcs not on one circle'
    m = len(circles[next(iter(Z))])

    def first_hit(kA, kB):
        _, ia, sa = pos[(kA, 'tail')]
        _, iah, sah = pos[(kA, 'head')]
        assert sa == sah, 'arc A leaves Z on both sides'
        _, ibt, sb = pos[(kB, 'tail')]
        _, ibh, sbh = pos[(kB, 'head')]
        assert sb == sbh, 'arc B leaves Z on both sides'
        assert sa != sb, 'ladybug arcs on the same side'
        step = 1 if sa == 'L' else -1
        i = ia
        for _ in range(m):
            i = (i + step) % m
            if i == ibt:
                return 'X'
            if i == ibh:
                return 'Y'
            assert i != iah, 'endpoints do not alternate'
        raise AssertionError

    t1 = first_hit(k1, k2)
    t2 = first_hit(k2, k1)
    assert t1 == t2, 'ladybug rule not symmetric'
    return t1


def face_type(cube, I00, k1, k2):
    e1 = cube.edge(I00, k1)
    e2 = cube.edge(I00 | (1 << k1), k2)
    e3 = cube.edge(I00, k2)
    e4 = cube.edge(I00 | (1 << k2), k1)
    one = {(): 1}
    p1 = apply_odd_elem(e2, apply_odd_elem(e1, one))
    p2 = apply_odd_elem(e4, apply_odd_elem(e3, one))
    if not p1 and not p2:
        # ladybug: both edges out of I00 are splits of the same circle
        assert e1['kind'] == 's' and e3['kind'] == 's' and e1['c'] == e3['c']
        return ladybug_type(cube, I00, k1, k2)
    if p1 == p2:
        return 'C'
    if p1 == {k: -v for k, v in p2.items()}:
        return 'A'
    raise AssertionError('face is neither A, C nor a ladybug')


def edge_assignment(cube, typ='X'):
    """Edge assignment eps'(I,k) in {0,1} (eps = (-1)^eps') with
    sum over a face == psi(face) mod 2, psi = 0 on A and `typ` faces, 1 on C
    and the other ladybug type (ORS: 'type X' = A,X even, C,Y odd).
    Returns (eps dict, face type dict, counts)."""
    n = cube.n
    N = 1 << n
    ftype = {}
    for I in range(N):
        for k1 in range(n):
            if (I >> k1) & 1:
                continue
            for k2 in range(k1 + 1, n):
                if (I >> k2) & 1:
                    continue
                ftype[(I, k1, k2)] = face_type(cube, I, k1, k2)

    def psi(t):
        if t == 'A' or t == typ:
            return 0
        return 1

    eps = {}
    for k in range(n):
        low = (1 << k) - 1
        verts = [I for I in range(N) if not (I >> k) & 1]
        verts.sort(key=lambda I: popcount(I & low))
        for I in verts:
            if I & low == 0:
                eps[(I, k)] = 0
                continue
            j = (I & -I).bit_length() - 1
            J = I ^ (1 << j)
            f = ftype[(J, j, k)]
            eps[(I, k)] = (psi(f) - eps[(J, j)] - eps[(J, k)]
                           - eps[(J | (1 << k), j)]) % 2
    # verify every face
    for (I, k1, k2), t in ftype.items():
        s = (eps[(I, k1)] + eps[(I | (1 << k1), k2)] + eps[(I, k2)]
             + eps[(I | (1 << k2), k1)]) % 2
        if s != psi(t):
            raise AssertionError('edge assignment inconsistent at face %r (%s)'
                                 % ((I, k1, k2), t))
    counts = {}
    for t in ftype.values():
        counts[t] = counts.get(t, 0) + 1
    return eps, ftype, counts


# ----------------------------------------------------------------------------
class Complex:
    """Cochain complex with integer differential stored sparsely.

    gens[i] = (I, mask); hdeg[i], qdeg[i]; dout[i] = {j: coeff}."""

    def __init__(self):
        self.gens = []
        self.hdeg = []
        self.qdeg = []
        self.index = {}
        self.dout = []

    def add_gen(self, g, h, q):
        self.index[g] = len(self.gens)
        self.gens.append(g)
        self.hdeg.append(h)
        self.qdeg.append(q)
        self.dout.append({})

    def __len__(self):
        return len(self.gens)


def build_complex(D, kind, hrange=None, reduced=True, base=None, deformed=True,
                  eps=None, cube=None):
    """kind 'even' (Bar-Natan h=1 if deformed, else Khovanov) or 'odd'.

    hrange = (lo, hi): homological degrees to include (inclusive)."""
    if cube is None:
        cube = Cube(D)
    n = D.n
    nm, npl = D.n_minus, D.n_plus
    if hrange is None:
        hrange = (-nm, n - nm)
    lo, hi = hrange
    C = Complex()
    verts = [I for I in range(1 << n) if lo <= popcount(I) - nm <= hi]
    verts.sort(key=lambda I: (popcount(I), I))
    for I in verts:
        nc = cube.ncirc(I)
        h = popcount(I) - nm
        pb = cube.circle_of_label(I, base) if reduced else None
        for mask in range(1 << nc):
            if reduced and not (mask >> pb) & 1:
                continue
            q = nc - 2 * popcount(mask) + popcount(I) + npl - 2 * nm
            if reduced:
                q += 1
            C.add_gen((I, mask), h, q)
    for i, (I, mask) in enumerate(C.gens):
        if C.hdeg[i] >= hi:
            continue
        for k in range(n):
            if (I >> k) & 1:
                continue
            e = cube.edge(I, k)
            J = I | (1 << k)
            if kind == 'even':
                sgn = -1 if popcount(I & ((1 << k) - 1)) % 2 else 1
                terms = even_edge_map(e, mask, deformed)
            else:
                sgn = -1 if eps[(I, k)] else 1
                terms = odd_edge_map(e, mask)
            row = C.dout[i]
            for m2, cf in terms:
                j = C.index[(J, m2)]
                v = row.get(j, 0) + sgn * cf
                if v:
                    row[j] = v
                else:
                    row.pop(j, None)
    return C


def check_d2(C):
    for i in range(len(C)):
        acc = {}
        for j, a in C.dout[i].items():
            for k, b in C.dout[j].items():
                acc[k] = acc.get(k, 0) + a * b
        for v in acc.values():
            if v:
                return False
    return True


def canonical_tau(D, cube, C, base):
    """Lee/Rasmussen canonical cocycle tau in the reduced even complex C:
    circles of the oriented resolution labelled e1 = X, e2 = 1 - X alternately
    across every crossing, e1 on the basepoint circle (connected diagram)."""
    if not D.connected:
        raise NotImplementedError('split diagram: Rasmussen nesting rule needed')
    Io = D.oriented_resolution()
    circles, col, reps = cube.res(Io)
    nc = len(circles)
    adj = [set() for _ in range(nc)]
    for x, cr in enumerate(D.pd):
        r = (Io >> x) & 1
        # the two smoothing arcs at x
        arcs = [(0, 1), (2, 3)] if r == 0 else [(0, 3), (1, 2)]
        c1 = col[cr[arcs[0][0]]]
        c2 = col[cr[arcs[1][0]]]
        assert c1 != c2, 'oriented resolution: both arcs on one circle'
        adj[c1].add(c2)
        adj[c2].add(c1)
    pb = col[base]
    lab = {pb: 1}            # 1 = e1, 2 = e2
    stack = [pb]
    while stack:
        u = stack.pop()
        for v in adj[u]:
            want = 3 - lab[u]
            if v in lab:
                assert lab[v] == want, 'oriented resolution graph not bipartite'
            else:
                lab[v] = want
                stack.append(v)
    assert len(lab) == nc
    # expand: e1 = X, e2 = 1 - X
    e1mask = 0
    e2 = []
    for j in range(nc):
        if lab[j] == 1:
            e1mask |= 1 << j
        else:
            e2.append(j)
    vec = {}
    for sub in range(1 << len(e2)):
        m = e1mask
        sg = 1
        for t, j in enumerate(e2):
            if (sub >> t) & 1:
                m |= 1 << j
                sg = -sg
        vec[C.index[(Io, m)]] = sg
    return vec, lab
