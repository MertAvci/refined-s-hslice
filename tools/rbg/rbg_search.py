"""Find a super-special RBG link for a pair of 0-friends and return its framing r (28 Nov 2026).

Ported, without Sage, from the method and code of N. Dunfield and S. Gong ("Ribbon concordances and slice
obstructions", code and data, Harvard Dataverse doi:10.7910/DVN/YBDTBT, code/rbg.py: blue_green_exteriors,
BlueGreenExterior.search_for_nice_dual_curves, _drilled_manifold_is_super_special, and their helper tests).

Difference from theirs: we never draw the link. r is read off in the frame of the base knot's exterior E_K (the frame
of our chirality check): the drilled red cusp has surgery slope (1, 0); its meridian m is the short slope whose filling
(with the blue and green meridians) gives S^3; its Seifert longitude l is the homological longitude of R's exterior.
With (m, l) positively oriented (det +1), (1, 0) = +-(r m + l), so r = -l_1 / m_1. In our convention (nogo_corollary.md),
r > 0 means Nakamura's transfer lands on the CP^2 side, r < 0 on the CP^2-bar side, r = 0 on both."""
import snappy


def normalize_slope(a, b=None):
    if b is None:
        a, b = a
    a, b = int(a), int(b)
    if a * b == 0:
        a, b = abs(a), abs(b)
    elif b < 0:
        a, b = -a, -b
    return (a, b)


def homological_longitude(M):
    """Sage-free: the slope (p, q) on the unique complete cusp with p*m + q*l = 0 in H_1(M; Q), computed from the
    abelianized presentation of pi_1 (exponent sums) by exact fraction arithmetic."""
    from fractions import Fraction
    from math import gcd
    G = M.fundamental_group()
    gens = list(G.generators()); n = len(gens)
    def vec(w):
        v = [0] * n
        for ch in w:
            v[gens.index(ch.lower())] += 1 if ch.islower() else -1
        return v
    rows = [[Fraction(x) for x in vec(r)] for r in G.relators()]
    basis, pivots = [], []                                  # row-reduced basis of the relator span over Q
    for r in rows:
        r = r[:]
        for b, c in zip(basis, pivots):
            if r[c]:
                f = r[c] / b[c]; r = [x - f * y for x, y in zip(r, b)]
        c = next((i for i, x in enumerate(r) if x), None)
        if c is not None:
            basis.append(r); pivots.append(c)
    def residue(v):
        v = [Fraction(x) for x in v]
        for b, c in zip(basis, pivots):
            if v[c]:
                f = v[c] / b[c]; v = [x - f * y for x, y in zip(v, b)]
        return v
    cusp = [i for i, c in enumerate(M.cusp_info('is_complete')) if c]
    assert len(cusp) == 1, 'need exactly one complete cusp'
    m, l = G.peripheral_curves()[cusp[0]]
    rm, rl = residue(vec(m)), residue(vec(l))
    if not any(rl):
        return (0, 1)
    if not any(rm):
        return (1, 0)
    i = next(i for i, x in enumerate(rl) if x)
    p_, q_ = rl[i], -rm[i]                                   # p*rm + q*rl = 0
    assert all(p_ * a + q_ * b == 0 for a, b in zip(rm, rl)), 'residues not proportional'
    den = p_.denominator * q_.denominator // gcd(p_.denominator, q_.denominator)
    P, Q = int(p_ * den), int(q_ * den); g = gcd(P, Q)
    return normalize_slope(P // g, Q // g)


def matvec(A, v):
    return (int(A[0, 0]) * v[0] + int(A[0, 1]) * v[1], int(A[1, 0]) * v[0] + int(A[1, 1]) * v[1])


def is_Z_homology_solid_torus(M):
    if True not in M.cusp_info('is_complete'):
        return False
    return M.homology().elementary_divisors() == [0]


def is_three_sphere(M):
    T = M
    order = T.homology().order()
    if order == 'infinite' or order > 1:
        return False
    for _ in range(2):
        if T.fundamental_group().num_generators() == 0:
            return True
        F = T.filled_triangulation()
        if F.fundamental_group().num_generators() == 0:
            return True
        T.randomize()
    return False


def is_hopf_link_exterior(M):
    if M.num_cusps() != 2 or M.solution_type() == 'all tetrahedra positively oriented':
        return False
    G = M.fundamental_group()
    if G.num_generators() > 2 or G.num_relators() != 1:
        return False
    return G.relators()[0] in ['abAB', 'bABa', 'ABab', 'BabA', 'aBAb', 'BAba', 'AbaB', 'baBA']


def blue_green(EK, EKp, max_seg=12):
    """Yield 2-cusped manifolds E (blue = K's cusp, green = drilled) encoding the pair, with peripheral data."""
    blue_merid, green_merid = (1, 0), (1, 0)
    blue_long = homological_longitude(EK)
    green_long = homological_longitude(EKp)
    gvol = float(EKp.volume())
    for d in EK.dual_curves(max_seg):
        E = EK.drill(d)
        E1 = E.copy(); E1.dehn_fill(blue_long, 0); E1 = E1.filled_triangulation()
        if not is_Z_homology_solid_torus(E1):
            continue
        try:
            if abs(float(E1.volume()) - gvol) > 1e-8 or E1.solution_type().startswith('contains'):
                continue
            isos = EKp.is_isometric_to(E1, return_isometries=True)
        except Exception:
            continue
        if isos:
            A = isos[0].cusp_maps()[0]
            yield (snappy.Manifold(E), blue_merid, blue_long, normalize_slope(matvec(A, green_merid)),
                   normalize_slope(matvec(A, green_long)))


def super_special_r(E3, bm, bl, gm, gl, max_red=12):
    """E3: 3-cusped, red cusp first (drilled; surgery slope (1, 0)). Return r if super-special, else None."""
    E1 = E3.copy(); E1.dehn_fill(bm, 1); E1 = E1.filled_triangulation()
    if not is_hopf_link_exterior(E1):
        return None
    E2 = E3.copy(); E2.dehn_fill(gm, 2); E2 = E2.filled_triangulation()
    if not is_hopf_link_exterior(E2):
        return None
    if E3.solution_type().startswith('contains'):
        return None
    for merid in E3.short_slopes(max_red, first_cusps=[0])[0]:
        m = (int(merid[0]), int(merid[1]))
        F = E3.copy(); F.dehn_fill([m, bm, gm])
        if not is_three_sphere(F):
            continue
        ok = True
        for i, target in ((1, normalize_slope(bl)), (2, normalize_slope(gl))):
            F4 = F.copy(); F4.dehn_fill((0, 0), i)
            if homological_longitude(F4) != target:
                ok = False; break
        if not ok:
            continue
        F5 = F.copy(); F5.dehn_fill((0, 0), 0)                # R's exterior in S^3
        l = homological_longitude(F5)
        det = m[0] * l[1] - m[1] * l[0]
        if det == -1:
            l = (-l[0], -l[1]); det = 1
        if det != 1 or m[1] == 0 or (-l[1]) % m[1]:
            continue
        r = -l[1] // m[1]
        if abs(r * m[0] + l[0]) != 1:                         # (1, 0) must equal +-(r m + l)
            continue
        return r
    return None


def find_r(EK, EKp, max_seg=12, radius=6.0, limit=None):
    """Search as Dunfield-Gong do; return the list of r values found (first per blue-green manifold)."""
    found = []
    for E, bm, bl, gm, gl in blue_green(EK, EKp, max_seg):
        for curve in E.dual_curves(max_seg):
            if float(curve.filled_length.real()) > radius:
                break
            E3 = E.drill(curve)
            E3._reindex_cusps([1, 2, 0])
            try:
                r = super_special_r(E3, bm, bl, gm, gl)
            except Exception:
                r = None
            if r is not None:
                found.append(r)
                if limit and len(found) >= limit:
                    return found
                break
    return found
