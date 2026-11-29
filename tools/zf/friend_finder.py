"""Our own 0-friend finder (28 Nov 2026), ported without Sage from N. Dunfield and S. Gong's find_0_friends.py
(code and data, Harvard Dataverse doi:10.7910/DVN/YBDTBT), Section 5 of their paper:

  in the 0-surgery Z_K (hyperbolic), take the closed geodesics of length <= MAX_LEN whose class generates
  H_1(Z_K) = Z; drill each one; if the drilled manifold is not E_K and some short slope (length < 4, distance 1 from
  the homological longitude) fills it to S^3, it is the exterior of a 0-friend K'.

Every friend found this way has its exterior oriented from Z_K, so its chirality matches K's (no correction needed).
Its diagram comes from exterior_to_link and is mirrored if the isometry to the friend exterior reverses orientation.
Use: friends(name_or_link, max_len) -> list of dicts with the friend's PD code and data."""
import os, sys
import snappy
sys.path.insert(0, os.path.expanduser('~/spc4-lab/tools/rbg'))
from rbg_search import homological_longitude, is_three_sphere
from rbg import orientation_dets, best_diagram


def abel_map(G):
    """phi: words -> Z, the abelianization of a group with H_1 = Z (exact kernel of the exponent-sum matrix)."""
    import sympy
    gens = list(G.generators()); n = len(gens)

    def vec(w):
        v = [0] * n
        for ch in w:
            v[gens.index(ch.lower())] += 1 if ch.islower() else -1
        return v
    R = sympy.Matrix([vec(r) for r in G.relators()]) if G.relators() else sympy.zeros(0, n)
    ker = R.nullspace() if R.rows else [sympy.eye(n)[:, i] for i in range(n)]
    if len(ker) != 1:
        raise ValueError(f'b_1 = {len(ker)}, expected 1')
    v = ker[0]
    den = sympy.ilcm(*[sympy.fraction(x)[1] for x in v]); v = [int(x * den) for x in v]
    g = sympy.igcd(*v); v = [x // g for x in v]
    return lambda w: sum(a * b for a, b in zip(vec(w), v))


def is_knot_exterior(F):
    if F.homology().elementary_divisors() != [0]:
        return None
    try:
        slopes = F.short_slopes(4.0)[0]
    except RuntimeError:
        slopes = []
    a, b = homological_longitude(F)
    for s in slopes:
        s = (int(s[0]), int(s[1]))
        if abs(a * s[1] - b * s[0]) != 1:
            continue
        T = snappy.Triangulation(F); T.dehn_fill(s)
        if is_three_sphere(T):
            return s
    return None


def friends(knot, max_len=3.0, diagrams=True, max_friends=None):
    if sys.getrecursionlimit() < 50000:
        sys.setrecursionlimit(50000)                              # as DG do
    E = snappy.ManifoldHP(knot.exterior() if hasattr(knot, 'exterior') else snappy.Manifold(knot))
    M = E.copy(); M.dehn_fill((0, 1))
    if M.solution_type(enum=True) != 1:
        return []
    G = M.fundamental_group(False, False, False)
    phi = abel_map(G)
    geos = None
    for _ in range(5):
        try:
            geos = M.length_spectrum(max_len, grouped=False, include_words=True); break
        except RuntimeError:
            M.randomize()
    out = []
    for g in geos or []:
        if abs(phi(g.word)) != 1:
            continue
        try:
            F = M.drill_word(g.word).filled_triangulation()
            if F.solution_type(enum=True) not in (1, 2):
                continue
            Fm = snappy.Manifold(F)
            if abs(float(Fm.volume()) - float(E.volume())) < 1e-8:
                try:
                    if Fm.is_isometric_to(snappy.Manifold(E)):
                        continue                                   # that is K itself
                except RuntimeError:
                    pass
            s = is_knot_exterior(F)
            if not s:
                continue
            F.dehn_fill(s); F.set_peripheral_curves('fillings'); F.dehn_fill((0, 0))
            Fm = snappy.Manifold(F)
            rec = dict(length=complex(g.length), volume=float(Fm.volume()), isosig=Fm.triangulation_isosig())
            if diagrams:
                L = best_diagram(Fm.exterior_to_link())
                dets = orientation_dets(L.exterior(), Fm)
                if dets == {-1}:
                    L = L.mirror()
                rec.update(crossings=len(L.crossings), orientation=sorted(dets),
                           PD=[tuple(c) for c in L.PD_code()])
            out.append(rec)
            if max_friends and len(out) >= max_friends:
                break
        except Exception as e:
            out.append(dict(error=f'{type(e).__name__}: {str(e)[:80]}'))
    return out
