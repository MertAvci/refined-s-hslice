"""RBG links -> pairs of 0-friends (K_B, K_G). Library, 28 Nov 2026; generalizes runs/pilot/rebuild.py.

A super-special RBG link L = (R, r) u (B, 0) u (G, 0) has R u B and R u G both Hopf links [Dunfield-Gong, friends.tex
483-486]. Surgery on a Hopf link with framings (r, 0) gives S^3, so the exterior of K_B is the exterior of L with R
filled at slope r and G at slope 0 (B stays a cusp); symmetrically for K_G. Diagrams come from SnapPy's certified
exterior_to_link. Chirality is checked, not assumed: the diagram's exterior must be orientation-preservingly isometric
to the filled manifold (cusp maps of determinant +1); if only reversing isometries exist, the diagram is mirrored.
Checks returned with every pair: R unique; each filled manifold's meridian filling has trivial pi_1; both knots'
0-surgeries are isometric to the surgery on L."""
import snappy, spherogram


def _sig(X):
    try:
        return X.isometry_signature()
    except Exception:
        return None


def is_hopf(L, i, j, tries=3):
    if abs(L.linking_matrix()[i][j]) != 1:
        return False
    for _ in range(tries):
        s = L.sublink([i, j]); s.simplify('global')
        if len(s.crossings) == 2:
            return True
    return False


def best_diagram(K, tries=6):
    best = None
    for _ in range(tries):
        c = K.copy(); c.simplify('global')
        if best is None or len(c.crossings) < len(best.crossings):
            best = c
    return best


def orientation_dets(A, B):
    """Set of cusp-map determinants over all isometries A -> B (empty if not isometric or not decidable)."""
    try:
        isos = A.is_isometric_to(B, return_isometries=True)
    except Exception:
        return set()
    return {int(round(float(m[0, 0] * m[1, 1] - m[0, 1] * m[1, 0]))) for i in isos for m in i.cusp_maps()}


def knot_from_fill(M, keep, slopes):
    N = M.copy()
    N.dehn_fill([slopes[i] if i != keep else (0, 0) for i in range(3)])
    N = N.filled_triangulation()
    S = N.copy(); S.dehn_fill((1, 0))
    meridian_ok = S.fundamental_group().num_generators() == 0
    K = best_diagram(N.exterior_to_link(check_answer=True))
    dets = orientation_dets(K.exterior(), N)
    mirrored = False
    if dets == {-1}:
        K = K.mirror(); mirrored = True
    return N, K, dict(meridian_ok=meridian_ok, orientation=sorted(dets), mirrored=mirrored)


def pair(code, r):
    """Build (K_B, K_G) from the alphabetical DT code of a super-special RBG link with R-framing r."""
    L = spherogram.Link('DT:' + code)
    if len(L.link_components) != 3:
        raise ValueError('not a 3-component link')
    Rs = [i for i in range(3) if all(is_hopf(L, i, j) for j in range(3) if j != i)]
    if len(Rs) != 1:
        raise ValueError(f'R not unique: {Rs}')
    R = Rs[0]; B, G = [i for i in range(3) if i != R]
    M = L.exterior()
    slopes = {R: (r, 1), B: (0, 1), G: (0, 1)}
    _, KB, cB = knot_from_fill(M, B, slopes)
    _, KG, cG = knot_from_fill(M, G, slopes)
    Z = M.copy(); Z.dehn_fill([slopes[i] for i in range(3)])
    zero = lambda K: (lambda E: (E.dehn_fill((0, 1)), E)[1])(K.exterior())

    def iso(A, B):                      # isometry_signature fails on many closed manifolds; test directly
        try:
            return bool(A.is_isometric_to(B))
        except Exception:
            return None
    zb, zg = iso(zero(KB), Z), iso(zero(KG), Z)
    checks = dict(R=R, B=cB, G=cG, zero_surgeries_match=(zb and zg) if None not in (zb, zg) else None)
    return KB, KG, checks
