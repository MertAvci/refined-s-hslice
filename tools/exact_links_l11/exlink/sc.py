"""Computation of sc~(L, k) (Definition A of the preprint) with certificates.

Notation: C = reduced even complex D~ (Bar-Natan, h = 1, X on the basepoint
circle, reduced q = Khovanov q + 1), O = reduced odd complex C~ = (C_o . X){+1}.
Both are built in homological degrees -2..2 (only d^{-1}, d^0 enter the
definition) and simplified by Gaussian elimination (filtered for C, i.e. only
q-degree preserving unit entries are cancelled).  All decisions are made on the
small reduced complexes; every certificate is mapped back to the original
complexes and re-verified there with exact integer arithmetic.
"""
import time
from .complexes import (Cube, build_complex, edge_assignment, canonical_tau,
                        check_d2)
from .reduce import Reduction
from .intlin import (solve_int, int_kernel, solve_row_mod, f2_reduce_basis,
                     f2_express, f2_separating_functional)


class SCError(Exception):
    pass


def _apply_d(C, vec):
    out = {}
    for i, v in vec.items():
        if v:
            for j, w in C.dout[i].items():
                out[j] = out.get(j, 0) + v * w
    return {k: x for k, x in out.items() if x}


def _functional_on_image(C, om, src_gens, mod=None):
    """For each generator y in src_gens return om(d y) (optionally mod)."""
    res = {}
    for y in src_gens:
        s = 0
        for x, w in C.dout[y].items():
            o = om.get(x)
            if o:
                s += o * w
        if mod:
            s %= mod
        res[y] = s
    return res


def _bits(vec, pos):
    t = 0
    for x, v in vec.items():
        if v % 2:
            p = pos.get(x)
            if p is not None:
                t |= 1 << p
    return t


def compute_sc(D, base, typ='X', verbose=False, cert=True):
    t_start = time.time()
    info = {}
    cube = Cube(D)
    eps, ftype, counts = edge_assignment(cube, typ)
    info['face_counts'] = counts
    Ce = build_complex(D, 'even', hrange=(-2, 2), reduced=True, base=base,
                       deformed=True, cube=cube)
    Co = build_complex(D, 'odd', hrange=(-2, 2), reduced=True, base=base,
                       eps=eps, cube=cube)
    info['sizes_even'] = {h: sum(1 for x in Ce.hdeg if x == h) for h in range(-2, 3)}
    info['sizes_odd'] = {h: sum(1 for x in Co.hdeg if x == h) for h in range(-2, 3)}
    # mod-2 agreement of odd differential with the graded even differential
    for i, g in enumerate(Co.gens):
        j = Ce.index[g]
        assert Ce.qdeg[j] == Co.qdeg[i] and Ce.hdeg[j] == Co.hdeg[i]
        ev = {Co.index[Ce.gens[t]]: v for t, v in Ce.dout[j].items()
              if Ce.qdeg[t] == Ce.qdeg[j] and v % 2}
        od = {t: v for t, v in Co.dout[i].items() if v % 2}
        if set(ev) != set(od):
            raise SCError('odd and even complexes disagree mod 2')
    tau, lab = canonical_tau(D, cube, Ce, base)
    if _apply_d(Ce, tau):
        raise SCError('tau is not a cocycle')
    t0 = time.time()
    Re = Reduction(Ce, filtered=True)
    Ro = Reduction(Co, filtered=True)
    info['reduced_even'] = len(Re.gens)
    info['reduced_odd'] = len(Ro.gens)
    info['t_reduce'] = time.time() - t0
    qd, hd = Ce.qdeg, Ce.hdeg
    E_m1 = Re.gens_in(-1)
    E_0 = Re.gens_in(0)
    tau_r = Re.F(tau, 0)

    # ---------------- condition (i): q* ----------------
    degs = sorted({qd[x] for x in E_0} | {qd[x] for x in E_m1} | {qd[x] for x in tau})
    q = max(degs) + 2
    fail_cert = {}     # q -> (w on original C^0, N)
    qstar = None
    y0r = None
    while True:
        low0 = [x for x in E_0 if qd[x] < q]
        lowm1 = [y for y in E_m1 if qd[y] < q]
        A = Re.matrix(lowm1, low0)
        b = [-tau_r.get(x, 0) for x in low0]
        res = solve_int(A, b, len(low0), len(lowm1))
        if res[0] == 'ok':
            qstar = q
            y0r = {y: v for y, v in zip(lowm1, res[1]) if v}
            break
        _, w, N = res
        wr = {x: v for x, v in zip(low0, w) if v}
        fail_cert[q] = (wr, N)
        q -= 2
        if q < min(degs) - 4:
            raise SCError('no q with condition (i)?')
    info['qstar'] = qstar
    # z0 in the reduced complex and in the original complex
    z0r = dict(tau_r)
    for x, v in _apply_d(Re_view(Re), y0r).items():
        z0r[x] = z0r.get(x, 0) + v
    z0r = {x: v for x, v in z0r.items() if v}
    assert all(qd[x] >= qstar for x in z0r)
    z0 = Re.G(z0r, 0)
    y0 = Re.H(tau, 0)
    for y, v in Re.G(y0r, -1).items():
        y0[y] = y0.get(y, 0) + v
    y0 = {y: v for y, v in y0.items() if v}
    chk = _apply_d(Ce, y0)
    for x, v in tau.items():
        chk[x] = chk.get(x, 0) + v
    chk = {x: v for x, v in chk.items() if v}
    if chk != z0:
        raise SCError('z0 != tau + d y0 in the original complex')
    if any(qd[x] < qstar for x in z0):
        raise SCError('z0 not in F_q*')

    # ---------------- condition (ii) at q* ----------------
    q = qstar
    Vp = [x for x in E_0 if qd[x] == q]
    posp = {x: i for i, x in enumerate(Vp)}
    t_r = _bits(z0r, posp)
    gens_bits = []
    gens_desc = []
    # (a) graded coboundaries in the reduced complex
    for y in E_m1:
        if qd[y] == q:
            vb = _bits(Re.dout[y], posp)
            gens_bits.append(vb)
            gens_desc.append(('gr', y))
    # (b) leading parts of coboundaries in F_q coming from below
    low0 = [x for x in E_0 if qd[x] < q]
    lowm1 = [y for y in E_m1 if qd[y] < q]
    A = Re.matrix(lowm1, low0)
    kb, klinv = int_kernel(A, len(low0), len(lowm1))
    Bgens = []
    for kv in kb:
        kd = {y: v for y, v in zip(lowm1, kv) if v}
        bd = _apply_d(Re_view(Re), kd)
        assert all(qd[x] >= q for x in bd)
        Bgens.append((kd, bd))
        gens_bits.append(_bits(bd, posp))
        gens_desc.append(('B', len(Bgens) - 1))
    # (c) reductions of integral odd cocycles in bidegree (0, q)
    O0 = [x for x in Ro.gens_in(0) if Co.qdeg[x] == q]
    O1 = [x for x in Ro.gens_in(1) if Co.qdeg[x] == q]
    M = Ro.matrix(O0, O1)
    okb, oklinv = int_kernel(M, len(O1), len(O0))
    Ogens = []
    for kv in okb:
        ar = {x: v for x, v in zip(O0, kv) if v}
        a_orig = Ro.G(ar, 0)
        if _apply_d(Co, a_orig):
            raise SCError('mapped odd cocycle is not a cocycle')
        o_even = {Ce.index[Co.gens[x]]: (v % 2) for x, v in a_orig.items() if v % 2}
        phi_o = Re.F(o_even, 0)
        Ogens.append((a_orig, o_even))
        gens_bits.append(_bits(phi_o, posp))
        gens_desc.append(('O', len(Ogens) - 1))
    info['dimV_reduced'] = len(Vp)
    info['n_B_gens'] = len(Bgens)
    info['n_odd_gens'] = len(Ogens)
    basis = f2_reduce_basis(gens_bits)
    comb = f2_express(basis, t_r)
    result = {'info': info, 'qstar': qstar, 'base': base, 'typ': typ}
    ii_holds = comb is not None
    v = qstar if ii_holds else qstar - 2
    result['value'] = v
    info['ii_at_qstar'] = ii_holds
    if not cert:
        info['time'] = time.time() - t_start
        return result

    # ---------------- certificates (original complexes) ----------------
    certd = {'value': v, 'qstar': qstar}
    # (C)/(B)(i): failure of (i) at q*+2 (covers every q >= q*+2)
    wr, N = fail_cert[qstar + 2]
    wfun = Re.FT(wr, 0)
    if N:
        wfun = {x: c % N for x, c in wfun.items() if c % N}
    certd['i_fail'] = {'q': qstar + 2, 'w': wfun, 'N': N}
    if ii_holds:
        # (A) at v = q*: build z, w, a, rho from the combination
        alpha, beta, rho_r = [], [], {}
        for idx in range(len(gens_bits)):
            if (comb >> idx) & 1:
                kind, j = gens_desc[idx]
                if kind == 'gr':
                    rho_r[j] = 1
                elif kind == 'B':
                    beta.append(j)
                else:
                    alpha.append(j)
        a_chk = {}
        for j in alpha:
            for x, c in Ogens[j][0].items():
                a_chk[x] = a_chk.get(x, 0) + c
        a_chk = {x: c for x, c in a_chk.items() if c}
        z = dict(z0)
        w = dict(y0)
        for j in beta:
            kd, bd = Bgens[j]
            pre = Re.G(kd, -1)
            bo = Re.G(bd, 0)
            for x, c in bo.items():
                z[x] = z.get(x, 0) + c
            for y, c in pre.items():
                w[y] = w.get(y, 0) + c
        z = {x: c for x, c in z.items() if c}
        w = {y: c for y, c in w.items() if c}
        # x = f(a) - lead_q(z)  (mod 2), rho = (G rho')_q - (H x)_q
        xv = {}
        for xo, c in a_chk.items():
            xe = Ce.index[Co.gens[xo]]
            xv[xe] = (xv.get(xe, 0) + c) % 2
        for xe, c in z.items():
            if qd[xe] == q:
                xv[xe] = (xv.get(xe, 0) + c) % 2
        xv = {k: 1 for k, c in xv.items() if c % 2}
        rho = {}
        for y, c in Re.G(rho_r, -1).items():
            if qd[y] == q and c % 2:
                rho[y] = (rho.get(y, 0) + 1) % 2
        for y, c in Re.H(xv, 0).items():
            if qd[y] == q and c % 2:
                rho[y] = (rho.get(y, 0) + 1) % 2
        rho = {y: 1 for y, c in rho.items() if c}
        certd['A'] = {'q': q, 'z': z, 'w': w, 'a': a_chk, 'rho': rho}
    else:
        certd['A'] = {'q': v, 'z': z0, 'w': y0, 'a': {}, 'rho': {}}
        # (B)(ii): failure of (ii) at q*
        lam_r_bits = f2_separating_functional(gens_bits, t_r, len(Vp))
        if lam_r_bits is None:
            raise SCError('no separating functional')
        lam_r = {Vp[i]: 1 for i in range(len(Vp)) if (lam_r_bits >> i) & 1}
        lam_full = Re.FT(lam_r, 0)
        lam = {x: 1 for x, c in lam_full.items() if qd[x] == q and c % 2}
        # 2-adic functional for the even side: solve on the reduced complex
        wB = None
        for k in range(1, 12):
            Mk = 1 << k
            half = 1 << (k - 1)
            cvec = []
            for y in lowm1:
                s = 0
                for x, c in Re.dout[y].items():
                    if qd[x] == q and x in lam_r:
                        s += c
                cvec.append((-half * s) % Mk)
            sol = solve_row_mod(A, cvec, Mk, len(low0), len(lowm1))
            if sol is not None:
                wr2 = {x: c for x, c in zip(low0, sol) if c % Mk}
                for x in lam_r:
                    wr2[x] = half
                wfull = Re.FT(wr2, 0)
                wB = ({x: c % Mk for x, c in wfull.items() if c % Mk}, k)
                break
        if wB is None:
            raise SCError('no 2-adic even functional found')
        # odd side
        lam_o = {Co.index[Ce.gens[x]]: 1 for x in lam}
        lam_or = Ro.GT(lam_o, 0)
        lam_or = {x: 1 for x, c in lam_or.items() if c % 2 and Co.qdeg[x] == q}
        wo = None
        for k in range(1, 12):
            Mk = 1 << k
            half = 1 << (k - 1)
            cvec = [(half if x in lam_or else 0) for x in O0]
            sol = solve_row_mod(M, cvec, Mk, len(O1), len(O0))
            if sol is not None:
                wr3 = {x: c for x, c in zip(O1, sol) if c % Mk}
                w1 = Ro.FT(wr3, 1)
                nu = Ro.HT(lam_o, 1)
                wfin = {}
                for x, c in w1.items():
                    wfin[x] = c
                for x, c in nu.items():
                    if c % 2:
                        wfin[x] = wfin.get(x, 0) - half
                wo = ({x: c % Mk for x, c in wfin.items() if c % Mk}, k)
                break
        if wo is None:
            raise SCError('no 2-adic odd functional found')
        certd['B_ii'] = {'q': q, 'z0': z0, 'y0': y0, 'lam': lam,
                         'wB': wB[0], 'kB': wB[1], 'wo': wo[0], 'ko': wo[1]}
    result['cert'] = certd
    result['Ce'] = Ce
    result['Co'] = Co
    result['tau'] = tau
    result['eps'] = eps
    info['time'] = time.time() - t_start
    return result


class Re_view:
    """Adapter so that _apply_d can use the reduced differential."""

    def __init__(self, R):
        self.dout = R.dout
