"""Self-check of a certificate against the original complexes (exact arithmetic)."""


def _d(C, vec):
    out = {}
    for i, v in vec.items():
        if v:
            for j, w in C.dout[i].items():
                out[j] = out.get(j, 0) + v * w
    return {k: x for k, x in out.items() if x}


def verify(Ce, Co, tau, cert):
    qd = Ce.qdeg
    hd = Ce.hdeg
    v = cert['value']
    errs = []
    # (A)
    A = cert['A']
    q = A['q']
    if q != v:
        errs.append('A.q != value')
    z, w, a, rho = A['z'], A['w'], A['a'], A['rho']
    if any(hd[y] != -1 for y in w):
        errs.append('A.w not in degree -1')
    zz = _d(Ce, w)
    for x, c in tau.items():
        zz[x] = zz.get(x, 0) + c
    zz = {x: c for x, c in zz.items() if c}
    if zz != {x: c for x, c in z.items() if c}:
        errs.append('A: z != tau + d w')
    if any(qd[x] < q for x in z):
        errs.append('A: z not in F_q')
    if any(Co.hdeg[x] != 0 or Co.qdeg[x] != q for x in a):
        errs.append('A: a not in C~^{0,q}')
    if _d(Co, a):
        errs.append('A: a not an odd cocycle')
    lhs = {}
    for xo, c in a.items():
        xe = Ce.index[Co.gens[xo]]
        lhs[xe] = (lhs.get(xe, 0) + c) % 2
    for xe, c in z.items():
        if qd[xe] == q:
            lhs[xe] = (lhs.get(xe, 0) + c) % 2
    drho = {}
    for y in rho:
        if hd[y] != -1 or qd[y] != q:
            errs.append('A: rho outside gr_q D^-1')
        for x, c in Ce.dout[y].items():
            if qd[x] == q:
                drho[x] = (drho.get(x, 0) + c) % 2
    lhs = {x for x, c in lhs.items() if c % 2}
    drho = {x for x, c in drho.items() if c % 2}
    if lhs != drho:
        errs.append('A: f(a) - lead(z) != d_gr(rho) mod 2')
    # (i) failure
    F = cert['i_fail']
    q1, wf, N = F['q'], F['w'], F['N']
    if any(qd[x] >= q1 or hd[x] != 0 for x in wf):
        errs.append('i_fail: support not in degree < q1')
    for y in range(len(Ce)):
        if hd[y] != -1:
            continue
        s = 0
        for x, c in Ce.dout[y].items():
            o = wf.get(x)
            if o:
                s += o * c
        if (N and s % N) or (not N and s):
            errs.append('i_fail: w does not kill coboundaries')
            break
    s = sum(wf.get(x, 0) * c for x, c in tau.items())
    if (N and s % N == 0) or (not N and s == 0):
        errs.append('i_fail: w(tau) == 0')
    if q1 == v + 2:
        if 'B_ii' in cert:
            errs.append('unexpected B_ii')
    elif q1 == v + 4:
        B = cert.get('B_ii')
        if B is None:
            errs.append('missing B_ii')
        else:
            q2 = B['q']
            if q2 != v + 2:
                errs.append('B_ii.q != value+2')
            z0, y0, lam = B['z0'], B['y0'], B['lam']
            zz = _d(Ce, y0)
            for x, c in tau.items():
                zz[x] = zz.get(x, 0) + c
            zz = {x: c for x, c in zz.items() if c}
            if zz != {x: c for x, c in z0.items() if c}:
                errs.append('B_ii: z0 != tau + d y0')
            if any(qd[x] < q2 for x in z0):
                errs.append('B_ii: z0 not in F_q')
            if any(qd[x] != q2 or hd[x] != 0 for x in lam):
                errs.append('B_ii: lambda support')
            if sum(1 for x in lam if z0.get(x, 0) % 2) % 2 != 1:
                errs.append('B_ii: lambda(lead z0) != 1')
            # lambda kills graded coboundaries
            for y in range(len(Ce)):
                if hd[y] != -1 or qd[y] != q2:
                    continue
                s = sum(c for x, c in Ce.dout[y].items() if x in lam and qd[x] == q2)
                if s % 2:
                    errs.append('B_ii: lambda does not kill d_gr')
                    break
            kB, wB = B['kB'], B['wB']
            MB, half = 1 << kB, 1 << (kB - 1)
            for x, c in wB.items():
                if hd[x] != 0:
                    errs.append('B_ii: wB support')
                    break
            for x in range(len(Ce)):
                if hd[x] != 0 or qd[x] < q2:
                    continue
                want = half if (qd[x] == q2 and x in lam) else 0
                if (wB.get(x, 0) - want) % MB:
                    errs.append('B_ii: wB wrong on F_q')
                    break
            for y in range(len(Ce)):
                if hd[y] != -1:
                    continue
                s = 0
                for x, c in Ce.dout[y].items():
                    o = wB.get(x)
                    if o:
                        s += o * c
                if s % MB:
                    errs.append('B_ii: wB does not kill coboundaries')
                    break
            ko, wo = B['ko'], B['wo']
            Mo, halfo = 1 << ko, 1 << (ko - 1)
            lam_o = {Co.index[Ce.gens[x]] for x in lam}
            for x in range(len(Co)):
                if Co.hdeg[x] != 0 or Co.qdeg[x] != q2:
                    continue
                s = 0
                for u, c in Co.dout[x].items():
                    o = wo.get(u)
                    if o:
                        s += o * c
                want = halfo if x in lam_o else 0
                if (s - want) % Mo:
                    errs.append('B_ii: wo condition fails')
                    break
    else:
        errs.append('i_fail.q not in {v+2, v+4}')
    return errs
