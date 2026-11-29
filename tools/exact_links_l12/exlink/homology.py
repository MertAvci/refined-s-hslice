"""Integral cohomology of graded complexes (validation against KnotJob)."""
from collections import defaultdict
import flint
from .reduce import Reduction


def _snf_diag(M, m, n):
    if m == 0 or n == 0:
        return []
    A = flint.fmpz_mat(m, n, [x for row in M for x in row])
    S = A.snf()
    out = []
    for i in range(min(m, n)):
        v = int(S[i, i])
        if v:
            out.append(abs(v))
    return out


def cohomology(C):
    """Returns dict (h, q) -> (rank, [torsion orders]) for a graded complex."""
    R = Reduction(C, filtered=True)
    hd, qd = C.hdeg, C.qdeg
    blocks = defaultdict(list)
    for i in R.gens:
        blocks[(hd[i], qd[i])].append(i)
    # check gradedness of the reduced differential
    for i in R.gens:
        for j in R.dout[i]:
            assert qd[j] == qd[i] and hd[j] == hd[i] + 1
    diag = {}
    for (h, q), src in blocks.items():
        tgt = blocks.get((h + 1, q), [])
        M = R.matrix(src, tgt)
        diag[(h, q)] = _snf_diag(M, len(tgt), len(src))
    res = {}
    for (h, q), src in blocks.items():
        rk_out = len(diag[(h, q)])
        dprev = diag.get((h - 1, q), [])
        rk_in = len(dprev)
        free = len(src) - rk_out - rk_in
        tors = sorted(s for s in dprev if s > 1)
        if free or tors:
            res[(h, q)] = (free, tors)
    return res


def format_poly(res):
    """KnotJob-like strings: free part and torsion part (dict order -> poly)."""
    free = {}
    tors = defaultdict(dict)
    for (h, q), (f, ts) in res.items():
        if f:
            free[(h, q)] = f
        for t in ts:
            tors[t][(h, q)] = tors[t].get((h, q), 0) + 1
    return free, dict(tors)


def parse_knotjob_poly(s):
    """Parse 't^-2 q^-6 + 2 t q^2 + 1' into {(h, q): coeff}."""
    out = {}
    s = s.strip()
    if not s or s == '0':
        return out
    for term in s.split('+'):
        term = term.strip()
        parts = term.split()
        coeff = 1
        h = 0
        q = 0
        for p in parts:
            if p.startswith('t'):
                h = int(p[2:]) if p.startswith('t^') else 1
            elif p.startswith('q'):
                q = int(p[2:]) if p.startswith('q^') else 1
            else:
                coeff = int(p)
        out[(h, q)] = out.get((h, q), 0) + coeff
    return out
