"""Serialisation of certificates (format exact_links_cert_v1, see README.md)."""
import json

CONVENTIONS = {
    'pd': 'X[a,b,c,d]: a incoming under-edge, then counterclockwise; slots 0..3',
    'smoothing': '0-resolution joins slots {0,1},{2,3}; 1-resolution joins {0,3},{1,2}',
    'vertex': 'I = bitmask over crossings in PD order (bit x = smoothing at crossing x)',
    'circles': 'circles of D(I) are numbered 0,1,... in increasing order of their '
               'smallest PD edge label; mask bit j refers to circle j',
    'even': 'reduced Bar-Natan complex at h=1: generators (I,mask) with mask = circles '
            'labelled X (basepoint circle always X), others labelled 1; '
            'm(1,1)=1, m(1,X)=m(X,1)=X, m(X,X)=X; D(1)=1X+X1-11, D(X)=XX; '
            'edge I->I+e_k has sign (-1)^{#{j<k: bit j of I = 1}}',
    'grading': 'h = |I| - n_-; q = #circles - 2|mask| + |I| + n_+ - 2n_- + 1',
    'odd': 'reduced odd complex: generators (I,mask), mask = circles in the wedge '
           '(contains the basepoint circle), wedge taken in increasing circle order; '
           'merge = algebra map; split F(w) = (a1 - a2) ^ w~, a1 = circle through the '
           '1-arc {0,3} at the crossing, a2 = circle through the 1-arc {1,2}; '
           'differential sum_e (-1)^eps(e) F_e with eps as stored',
    'eps': "string of length n*2^n, character I*n+k is eps(I -> I+e_k) in {0,1} "
           "(meaningless if bit k of I is 1)",
    'type_X': 'faces of type A and X even, C and Y odd; ladybug type: arrow of the '
              '0-arc at a crossing from the arc {0,1} (tail) to the arc {2,3} (head); '
              'Delta = disk of S^2 - Z containing arc A, orient Z as boundary of Delta, '
              'walk from the tail of A: X if the tail of B comes first, else Y',
    'f': 'mod-2 identification: odd (I,mask) <-> even (I,mask)',
}


def vec_out(C, vec, with_coeff=True):
    out = []
    for i in sorted(vec, key=lambda i: C.gens[i]):
        c = vec[i]
        if c == 0:
            continue
        I, m = C.gens[i]
        out.append([I, m, int(c)] if with_coeff else [I, m])
    return out


def write_cert(path, name, D, base, result, eps, typ='X'):
    Ce, Co, cert = result['Ce'], result['Co'], result['cert']
    n = D.n
    es = ['0'] * (n << n)
    for (I, k), v in eps.items():
        if v:
            es[I * n + k] = '1'
    out = {
        'format': 'exact_links_cert_v1',
        'name': name,
        'pd': [list(x) for x in D.pd],
        'components': [list(c) for c in D.components],
        'base': base,
        'conventions': CONVENTIONS,
        'n_plus': D.n_plus, 'n_minus': D.n_minus,
        'edge_assignment_type': typ,
        'eps': ''.join(es),
        'value': cert['value'],
        'qstar': cert['qstar'],
        'tau': vec_out(Ce, result['tau']),
    }
    A = cert['A']
    out['A'] = {'q': A['q'], 'z': vec_out(Ce, A['z']), 'w': vec_out(Ce, A['w']),
                'a': vec_out(Co, A['a']), 'rho': vec_out(Ce, A['rho'], False)}
    F = cert['i_fail']
    out['i_fail'] = {'q': F['q'], 'N': F['N'], 'w': vec_out(Ce, F['w'])}
    if 'B_ii' in cert:
        B = cert['B_ii']
        out['B_ii'] = {'q': B['q'], 'z0': vec_out(Ce, B['z0']), 'y0': vec_out(Ce, B['y0']),
                       'lam': vec_out(Ce, B['lam'], False),
                       'kB': B['kB'], 'wB': vec_out(Ce, B['wB']),
                       'ko': B['ko'], 'wo': vec_out(Co, B['wo'])}
    with open(path, 'w') as fh:
        json.dump(out, fh, separators=(',', ':'))
    return out
