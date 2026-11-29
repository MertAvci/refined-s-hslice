"""Load a KnotJob dump (Dump.java format) into integer matrices. Levels k = 0..4 are homological degrees h = -2..2.
d[k] is the matrix of the differential from level k-1 to level k (rows: level k, cols: level k-1).
Even (Bar-Natan, at h = 1) entries are a + b; odd entries a - b, only between generators of equal q."""
def load(path):
    f = open(path); head = f.readline().split(); assert head[0] == 'KJDUMP'
    nl = int(head[4].split('=')[1]); levels = []
    for k in range(nl):
        l = f.readline().split(); n = int(l[2]); gens = []
        for j in range(n):
            g = f.readline().split(); h, q, na = int(g[1]), int(g[2]), int(g[3]); arr = []
            for i in range(na):
                a = f.readline().split(); arr.append((int(a[1]), int(a[2], 16), int(a[3], 16)))
            gens.append((h, q, arr))
        levels.append(gens)
    assert f.readline().strip() == 'END'
    return head, levels

def matrices(levels, k, odd=False):
    """Sparse dict {(row, col): value} for the differential level k-1 -> level k."""
    M = {}
    for r, (h, q, arr) in enumerate(levels[k]):
        for (c, a, b) in arr:
            if odd:
                if levels[k - 1][c][1] != q: continue
                v = a - b
            else:
                v = a + b
            if v: M[(r, c)] = M.get((r, c), 0) + v
    return M
