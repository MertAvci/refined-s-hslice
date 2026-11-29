"""Planar diagrams from PD codes (KnotAtlas/SnapPy convention).

X[a,b,c,d]: a = incoming under-edge, then the other three edge-ends in
counterclockwise order.  Slots 0,1,2,3 of a crossing are these four ends.

Smoothings (Khovanov/Bar-Natan convention, checked below against the oriented
resolution): the 0-resolution joins slots {0,1} and {2,3} (the A-smoothing),
the 1-resolution joins slots {0,3} and {1,2}.
"""
import re
from collections import defaultdict

RES_PARTNER = {0: {0: 1, 1: 0, 2: 3, 3: 2},   # 0-smoothing
               1: {0: 3, 3: 0, 1: 2, 2: 1}}   # 1-smoothing


def parse_input_line(line):
    """Parse 'NAME = PD[...] ; COMPONENTS[[...],...] ; BASE e'."""
    line = line.strip()
    name, rest = line.split('=', 1)
    name = name.strip()
    parts = [p.strip() for p in rest.split(';')]
    pd = parse_pd(parts[0])
    comps = None
    base = None
    for p in parts[1:]:
        if p.startswith('COMPONENTS'):
            inner = p[len('COMPONENTS'):].strip()
            comps = [[int(t) for t in re.findall(r'-?\d+', grp)]
                     for grp in re.findall(r'\[([^\[\]]*)\]', inner)]
        elif p.startswith('BASE'):
            base = int(p.split()[1])
    return name, pd, comps, base


def parse_pd(s):
    xs = re.findall(r'X\[([^\]]*)\]', s)
    return [tuple(int(t) for t in x.split(',')) for x in xs]


def pd_string(pd):
    return 'PD[' + ','.join('X[%d,%d,%d,%d]' % tuple(x) for x in pd) + ']'


class Diagram:
    def __init__(self, pd, components=None, base=None):
        self.pd = [tuple(x) for x in pd]
        self.n = len(self.pd)
        n = self.n
        occ = defaultdict(list)            # label -> [(x, slot), (x, slot)]
        for x, cr in enumerate(self.pd):
            assert len(cr) == 4
            for s, lab in enumerate(cr):
                occ[lab].append((x, s))
        for lab, o in occ.items():
            if len(o) != 2:
                raise ValueError('label %r occurs %d times' % (lab, len(o)))
        self.occ = dict(occ)
        self.labels = sorted(self.occ)

        # ---- orientation of edges: head[lab] = (x, slot) where lab enters x
        head = {}
        visited = set()
        self.components = []
        # components as through-strands (slot s <-> slot s+2)
        def walk(lab, hd):
            seq = []
            cur, h = lab, hd
            while True:
                seq.append((cur, h))
                x, s = h
                s2 = (s + 2) % 4
                nxt = self.pd[x][s2]
                o = self.occ[nxt]
                # tail of nxt is (x, s2); its head is the other occurrence
                if o[0] == (x, s2):
                    h2 = o[1]
                elif o[1] == (x, s2):
                    h2 = o[0]
                else:
                    raise AssertionError
                if nxt == lab:
                    if h2 != hd:
                        raise ValueError('inconsistent orientation walk')
                    break
                cur, h = nxt, h2
                if len(seq) > 2 * n + 2:
                    raise ValueError('walk does not close')
            return seq

        comp_of = {}
        given = components
        lab_to_given = {}
        if given is not None:
            for ci, comp in enumerate(given):
                for lab in comp:
                    lab_to_given[lab] = ci
            if sorted(lab_to_given) != self.labels:
                raise ValueError('COMPONENTS do not cover the PD labels exactly')
        for lab in self.labels:
            if lab in comp_of:
                continue
            # collect the through-strand component containing lab (unoriented)
            comp_labels = self._strand_labels(lab)
            # find an incoming under occurrence (slot 0) to orient
            start = None
            for l2 in comp_labels:
                for (x, s) in self.occ[l2]:
                    if s == 0:
                        start = (l2, (x, s))
                        break
                if start:
                    break
            if start is None:
                # never an under-strand: use the given component order
                if given is None:
                    raise ValueError('cannot orient a component that is never under')
                gc = given[lab_to_given[lab]]
                if len(gc) < 3:
                    raise ValueError('ambiguous orientation of short over-only component')
                seqs = [walk(gc[0], h) for h in self.occ[gc[0]]]
                good = [sq for sq in seqs if [l for l, _ in sq] == gc]
                if len(good) != 1:
                    raise ValueError('given component order not realisable')
                seq = good[0]
            else:
                seq = walk(*start)
                # rotate so that it starts at the smallest label, for determinism
            ci = len(self.components)
            labs = [l for l, _ in seq]
            for l, h in seq:
                head[l] = h
                comp_of[l] = ci
            self.components.append(labs)
        self.head = head
        self.comp_of = comp_of
        # check the given components' cyclic order against the walk
        if given is not None:
            self.given_components = given
            for gc in given:
                ci = comp_of[gc[0]]
                labs = self.components[ci]
                if sorted(labs) != sorted(gc):
                    raise ValueError('given component is not a through-strand component')
                i0 = labs.index(gc[0])
                rot = labs[i0:] + labs[:i0]
                if rot != gc:
                    raise ValueError('given component order disagrees with PD orientation: %r vs %r' % (gc, rot))
            # reorder our components to follow the given order
            order = [comp_of[gc[0]] for gc in given]
            self.components = [given[i] for i in range(len(given))]
            self.comp_of = {lab: i for i, gc in enumerate(given) for lab in gc}

        # ---- crossing signs
        self.sign = []
        for x, cr in enumerate(self.pd):
            # under strand: slot 0 must be a head
            if head[cr[0]] != (x, 0):
                # slot 0 label might occur twice at x (loop): check
                raise ValueError('slot 0 of crossing %d is not incoming' % x)
            if head[cr[3]] == (x, 3) and head[cr[1]] != (x, 1):
                self.sign.append(+1)       # over strand d -> b
            elif head[cr[1]] == (x, 1) and head[cr[3]] != (x, 3):
                self.sign.append(-1)       # over strand b -> d
            else:
                raise ValueError('cannot determine sign of crossing %d' % x)
        self.n_plus = sum(1 for e in self.sign if e > 0)
        self.n_minus = n - self.n_plus

        # ---- basepoint
        self.base = base
        if base is not None:
            if base not in self.occ:
                raise ValueError('BASE label not in PD')
            self.base_comp = self.comp_of[base]

        # ---- planarity / connectivity checks
        self._check_planar()

    def _strand_labels(self, lab):
        seen = [lab]
        cur = lab
        # unoriented through-strand closure
        stack = [lab]
        found = {lab}
        while stack:
            l = stack.pop()
            for (x, s) in self.occ[l]:
                l2 = self.pd[x][(s + 2) % 4]
                if l2 not in found:
                    found.add(l2)
                    stack.append(l2)
        return sorted(found)

    def _check_planar(self):
        n = self.n
        # darts (x, s); sigma: next slot ccw; alpha: other end of the edge
        other = {}
        for lab, (o1, o2) in self.occ.items():
            other[o1] = o2
            other[o2] = o1
        seen = set()
        faces = 0
        for x in range(n):
            for s in range(4):
                if (x, s) in seen:
                    continue
                faces += 1
                d = (x, s)
                while d not in seen:
                    seen.add(d)
                    y, t = other[d]
                    d = (y, (t + 1) % 4)
        # connectivity of the 4-valent graph
        adj = defaultdict(set)
        for lab, (o1, o2) in self.occ.items():
            adj[o1[0]].add(o2[0])
            adj[o2[0]].add(o1[0])
        comp = {0}
        stack = [0]
        while stack:
            u = stack.pop()
            for v in adj[u]:
                if v not in comp:
                    comp.add(v)
                    stack.append(v)
        self.connected = (len(comp) == n)
        self.faces = faces
        if self.connected and faces != n + 2:
            raise ValueError('PD code is not planar (faces=%d, n=%d)' % (faces, n))

    # ------------------------------------------------------------------
    def resolution(self, I):
        """Circles of the complete resolution I (bit x = smoothing at x).

        Returns (circles, circ_of_label) where each circle is a list of
        passages (x, s_in, s_out): the circle arrives at crossing x through
        slot s_in and leaves through slot s_out along the smoothing arc.
        The traversal direction of each circle is arbitrary but fixed.
        """
        n = self.n
        circ_of_label = {}
        circles = []
        used = set()      # (x, s) half-edges already traversed (as s_in)
        for lab in self.labels:
            if lab in circ_of_label:
                continue
            ci = len(circles)
            passages = []
            # start: travel along lab towards one of its ends
            start_end = self.occ[lab][0]
            x, s = start_end
            cur_lab = lab
            while True:
                circ_of_label[cur_lab] = ci
                r = (I >> x) & 1
                s_out = RES_PARTNER[r][s]
                passages.append((x, s, s_out))
                nxt = self.pd[x][s_out]
                o = self.occ[nxt]
                # leave x through (x, s_out) along nxt, arrive at other end
                if o[0] == (x, s_out):
                    x2, s2 = o[1]
                else:
                    x2, s2 = o[0]
                cur_lab = nxt
                x, s = x2, s2
                if (x, s) == start_end and cur_lab == lab:
                    break
                if len(passages) > 4 * n + 4:
                    raise AssertionError('circle traversal does not close')
            circles.append(passages)
        return circles, circ_of_label

    def oriented_resolution(self):
        I = 0
        for x, e in enumerate(self.sign):
            if e < 0:
                I |= 1 << x
        return I


def check_oriented_resolution(D):
    """The oriented resolution must be the 0-smoothing at positive crossings."""
    for x, cr in enumerate(D.pd):
        ins = {s for s in range(4) if D.head[cr[s]] == (x, s)}
        outs = set(range(4)) - ins
        r = 0 if D.sign[x] > 0 else 1
        for s in range(4):
            t = RES_PARTNER[r][s]
            assert (s in ins) != (t in ins), 'oriented smoothing mismatch at %d' % x
