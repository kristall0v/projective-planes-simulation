"""Construction of finite projective planes PG(2, q) for q = 2^k.

A point is an equivalence class of nonzero triples (x, y, z) in GF(q)^3
modulo scalar multiplication; the canonical representative is the triple whose
first nonzero coordinate equals 1.  A line is the same kind of class; a point
(x, y, z) lies on the line (a, b, c) iff a*x + b*y + c*z = 0.

The distinguished line L0 is the line z = 0 (coefficients (0, 0, 1)).
Observed lines are all lines except L0.
"""

from .field import GF


def _normalize(triple, field):
    x, y, z = triple
    if x != 0:
        ix = field.inv(x)
        return (1, field.mul(y, ix), field.mul(z, ix))
    if y != 0:
        iy = field.inv(y)
        return (0, 1, field.mul(z, iy))
    return (0, 0, 1)


def build_plane(q: int):
    """Build PG(2, q). Returns a Plane object with points, lines, incidence."""
    if q & (q - 1):
        raise ValueError("q must be a power of two (2, 4, 8, 16, 32)")
    k = q.bit_length() - 1
    field = GF(k)

    def triples():
        for x in range(q):
            for y in range(q):
                for z in range(q):
                    yield (x, y, z)

    points = {}
    for t in triples():
        if t == (0, 0, 0):
            continue
        n = _normalize(t, field)
        if n not in points:
            points[n] = len(points)

    lines = {}
    for t in triples():
        if t == (0, 0, 0):
            continue
        n = _normalize(t, field)
        if n not in lines:
            lines[n] = len(lines)

    point_list = list(points)
    line_list = list(lines)

    def dot(pt, ln):
        return field.mul(pt[0], ln[0]) ^ field.mul(pt[1], ln[1]) ^ field.mul(pt[2], ln[2])

    point_lines = [[] for _ in point_list]
    line_points = [[] for _ in line_list]
    for p_idx, pt in enumerate(point_list):
        for l_idx, ln in enumerate(line_list):
            if dot(pt, ln) == 0:
                point_lines[p_idx].append(l_idx)
                line_points[l_idx].append(p_idx)

    l0 = lines[(0, 0, 1)]
    return Plane(
        q=q,
        field=field,
        points=point_list,
        lines=line_list,
        point_lines=point_lines,
        line_points=line_points,
        l0=l0,
    )


class Plane:
    """Finite projective plane PG(2, q) with incidence structure."""

    def __init__(self, q, field, points, lines, point_lines, line_points, l0):
        self.q = q
        self.field = field
        self.points = points
        self.lines = lines
        self.point_lines = point_lines
        self.line_points = line_points
        self.l0 = l0

        self.num_points = len(points)
        self.num_lines = len(lines)
        self.observed_lines = [l for l in range(self.num_lines) if l != l0]
        self.m = len(self.observed_lines)

        self.l0_points = set(line_points[l0])
        self.observed_by_l0_point = {}
        for p in self.l0_points:
            self.observed_by_l0_point[p] = [l for l in point_lines[p] if l != l0]

        self.line_l0_point = {}
        for l in self.observed_lines:
            lp = set(line_points[l]) & self.l0_points
            (self.line_l0_point[l],) = lp

    def point_count(self):
        return self.num_points

    def line_count(self):
        return self.num_lines

    def line_size(self, l):
        return len(self.line_points[l])

    def point_degree(self, p):
        return len(self.point_lines[p])

    def intersection(self, l1, l2):
        """Unique common point of two distinct lines."""
        return (set(self.line_points[l1]) & set(self.line_points[l2])).pop()

    def observed_degree(self, p):
        """Number of observed lines through point p."""
        if p in self.l0_points:
            return len(self.observed_by_l0_point[p])
        return len(self.point_lines[p])