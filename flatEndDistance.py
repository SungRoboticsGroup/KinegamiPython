"""
Distance from points to flat-ended tubes, in closed form and vectorized over
many (point, tube) rows, and its minimum over center lines: the geometry of
TreeClearance(flatEnds=True), and with trueDistance=True the distance between
two flat-ended tubes (minimizeOverSurfaces).

A tube is a chain of up to MAX_PIECES pieces, each a circular arc or a straight
segment, swept by a disc of radius r normal to the center line; consecutive
pieces share their boundary disc.  The distance from a point X to it is

- outside: the smallest of the distances to the pieces' sides (|X - foot| - r,
  foot the closest point of the arc's circle or the segment's line, where the
  foot lies within the piece) and to the planar discs at the pieces' ends;
- inside (some foot within its piece and closer than r): minus the depth, the
  smaller of the depth below the side and the distance to a physical end disc
  (the discs where two pieces join are not a surface).

So it is continuous everywhere, also through an end disc.  No sampling is
involved: arcs are true arcs.

A bent polyline (a joint's P, N, D) also has the ball sector that fills the
wedge outside its bend, and an end can be round (a ball on it, no end disc).
Everything here is plain geometry: no trees, no
optimizer variables.
"""
from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np

MAX_PIECES = 3
SIDE, DISC, VERTEX = 0, 1, 2          # what a closest point is on
SURFACE = 3                           # a point on a side itself, not its center-line foot
_TINY = 1e-300
_TIE = 1e-7                           # radii: discs this close count as coincident


@dataclass
class Piece:
    """An arc: points origin + radius (cos(a) e1 + sin(a) e2), a from 0 to
    length / radius; or a segment (radius 0): origin + s e2."""
    origin: np.ndarray
    e1: np.ndarray
    e2: np.ndarray
    radius: float
    length: float

    def frame(self, s: float):
        """The point and unit tangent at arc length s."""
        if self.radius == 0:
            return self.origin + s * self.e2, self.e2
        c, d = np.cos(s / self.radius), np.sin(s / self.radius)
        return self.origin + self.radius * (c * self.e1 + d * self.e2), c * self.e2 - d * self.e1


def clipPieces(pieces: list, lo: float, hi: float):
    """The stretch of a chain between arc lengths lo and hi, as (pieces, index,
    start): each one's piece in the chain and the arc length along that piece
    where it starts."""
    out, index, start, s = [], [], [], 0.0
    for k, piece in enumerate(pieces):
        a, b = max(lo - s, 0.0), min(hi - s, piece.length)
        if b - a > 1e-12:
            if piece.radius == 0:
                out.append(replace(piece, origin=piece.origin + a * piece.e2, length=b - a))
            else:
                c, d = np.cos(a / piece.radius), np.sin(a / piece.radius)
                out.append(replace(piece, e1=c * piece.e1 + d * piece.e2, e2=c * piece.e2 - d * piece.e1, length=b - a))
            index.append(k)
            start.append(a)
        s += piece.length
    return out, index, start


class Tubes:
    """Center lines as padded arrays, one row per tube.  chains: per tube its
    Pieces in path order, all of positive length.  roundEnds: optional, per
    tube (start, end): a ball on that end instead of a flat disc."""

    def __init__(self, chains: list, radii, roundEnds=None):
        T = len(chains)
        self.r = np.asarray(radii, dtype=float)
        self.count = np.array([len(c) for c in chains])
        if T and self.count.max() > MAX_PIECES:
            raise ValueError(f"a tube has {self.count.max()} pieces (at most {MAX_PIECES})")
        self.origin, self.e1, self.e2 = (np.zeros((T, MAX_PIECES, 3)) for _ in range(3))
        self.R, self.L = np.zeros((T, MAX_PIECES)), np.zeros((T, MAX_PIECES))
        self.has = np.arange(MAX_PIECES)[None, :] < self.count[:, None]
        # discs: each piece's start (0) and end (1)
        self.discC, self.discN = np.zeros((T, MAX_PIECES, 2, 3)), np.zeros((T, MAX_PIECES, 2, 3))
        self.physical = np.zeros((T, MAX_PIECES, 2), dtype=bool)
        # vertices: the bend between pieces k and k + 1, where they are not tangent
        self.bend = np.zeros((T, MAX_PIECES), dtype=bool)
        for t, chain in enumerate(chains):
            for k, piece in enumerate(chain):
                self.origin[t, k], self.e1[t, k], self.e2[t, k] = piece.origin, piece.e1, piece.e2
                self.R[t, k], self.L[t, k] = piece.radius, piece.length
                (self.discC[t, k, 0], a), (self.discC[t, k, 1], b) = piece.frame(0.0), piece.frame(piece.length)
                self.discN[t, k, 0], self.discN[t, k, 1] = -a, b
                if k:
                    self.bend[t, k - 1] = np.dot(self.discN[t, k - 1, 1], a) < 1 - 1e-9
            if chain:
                self.physical[t, 0, 0] = self.physical[t, len(chain) - 1, 1] = True
        self.round = np.zeros((T, 2), dtype=bool) if roundEnds is None else np.asarray(roundEnds, dtype=bool).reshape(T, 2)
        if self.round.any():
            t, e = np.nonzero(self.round)
            self.physical[t, np.where(e == 0, 0, self.count[t] - 1), e] = False
        self.n = np.cross(self.e1, self.e2)
        self.S = np.concatenate([np.zeros((T, 1)), np.cumsum(self.L, axis=1)], axis=1)   # arc length at each boundary
        # a ball holding each piece's center line (for lowerBound): a segment's
        # around its midpoint; an arc of at most a half turn's around its chord's
        # midpoint (its points see the chord at an angle of at least 90 degrees),
        # a longer arc's around its circle's center; radii -inf for no piece
        arc = self.R > 0
        theta = self.L / np.where(arc, self.R, 1.0)
        minor = arc & (theta <= np.pi)
        R_, c, d = self.R[..., None], np.cos(theta)[..., None], np.sin(theta)[..., None]
        chord = self.origin + R_ * ((1 + c) * self.e1 + d * self.e2) / 2
        self.ballC = np.where(~arc[..., None], self.origin + self.L[..., None] / 2 * self.e2,
                              np.where(minor[..., None], chord, self.origin))
        radius = np.where(~arc, self.L / 2, np.where(minor, self.R * np.sin(np.minimum(theta, np.pi) / 2), self.R))
        self.ballR = np.where(self.has, radius + 1e-9 * (self.R + self.L) + 1e-12, -np.inf)

    def at(self, t: np.ndarray, s: np.ndarray):
        """Points, unit tangents, piece and fraction along it, at arc lengths s of tubes t."""
        k = np.minimum((s[:, None] >= self.S[t, 1:]).sum(axis=1), self.count[t] - 1)
        along = np.clip(s - self.S[t, k], 0, self.L[t, k])
        R, e1, e2 = self.R[t, k], self.e1[t, k], self.e2[t, k]
        arc = R > 0
        a = along / np.where(arc, R, 1.0)
        c, d = np.cos(a)[:, None], np.sin(a)[:, None]
        points = self.origin[t, k] + np.where(arc[:, None], R[:, None] * (c * e1 + d * e2), along[:, None] * e2)
        tangents = np.where(arc[:, None], c * e2 - d * e1, e2)
        return points, tangents, k, along / self.L[t, k]


@dataclass
class Closest:
    """Per point: its signed distance to the tube, the closest feature's point
    z (for a side, the center-line foot; for a disc, a point of the disc),
    the distance's gradient over the point, and what z is on: kind (SIDE,
    DISC, VERTEX), piece, and the fraction along the piece (for a disc, 0 or 1:
    the piece's start or end; for a vertex or a round end likewise)."""
    distance: np.ndarray
    z: np.ndarray
    normal: np.ndarray
    kind: np.ndarray
    piece: np.ndarray
    fraction: np.ndarray


def distance(tubes: Tubes, t: np.ndarray, X: np.ndarray, full: bool = True, depthTo=None):
    """The signed distance from each point X[i] to tube t[i] (see the module
    docstring), as a Closest; full=False: the distances alone.
    depthTo ('side', 'start' or 'end'): for points inside, the depth below the
    side, or behind that end's disc (inf if it is not flat), instead of the
    smallest of them."""
    M = len(X)
    rows = np.arange(M)
    r = tubes.r[t]
    has, R, L = tubes.has[t], tubes.R[t], tubes.L[t]
    e1, e2 = tubes.e1[t], tubes.e2[t]
    rel = X[:, None, :] - tubes.origin[t]                                    # (M, K, 3)
    x2 = np.einsum('mki,mki->mk', rel, e2)
    x1 = np.einsum('mki,mki->mk', rel, e1)
    arc = R > 0
    # arcs: the closest point of the circle; segments: of the line
    phi = np.arctan2(x2, x1)
    h2 = np.maximum(np.einsum('mki,mki->mk', rel, rel) - x1 ** 2 - x2 ** 2, 0.0)
    toCircle = np.sqrt((np.hypot(x1, x2) - R) ** 2 + h2)
    toLine = np.sqrt(np.maximum(h2 + x1 ** 2, 0.0))
    along = np.where(arc, phi * R, x2)
    within = has & (along >= 0) & (along <= L)
    side = np.where(within, np.where(arc, toCircle, toLine) - r[:, None], np.inf)
    kSide = np.argmin(side, axis=1)
    dSide = side[rows, kSide]
    # discs
    relD = X[:, None, None, :] - tubes.discC[t]                              # (M, K, 2, 3)
    axial = np.einsum('mkei,mkei->mke', relD, tubes.discN[t])
    rho = np.sqrt(np.maximum(np.einsum('mkei,mkei->mke', relD, relD) - axial ** 2, 0.0))
    disc = np.hypot(axial, np.maximum(rho - r[:, None, None], 0.0))
    disc = np.where(has[:, :, None], disc, np.inf)
    # bends of polylines: the ball at the vertex, within the wedge outside the bend
    dVertex = np.full(M, np.inf)
    kVertex = np.zeros(M, dtype=int)
    if tubes.bend[t].any():
        beyond = (axial[:, :-1, 1] >= 0) & (axial[:, 1:, 0] >= 0) & tubes.bend[t][:, :-1]
        ball = np.where(beyond, np.linalg.norm(relD[:, :-1, 1], axis=-1) - r[:, None], np.inf)
        kVertex = np.argmin(ball, axis=1)
        dVertex = ball[rows, kVertex]
    vertexEnd = np.ones(M, dtype=int)                                        # which end of its piece
    if tubes.round[t].any():
        for e, k in ((0, np.zeros(M, dtype=int)), (1, tubes.count[t] - 1)):
            beyond = tubes.round[t, e] & (axial[rows, k, e] >= 0)
            ball = np.where(beyond, np.linalg.norm(relD[rows, k, e], axis=-1) - r, np.inf)
            nearer = ball < dVertex
            dVertex, kVertex = np.where(nearer, ball, dVertex), np.where(nearer, k, kVertex)
            vertexEnd = np.where(nearer, e, vertexEnd)
    body = np.minimum(dSide, dVertex)
    inside = body < 0
    # inside, only the physical ends are surfaces
    surface = tubes.physical[t]
    if depthTo in ('start', 'end'):
        only = np.zeros_like(surface)
        e, k = (0, np.zeros(M, dtype=int)) if depthTo == 'start' else (1, tubes.count[t] - 1)
        only[rows, k, e] = surface[rows, k, e]
        surface = only
    flat = np.where(inside[:, None, None] & ~surface, np.inf, disc).reshape(M, -1)
    # ties go to the physical ends: where a tube ends in a piece of (almost) no
    # length, its discs coincide, but only the physical one stays with the
    # tube's end frame as the piece grows (which decides the derivative)
    kd = np.argmin(flat - _TIE * r[:, None] * tubes.physical[t].reshape(M, -1), axis=1)
    dDisc = flat[rows, kd]
    # outside: the nearest feature; inside: the shallower depth
    useDisc = np.where(inside, -dDisc > body if depthTo is None else depthTo != 'side', dDisc < body)
    out = np.where(useDisc, np.where(inside, -dDisc, dDisc), body)
    if not full:
        return out
    kind = np.where(useDisc, DISC, np.where(dVertex < dSide, VERTEX, SIDE))
    piece = np.where(useDisc, kd // 2, np.where(dVertex < dSide, kVertex, kSide))
    fraction = np.where(useDisc, kd % 2, vertexEnd).astype(float)
    s = np.clip(along[rows, piece], 0, L[rows, piece])
    onSide = kind == SIDE
    fraction = np.where(onSide, s / np.where(L[rows, piece] > 0, L[rows, piece], 1.0), fraction)
    z = tubes.discC[t][rows, piece, np.where(useDisc, kd % 2, vertexEnd)]
    if onSide.any():
        i = np.nonzero(onSide)[0]
        z[i] = tubes.at(t[i], tubes.S[t[i], piece[i]] + s[i])[0]
        # (at a boundary arc length `at` may give the next piece's start: the same point)
    if useDisc.any():
        i = np.nonzero(useDisc)[0]
        e = kd[i] % 2
        radial = relD[i, piece[i], e] - axial[i, piece[i], e][:, None] * tubes.discN[t[i], piece[i], e]
        z[i] += radial * np.minimum(1.0, r[i] / np.maximum(rho[i, piece[i], e], _TINY))[:, None]
    gap = X - z
    length = np.linalg.norm(gap, axis=1)
    normal = np.where(length[:, None] > 1e-14, gap / np.maximum(length, _TINY)[:, None], 0.0)
    flip = useDisc & inside                                                  # from X out through the end disc
    normal[flip] *= -1
    # on the disc itself: its outward normal
    on = useDisc & (length <= 1e-14)
    normal[on] = tubes.discN[t[on], piece[on], kd[on] % 2]
    return Closest(out, z, normal, kind, piece, fraction)


def lowerBound(tubes: Tubes, t: np.ndarray, X: np.ndarray) -> np.ndarray:
    """A lower bound of distance(tubes, t, X): the distance from X to the
    nearest of the balls holding tube t's piece center lines, less r (every
    feature distance() measures, a side's foot, a disc or an end ball, is
    centred on the center line, within r of it).  A few array operations,
    for culling points before distance()."""
    rel = X[:, None, :] - tubes.ballC[t]
    return np.min(np.sqrt(np.einsum('mki,mki->mk', rel, rel)) - tubes.ballR[t], axis=1) - tubes.r[t]


def minimizeOverCenterLines(tubes: Tubes, tx: np.ndarray, ty: np.ndarray, lo: np.ndarray, hi: np.ndarray,
                            spacing: float, iterations: int = 60):
    """For each row: the smallest signed distance from a point of tube tx's
    center line, between arc lengths lo and hi, to tube ty: (value, arc length).

    The center lines are sampled at most `spacing` apart, each piece boundary
    being a sample.  The distance d along a center line obeys d'' <= 1/d + 1/R
    away from the tube (the distance to any set is semiconcave, plus the
    center line's own curvature), so the sample nearest the minimum is at most
    (spacing / 2)^2 (1/d + 1/R) / 2 above it: spacing^2 / (4 r) at contact
    (d = r = R).  Every interval with an end within that of the best sample
    (and the best sample's own) is searched, so the minimum is not missed; the
    search is a bracketed root search on the derivative.  Samples whose
    lowerBound already exceeds that threshold are not measured (left at inf),
    which changes nothing: they could neither be the best nor start a search."""
    F = len(tx)
    # sample arc lengths, all rows in one array
    cuts = np.clip(tubes.S[tx], lo[:, None], hi[:, None])                    # (F, K + 1)
    cuts[:, 0], cuts[:, -1] = lo, hi
    lengths = np.diff(cuts, axis=1)
    n = np.where(lengths > 0, np.ceil(lengths / spacing).astype(int), 0).ravel()
    a, b = cuts[:, :-1].ravel(), cuts[:, 1:].ravel()
    row = np.repeat(np.repeat(np.arange(F), MAX_PIECES), n)
    if len(row) == 0:
        return np.full(F, np.inf), lo.copy()
    k = np.arange(len(row)) - np.repeat(np.cumsum(n) - n, n)
    step = np.repeat((b - a) / np.maximum(n, 1), n)
    left = np.repeat(a, n) + k * step                                        # intervals [left, right], in order
    right = np.where(k == np.repeat(n, n) - 1, np.repeat(b, n), left + step)
    # each interval's right end is the next one's left, but for a row's last
    last = np.append(row[1:] != row[:-1], True)
    s = np.concatenate([left, right[last]])
    of = np.concatenate([row, row[last]])
    # d at every sample, but where a sample's lowerBound is more than slack
    # above a row's known distance (at its sample of smallest bound) it can
    # neither be the minimum nor make its intervals searched: left at inf
    X = tubes.at(tx[of], s)[0]
    bound = lowerBound(tubes, ty[of], X)
    smallest = np.full(F, np.inf)
    np.minimum.at(smallest, of, bound)
    probe = np.nonzero(bound == smallest[of])[0]
    known = np.full(F, np.inf)
    np.minimum.at(known, of[probe], distance(tubes, ty[of[probe]], X[probe], full=False))
    # d >= r_x - (overlap): near contact d is about r; deeper, the bound is not needed
    slack = spacing ** 2 / (4 * tubes.r[tx])
    limit = known + slack
    keep = np.nonzero(bound <= (limit + 1e-9 * (1 + np.abs(limit)))[of])[0]
    d = np.full(len(s), np.inf)
    d[keep] = distance(tubes, ty[of[keep]], X[keep], full=False)
    dLeft = d[:len(row)]
    dRight = np.empty(len(row))
    dRight[:-1] = dLeft[1:]
    dRight[last] = d[len(row):]
    value, where = np.full(F, np.inf), lo.copy()
    np.minimum.at(value, of, d)
    first = np.nonzero(d == value[of])[0]
    where[of[first]] = s[first]
    search = np.minimum(dLeft, dRight) <= (value + slack)[row]
    i = np.nonzero(search)[0]
    sa, sb, ro = left[i], right[i], row[i]

    def slope(s_, rows_):
        X, tangent, _, _ = tubes.at(tx[rows_], s_)
        c = distance(tubes, ty[rows_], X)
        return np.einsum('ij,ij->i', c.normal, tangent), c.distance
    inset = 1e-9 * (sb - sa)                                                 # one-sided at piece boundaries
    ga, gb = slope(sa + inset, ro)[0], slope(sb - inset, ro)[0]
    bracket = (ga < 0) & (gb > 0)                                            # otherwise an end is the minimum
    sa, sb, ro, ga, gb = (v[bracket] for v in (sa, sb, ro, ga, gb))
    if len(ro):
        bestD, bestS = np.full(len(ro), np.inf), sa.copy()
        width0 = sb - sa
        live = np.arange(len(ro))
        for it in range(iterations):
            A, B, GA, GB = sa[live], sb[live], ga[live], gb[live]
            # Illinois steps, with a bisection every third
            sm = (A + B) / 2 if it % 3 == 2 else np.clip((A * GB - B * GA) / np.where(GB - GA > 0, GB - GA, 1.0), A, B)
            gm, dm = slope(sm, ro[live])
            better = dm < bestD[live]
            bestD[live[better]], bestS[live[better]] = dm[better], sm[better]
            up = gm > 0
            sb[live] = np.where(up, sm, B)
            gb[live] = np.where(up, gm, GB / 2)
            sa[live] = np.where(up, A, sm)
            ga[live] = np.where(up, GA / 2, gm)
            live = live[(np.abs(gm) > 1e-12) & (sb[live] - sa[live] > 1e-13 + 1e-12 * width0[live])]
            if not len(live):
                break
        np.minimum.at(value, ro, bestD)
        won = np.nonzero(bestD == value[ro])[0]
        where[ro[won]] = bestS[won]
    return value, where


def surfacePoints(tubes: Tubes, t: np.ndarray, k: np.ndarray, along: np.ndarray, angle: np.ndarray):
    """The points on the sides of tubes t at `along` on piece k, at `angle`
    around the center line from the piece's normal frame (e1 turned along the
    piece, and e1 x e2; a segment's e1 must be a unit vector normal to it)."""
    R, e1, e2, n = tubes.R[t, k], tubes.e1[t, k], tubes.e2[t, k], tubes.n[t, k]
    arc = R > 0
    a = np.where(arc, along / np.where(arc, R, 1.0), 0.0)
    outward = np.cos(a)[:, None] * e1 + np.sin(a)[:, None] * e2
    center = tubes.origin[t, k] + np.where(arc[:, None], R[:, None] * outward, along[:, None] * e2)
    r = tubes.r[t][:, None]
    return center + r * (np.cos(angle)[:, None] * outward + np.sin(angle)[:, None] * n)


@dataclass
class SurfaceMinimum:
    """Per pair: the value; the tube (0 or 1 of the pair) whose surface point
    it is at; the piece, the arc length along it, and the point; ball: the
    value is instead that of the ball on a round end (the point is its center
    and the value the distance there less the radius)."""
    value: np.ndarray
    side: np.ndarray
    piece: np.ndarray
    along: np.ndarray
    point: np.ndarray
    ball: np.ndarray


def minimizeOverSurfaces(tubes: Tubes, ta: np.ndarray, tb: np.ndarray, spacing: float = 0.2, spokes: int = 20,
                         seeds: int = 4, resolution: float = 1e-8) -> SurfaceMinimum:
    """For each pair of flat-ended tubes (ta[i], tb[i]): the smallest signed
    distance from a point of either one's side surface, rims included, or the
    center of one of its end discs, to the other tube.

    Separated: the distance between the two solids.  (The closest points of
    two solids can always be chosen so that one is on a side or a rim: when
    two end faces are the closest, so is a point of one's rim.)  Overlapping:
    minus the depth of the deepest such point, at most r.  (The centers are
    for tubes nearly in line that overlap end to end, whose sides are hardly
    inside each other.)  A minimum of a
    1-Lipschitz function over surfaces that move continuously, so it is
    continuous.  A round end is its ball: distance from its center less r.

    Rims (one angle) and sides (angle and arc length) are sampled, `spokes`
    around and `spacing` radii along, the lowest few separate samples of each
    are refined by pattern search down to steps of `resolution` radii (1000
    times that for overlaps deeper than 0.1 r).  Apart or near contact the
    minimum is found to rounding (1e-9 r); deeper it can be off by about 1% of
    the depth, where several points are almost equally deep.  Side
    samples that cannot lead to the minimum (the center line's distance less
    r is a lower bound of its cross section's) are skipped."""
    N = len(ta)
    best = SurfaceMinimum(np.full(N, np.inf), np.zeros(N, dtype=int), np.zeros(N, dtype=int), np.zeros(N),
                          np.zeros((N, 3)), np.zeros(N, dtype=bool))
    if not N:
        return best
    pair = np.arange(N)
    angles = np.arange(spokes) * 2 * np.pi / spokes
    of = np.stack([ta, tb])                                                  # (2, N)

    def value(row, side, k, along, angle):
        X = surfacePoints(tubes, of[side, row], k, along, angle)
        return distance(tubes, of[1 - side, row], X, full=False)

    def keep(row, side, k, along, v, X, ball):
        """Put the lowest value of each pair into best."""
        order = np.lexsort((v, row))
        first = order[np.append(True, row[order][1:] != row[order][:-1])] if len(order) else order
        first = first[v[first] < best.value[row[first]]]
        i = row[first]
        best.value[i], best.side[i], best.piece[i], best.along[i] = v[first], side[first], k[first], along[first]
        best.point[i], best.ball[i] = X[first], ball

    def refine(row, side, k, along, angle, v, stepS, stepA):
        """Pattern search: to the lowest of the neighbours at the current step,
        or halve the step; along: two-sided in the angle and the arc length,
        the star turned each time so that no valley is missed."""
        r, L = tubes.r[of[side, row]], tubes.L[of[side, row], k]
        moves = stepS > 0
        directions = 8 if moves.any() else 2
        star = np.arange(directions) * 2 * np.pi / directions
        size = np.ones(len(row))
        live = np.arange(len(row))
        for it in range(400):
            turn = star + (it * 2.399963 if directions == 8 else 0.0)
            i = np.repeat(live, directions)
            da = np.tile(np.cos(turn), len(live)) * stepA * size[i]
            ds = np.tile(np.sin(turn), len(live)) * stepS[i] * size[i] if directions == 8 else 0.0
            s_ = np.clip(along[i] + ds, 0, L[i])
            v_ = value(row[i], side[i], k[i], s_, angle[i] + da).reshape(len(live), directions)
            j = np.argmin(v_, axis=1)
            lower = v_[np.arange(len(live)), j] < v[live]
            pick = np.arange(len(live)) * directions + j
            along[live] = np.where(lower, s_[pick], along[live])
            angle[live] = np.where(lower, (angle[i] + da)[pick], angle[live])
            v[live] = np.where(lower, v_.ravel()[pick], v[live])
            # depths have creased valleys, where halving the step at once would stall
            deep = (v[live] < 0) & (directions == 8)
            size[live] = np.where(lower, np.where(deep, np.minimum(1.0, 2 * size[live]), size[live]),
                                  np.where(deep, 0.8, 0.5) * size[live])
            # done, or far above another start of the same pair for the steps left
            lowest = best.value.copy()
            np.minimum.at(lowest, row, v)
            live = live[(size[live] * stepA > np.where(v[live] < -0.1 * r[live], 1e3, 1) * resolution)
                        & (v[live] <= lowest[row[live]] + 8 * size[live] * np.maximum(stepA * r[live], stepS[live]))]
            if not len(live):
                break
        keep(row, side, k, along, v, surfacePoints(tubes, of[side, row], k, along, angle), False)

    # round ends: their balls; flat ones: their centers
    for side in (0, 1):
        for e in (0, 1):
            for ball in (True, False):
                row = np.nonzero(tubes.round[of[side], e] == ball)[0]
                if not len(row):
                    continue
                t = of[side, row]
                k = np.zeros(len(row), dtype=int) if e == 0 else tubes.count[t] - 1
                center = tubes.discC[t, k, e]
                keep(row, np.full(len(row), side), k, e * tubes.L[t, k],
                     distance(tubes, of[1 - side, row], center, full=False) - ball * tubes.r[t], center, ball)

    # rims: every end, all around, then the lowest two local minima of each
    row, side, e = (g.ravel() for g in np.meshgrid(pair, [0, 1], [0, 1], indexing='ij'))
    flat = ~tubes.round[of[side, row], e]
    row, side, e = row[flat], side[flat], e[flat]
    t = of[side, row]
    k = np.where(e == 0, 0, tubes.count[t] - 1)
    along = e * tubes.L[t, k]
    if len(row):
        m = len(row)
        v = value(*(np.repeat(x, spokes) for x in (row, side, k, along)), np.tile(angles, m)).reshape(m, spokes)
        low = np.where((v <= np.roll(v, 1, axis=1)) & (v <= np.roll(v, -1, axis=1)), v, np.inf)
        two = np.argsort(low, axis=1)[:, :2]
        lowest = np.full(N, np.inf)
        np.minimum.at(lowest, row, v.min(axis=1))
        i, j = np.repeat(np.arange(m), 2), two.ravel()
        # a sample is at most half a spoke's arc above the minimum next to it
        near = low[i, j] <= lowest[row[i]] + np.pi / spokes * tubes.r[t[i]]
        i, j = i[near], j[near]
        refine(row[i], side[i], k[i], along[i], angles[j], v[i, j], np.zeros(len(i)), np.pi / spokes)

    # sides: cross sections `spacing` apart on each piece, both its ends included
    starts = []
    row, side, k = (g.ravel() for g in np.meshgrid(pair, [0, 1], np.arange(MAX_PIECES), indexing='ij'))
    has = tubes.has[of[side, row], k]
    row, side, k = row[has], side[has], k[has]
    t = of[side, row]
    n = np.ceil(tubes.L[t, k] / (spacing * tubes.r[t])).astype(int)
    step = tubes.L[t, k] / n
    i = np.repeat(np.arange(len(row)), n + 1)
    along = (np.arange(len(i)) - np.repeat(np.cumsum(n + 1) - (n + 1), n + 1)) * step[i]
    row, side, k, step, t = row[i], side[i], k[i], step[i], t[i]
    center = tubes.at(t, tubes.S[t, k] + along)[0]
    # a surface point of the cell around a sample is at most this far from it
    # (the outside of a bend is up to twice as long as its center line)
    reach = np.hypot(step, np.pi / spokes * tubes.r[t])
    may = distance(tubes, of[1 - side, row], center, full=False) - tubes.r[t] < best.value[row] + reach
    row, side, k, along, step, reach = (x[may] for x in (row, side, k, along, step, reach))
    if len(row):
        m = len(row)
        i, angle = np.repeat(np.arange(m), spokes), np.tile(angles, m)
        X = surfacePoints(tubes, of[side[i], row[i]], k[i], along[i], angle)
        v = distance(tubes, of[1 - side[i], row[i]], X, full=False)
        useful = np.nonzero(v < best.value[row[i]] + reach[i])[0]
        order = useful[np.lexsort((v[useful], side[i[useful]], row[i[useful]]))]
        group = 2 * row[i[order]] + side[i[order]]
        for members in np.split(order, np.nonzero(np.diff(group))[0] + 1):   # each pair and side
            for _ in range(seeds):
                if not len(members):
                    break
                j = members[0]
                starts.append(j)
                apart = np.linalg.norm(X[members] - X[j], axis=1) > 0.5 * tubes.r[of[side[i[j]], row[i[j]]]]
                members = members[apart]
        if starts:
            j = np.array(starts)
            i = i[j]
            refine(row[i], side[i], k[i], along[i], angle[j], v[j], step[i] / 2, np.pi / spokes)
    return best
