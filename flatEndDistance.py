"""
Distance from points to flat-ended tubes, in closed form and vectorized over
many (point, tube) rows, and its minimum over center lines: the geometry of
TreeClearance(flatEnds=True).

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
wedge outside its bend.  Everything here is plain geometry: no trees, no
optimizer variables.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

MAX_PIECES = 3
SIDE, DISC, VERTEX = 0, 1, 2          # what a closest point is on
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


class Tubes:
    """Center lines as padded arrays, one row per tube.  chains: per tube its
    Pieces in path order, all of positive length."""

    def __init__(self, chains: list, radii):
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
        self.n = np.cross(self.e1, self.e2)
        self.S = np.concatenate([np.zeros((T, 1)), np.cumsum(self.L, axis=1)], axis=1)   # arc length at each boundary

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
    the piece's start or end)."""
    distance: np.ndarray
    z: np.ndarray
    normal: np.ndarray
    kind: np.ndarray
    piece: np.ndarray
    fraction: np.ndarray


def distance(tubes: Tubes, t: np.ndarray, X: np.ndarray, full: bool = True):
    """The signed distance from each point X[i] to tube t[i] (see the module
    docstring), as a Closest; full=False: the distances alone."""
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
    body = np.minimum(dSide, dVertex)
    inside = body < 0
    # inside, only the physical ends are surfaces
    flat = np.where(inside[:, None, None] & ~tubes.physical[t], np.inf, disc).reshape(M, -1)
    # ties go to the physical ends: where a tube ends in a piece of (almost) no
    # length, its discs coincide, but only the physical one stays with the
    # tube's end frame as the piece grows (which decides the derivative)
    kd = np.argmin(flat - _TIE * r[:, None] * tubes.physical[t].reshape(M, -1), axis=1)
    dDisc = flat[rows, kd]
    # outside: the nearest feature; inside: the shallower depth
    useDisc = np.where(inside, -dDisc > body, dDisc < body)
    out = np.where(useDisc, np.where(inside, -dDisc, dDisc), body)
    if not full:
        return out
    kind = np.where(useDisc, DISC, np.where(dVertex < dSide, VERTEX, SIDE))
    piece = np.where(useDisc, kd // 2, np.where(dVertex < dSide, kVertex, kSide))
    fraction = np.where(useDisc, (kd % 2).astype(float), 1.0)
    s = np.clip(along[rows, piece], 0, L[rows, piece])
    onSide = kind == SIDE
    fraction = np.where(onSide, s / np.where(L[rows, piece] > 0, L[rows, piece], 1.0), fraction)
    z = tubes.discC[t][rows, piece, np.where(useDisc, kd % 2, 1)]           # a vertex: its piece's end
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
    search is a bracketed root search on the derivative."""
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
    d = distance(tubes, ty[of], tubes.at(tx[of], s)[0], full=False)
    dLeft = d[:len(row)]
    dRight = np.empty(len(row))
    dRight[:-1] = dLeft[1:]
    dRight[last] = d[len(row):]
    value, where = np.full(F, np.inf), lo.copy()
    np.minimum.at(value, of, d)
    first = np.nonzero(d == value[of])[0]
    where[of[first]] = s[first]
    # d >= r_x - (overlap): near contact d is about r; deeper, the bound is not needed
    slack = spacing ** 2 / (4 * tubes.r[tx])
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
