"""
Clearance between the tubes of a KinematicTree, and its gradient with respect
to the variables of the gradient-descent optimizer (dubins_gd's split model,
TreeModel), in any number of joint configurations.

The clearance of two collision objects is the distance between their center
lines minus their two radii: positive for a gap, negative for an overlap.  So
each object is treated as a tube with round ends (a capsule-like sweep of a
ball along its center line), which is slightly conservative next to the flat
ends that KinematicTree.collision models exactly.  The objects, the pairs
checked and the windows cut out along the path are KinematicTree's own
(collisionCandidates):

    link into joint i     the edge into nodeName(i): its CSC section, sampled
    proximal half of i    straight, from its proximal frame P to its center N
                          (for a prismatic joint, to the midpoint of P and D)
    distal half of i      straight, from N (or that midpoint) to its distal frame D
    whole joint i         (a tip or end effector) the polyline P, N, D

Configurations.  The optimizer only slides and turns each real joint along and
about its own axis line, and a joint's motion is a rotation about that line or
a translation along it, so in a given configuration every rigid body moves by
a transform that does not depend on the optimizer's variables.  Body B(i) is
everything rigidly attached to joint i's distal side (its distal half and the
links leaving it); the root's proximal half is in the base body.  Its
transform in configuration c is G_c(i) = D_c(i) D(i)^-1, from joint i's
distal Dubins frame in configuration c and in the tree's current
configuration.  Positions in configuration c are G_c applied to the current
ones, and their derivatives are G_c's rotation applied to the current ones.

Accuracy.  Edges are sampled at a fixed number of points per path joint (set
when the TreeClearance is built from the spacing; for arcs, enough for an
angle of pi, so their accuracy holds wherever q goes), and the clearance is the
exact distance between the sampled polylines, from the closest pair of
segments near the closest pair of samples.  The polyline is within
spacing^2 / (8 r) of an arc of radius r.  The number of samples and the
windows (cut at a fixed fraction of a path joint, or of a straight object) are
frozen when the TreeClearance is built, so the clearance is a smooth function
of q apart from where the closest segments change; rebuild it after large
moves.

Gradient.  With p and p' the closest points (interpolated between sample
points), the clearance's gradient is n . (dp/dq - dp'/dq), n the unit vector
from p' to p.  Each sample point's derivative is the spatial Jacobian of its
chain: for an upstream revolute joint, axis x (p - axis point); for a
prismatic one, its direction; for the path joint the point lies in, that
times the point's fraction along the joint.

The geometry part (TreeClearance's evaluation, the objects, spatialPointJacobian)
depends only on dubins_gd and numpy; buildTreeClearance holds what is specific
to KinematicTree (which objects and pairs, their bodies and windows).
"""
from __future__ import annotations

import copy
from dataclasses import dataclass, field
from typing import Optional

import numpy as np
from scipy.spatial import cKDTree
from spatialmath.base import trinv

from dubins_gd.kinematics import forward_kinematics
from dubins_gd.path_optimizer import TreeModel

from KinematicTree import KinematicTree, isWaypoint, Revolute, Prismatic
from dubinsGradientDescent import nodeName, toPathTree

BASE_BODY = -1     # the body of the root's proximal side (moves in no configuration)


# ---------------------------------------------------------------------------
# Kinematics of points on dubins_gd chains
# ---------------------------------------------------------------------------

def _jointStatics(chain):
    """A chain's fixed per-joint data, cached on it: offsets (n, 4, 4), unit
    twists (n, 6) and which joints are revolute."""
    cache = chain.__dict__.get('_pointJacobianStatics')
    if cache is None or cache[0] != chain.n:
        cache = (chain.n, np.array([j.offset for j in chain.joints]),
                 np.array([j.twist for j in chain.joints]),
                 np.array([j.joint_type.startswith('revolute') for j in chain.joints]))
        chain.__dict__['_pointJacobianStatics'] = cache
    return cache[1:]


def spatialPointJacobian(chain, fk, nJoints: int, points: np.ndarray) -> np.ndarray:
    """dp/dq (shape (P, 3, nJoints)) of world points rigidly attached after the
    first nJoints joints of chain (fk its forward kinematics): for a revolute
    joint, its axis x (p - a point on the axis); for a prismatic one, its
    direction.  Each joint's axis is in its pre-joint frame (the frame before
    it times its offset)."""
    points = np.atleast_2d(points)
    if nJoints == 0:
        return np.zeros((len(points), 3, 0))
    offsets, twists, revolute = _jointStatics(chain)
    F = fk.T_frames[:nJoints] @ offsets[:nJoints]                        # (K, 4, 4)
    R, origin = F[:, :3, :3], F[:, :3, 3]
    w = np.einsum('kij,kj->ki', R, twists[:nJoints, 3:])                  # revolute axes
    v = np.einsum('kij,kj->ki', R, twists[:nJoints, :3])                  # prismatic directions
    d = points[:, None, :] - origin[None, :, :]                           # (P, K, 3)
    cross = np.stack([w[None, :, 1] * d[..., 2] - w[None, :, 2] * d[..., 1],
                      w[None, :, 2] * d[..., 0] - w[None, :, 0] * d[..., 2],
                      w[None, :, 0] * d[..., 1] - w[None, :, 1] * d[..., 0]], axis=-1)
    J = np.where(revolute[None, :nJoints, None], cross, v[None, :, :])   # (P, K, 3)
    return J.transpose(0, 2, 1)


@dataclass
class _Attached:
    """A world frame T, rigidly attached after the first nJoints joints of a
    chain (None for a frame that does not move with q), whose joints are the
    global q columns cols."""
    T: np.ndarray
    chain: object = None
    fk: object = None
    nJoints: int = 0
    cols: np.ndarray = field(default_factory=lambda: np.empty(0, dtype=int))

    def pointsAndJacobian(self, localPoints: np.ndarray, nTotal: int):
        """World positions (P, 3) of points given in this frame, and their
        dp/dq over all nTotal global columns (P, 3, nTotal)."""
        local = np.atleast_2d(localPoints)
        world = local @ self.T[:3, :3].T + self.T[:3, 3]
        J = np.zeros((len(world), 3, nTotal))
        if self.chain is not None and self.nJoints:
            J[:, :, self.cols] = spatialPointJacobian(self.chain, self.fk, self.nJoints, world)
        return world, J


def nodeFrames(model: TreeModel, sectionFK: list, proximal: Optional[dict] = None) -> dict:
    """Each node's frames {'P', 'N', 'D'} as _Attached, from the model's current
    state (the split model: each node frame comes from the node's own
    variables, or for a node without them, from its target or its incoming
    edge).  proximal: node -> S_p for nodes whose proximal part the PathTree
    does not hold (the root, which has no incoming edge)."""
    proximal = proximal or {}
    tree = model.tree
    frames = {}
    for v, nb in model.nodes.items():
        node = tree.nodes[v]
        if nb.chain is not None:                       # OnAxis, internal Free: its own variables
            fk = forward_kinematics(nb.chain)
            N = _Attached(fk.T_after_var[-1], nb.chain, fk, nb.chain.n, nb.cols)
        elif nb.kind == 'pinned':                      # Pinned (the root: T_root)
            N = _Attached(np.array(nb.anchor, dtype=float))
        else:
            k = model.section_into[v]
            sec, fk = model.sections[k], sectionFK[k]
            if nb.kind == 'relative':                  # PinnedToParent: N = D_parent T_rel
                T_rel = node.condition.T_rel
                N = _Attached(fk.T_frames[sec.n_junction_start] @ T_rel, sec.chain, fk,
                              sec.n_junction_start, sec.cols[:sec.n_junction_start])
            elif nb.kind == 'free_leaf':               # Free leaf: N = incoming tip S_p
                tip = fk.T_frames[-1]
                N = _Attached(tip if node.S_p is None else tip @ node.S_p, sec.chain, fk,
                              sec.chain.n, sec.cols)
            else:
                raise ValueError(f"node {v!r}: unexpected kind {nb.kind!r}")

        def attached(T):
            return _Attached(T, N.chain, N.fk, N.nJoints, N.cols)
        S_p = proximal.get(v, node.S_p)
        P = attached(N.T if S_p is None else N.T @ trinv(S_p))
        D = attached(N.T if node.A_d is None else N.T @ node.A_d)
        frames[v] = {'P': P, 'N': N, 'D': D}
    return frames


# ---------------------------------------------------------------------------
# Collision objects
# ---------------------------------------------------------------------------

@dataclass
class EdgeObject:
    """The center line of the edge into node `child`, sampled at a fixed
    number of points per arc or straight joint.  window: (u_lo, u_hi) in the
    edge's parameter u = (path joint index) + (fraction along it), or None."""
    child: str
    radius: float
    body: int
    samplesPerJoint: list
    window: Optional[tuple] = None


@dataclass
class FrameObject:
    """A polyline through vertices given as weighted sums of node frame
    origins: vertices[k] = [(weight, node, 'P'|'N'|'D', body), ...] (each term
    moves with its own body: a prismatic joint's split point is the midpoint
    of ends in different bodies), densified to `samples` points by arc length.
    window: (f_lo, f_hi) as fractions of its length, or None."""
    vertices: list
    radius: float
    samples: int
    window: Optional[tuple] = None


@dataclass
class _Samples:
    """An object's center line in one configuration: points (V, 3), a parameter
    per point (u for edges, fraction for frame objects), and jacAt(indices),
    the dp/dq (len, 3, n) of those points, computed only when asked: only the
    few points around each pair's closest samples need it."""
    points: np.ndarray
    param: np.ndarray
    jacAt: object
    edge: object = None                  # for an edge: its _EdgeBase (current configuration)
    rotation: Optional[np.ndarray] = None  # and the rotation taking it to this configuration


@dataclass
class _EdgeBase:
    """An edge's samples in the current configuration, with what each point's
    derivative needs: the index K of its path joint in the section's chain
    (the joints before it move it rigidly) and its derivative along that
    joint (own: the point's fraction times the joint's motion)."""
    points: np.ndarray
    param: np.ndarray
    K: np.ndarray
    own: np.ndarray
    chain: object
    fk: object
    cols: np.ndarray


def _edgeSamples(obj: EdgeObject, model: TreeModel, sectionFK: list) -> _EdgeBase:
    k = model.section_into[obj.child]
    sec, fk = model.sections[k], sectionFK[k]
    pts, params, Ks, owns = [], [], [], []
    for local, nSamples in enumerate(obj.samplesPerJoint):
        K = sec.n_junction_start + local               # index in the section's chain
        joint = sec.chain.joints[K]
        if nSamples == 0:                              # a roll: no length
            continue
        fractions = np.linspace(0, 1, nSamples)
        if obj.window is not None:                     # the window's cuts, exactly
            cuts = [w - local for w in obj.window if 0 < w - local < 1]
            fractions = np.union1d(fractions, cuts)
        F = fk.T_frames[K] @ joint.offset
        R, o = F[:3, :3], F[:3, 3]
        q = joint.q
        if joint.joint_type == 'revolute_z':           # arc: rotate the post offset about F's z
            post = joint.post[:3, 3]
            c, s = np.cos(fractions * q), np.sin(fractions * q)
            local_pts = np.stack([c * post[0] - s * post[1], s * post[0] + c * post[1],
                                  np.full_like(c, post[2])], axis=1)
            world = local_pts @ R.T + o
            own = np.cross(R[:, 2], world - o) * fractions[:, None]
        elif joint.joint_type == 'prismatic_x':        # straight
            world = o + np.outer(fractions * q, R[:, 0])
            own = np.outer(fractions, R[:, 0])
        else:
            raise ValueError(f"edge into {obj.child!r}: path joint {local} ({joint.joint_type}) has samples")
        pts.append(world)
        params.append(local + fractions)
        Ks.append(np.full(len(world), K))
        owns.append(own)
    if not pts:
        return _EdgeBase(np.empty((0, 3)), np.empty(0), np.empty(0, dtype=int), np.empty((0, 3)),
                         sec.chain, fk, sec.cols)
    return _EdgeBase(np.concatenate(pts), np.concatenate(params), np.concatenate(Ks),
                     np.concatenate(owns), sec.chain, fk, sec.cols)


def _edgeJacobian(base: _EdgeBase, idx: np.ndarray, n: int) -> np.ndarray:
    """dp/dq (len, 3, n) of an edge's sample points idx, in the current configuration."""
    out = np.zeros((len(idx), 3, n))
    Ks = base.K[idx]
    for K in np.unique(Ks):
        rows = np.nonzero(Ks == K)[0]
        J = np.zeros((len(rows), 3, n))
        J[:, :, base.cols[:K]] = spatialPointJacobian(base.chain, base.fk, int(K), base.points[idx[rows]])
        J[:, :, base.cols[K]] = base.own[idx[rows]]
        out[rows] = J
    return out


def _edgeInConfiguration(base: _EdgeBase, g: np.ndarray, n: int) -> _Samples:
    R, t = g[:3, :3], g[:3, 3]
    return _Samples(base.points @ R.T + t, base.param,
                    lambda idx: np.einsum('ij,vjn->vin', R, _edgeJacobian(base, np.asarray(idx), n)),
                    edge=base, rotation=R)


def _frameSamples(obj: FrameObject, origins: dict, G: dict, n: int) -> _Samples:
    """The frame object in one configuration (origins: (node, 'P'|'N'|'D') ->
    (position, dp/dq) in the current configuration; G: body -> 4x4 transform)."""
    vpts, vjac = [], []
    for terms in obj.vertices:
        p, J = np.zeros(3), np.zeros((3, n))
        for weight, node, which, body in terms:
            world, Jw = origins[(node, which)]
            g = G[body]
            p += weight * (g[:3, :3] @ world + g[:3, 3])
            J += weight * (g[:3, :3] @ Jw)
        vpts.append(p)
        vjac.append(J)
    vpts, vjac = np.array(vpts), np.array(vjac)
    seg = np.linalg.norm(np.diff(vpts, axis=0), axis=1)
    total = seg.sum()
    if total <= 0:
        return _Samples(vpts[:1], np.zeros(1), lambda idx: vjac[np.zeros(len(idx), dtype=int)])
    vfrac = np.concatenate([[0], np.cumsum(seg)]) / total
    fractions = np.linspace(0, 1, obj.samples)
    if obj.window is not None:
        fractions = np.union1d(fractions, [w for w in obj.window if 0 < w < 1])
    # linear interpolation of points (and derivatives) between the vertices
    # (the fractions are frozen: only the vertices depend on q)
    vi = np.clip(np.searchsorted(vfrac, fractions, side='right') - 1, 0, len(vpts) - 2)
    span = np.maximum(vfrac[vi + 1] - vfrac[vi], 1e-300)
    t = np.clip((fractions - vfrac[vi]) / span, 0, 1)
    points = (1 - t)[:, None] * vpts[vi] + t[:, None] * vpts[vi + 1]

    def jacAt(idx):
        idx = np.asarray(idx)
        w = t[idx][:, None, None]
        return (1 - w) * vjac[vi[idx]] + w * vjac[vi[idx] + 1]
    return _Samples(points, fractions, jacAt)


class _Prepared:
    """An object ready for pair queries in one configuration: its samples
    inside its window, without repeated points (consecutive path joints share
    their boundary point, and a zero-angle arc's samples coincide, so the
    segments around the closest sample would have no length; the closest
    point on a zero-length segment is its start anyway), their bounding box,
    and a k-d tree of them built on first use."""

    def __init__(self, samples: _Samples, window):
        keep = np.ones(len(samples.points), dtype=bool)
        if window is not None:
            keep &= (samples.param >= window[0] - 1e-12) & (samples.param <= window[1] + 1e-12)
        index = np.nonzero(keep)[0]
        if len(index) > 1:
            step = np.linalg.norm(np.diff(samples.points[index], axis=0), axis=1)
            index = index[np.concatenate([[True], step > 1e-12])]
        self.samples = samples
        self.index = index                              # into samples.points
        self.points = samples.points[index]
        self.lo = self.points.min(axis=0) if len(index) else np.full(3, np.inf)
        self.hi = self.points.max(axis=0) if len(index) else np.full(3, -np.inf)
        self._tree = None

    @property
    def tree(self):
        if self._tree is None:
            self._tree = cKDTree(self.points)
        return self._tree

    def jacAt(self, i: np.ndarray) -> np.ndarray:
        return self.samples.jacAt(self.index[i])


# ---------------------------------------------------------------------------
# Closest points between polylines
# ---------------------------------------------------------------------------

def closestPointsOnSegments(p1, q1, p2, q2):
    """For arrays of segments [p1, q1] and [p2, q2] (each (M, 3)): the
    parameters s, t in [0, 1] of their closest points (p1 + s (q1 - p1) and
    p2 + t (q2 - p2)).  Ericson, Real-Time Collision Detection, 5.1.9."""
    d1, d2, r = q1 - p1, q2 - p2, p1 - p2
    a = np.einsum('ij,ij->i', d1, d1)
    e = np.einsum('ij,ij->i', d2, d2)
    f = np.einsum('ij,ij->i', d2, r)
    c = np.einsum('ij,ij->i', d1, r)
    b = np.einsum('ij,ij->i', d1, d2)
    eps = 1e-24
    s, t = np.zeros(len(a)), np.zeros(len(a))
    pointA, pointB = a <= eps, e <= eps
    only = ~pointA & pointB                             # second segment is a point
    s[only] = np.clip(-c[only] / a[only], 0, 1)
    only = pointA & ~pointB                             # first segment is a point
    t[only] = np.clip(f[only] / e[only], 0, 1)
    g = ~pointA & ~pointB
    ag, bg, cg, eg, fg = a[g], b[g], c[g], e[g], f[g]
    denom = ag * eg - bg * bg
    parallel = denom <= 1e-14 * ag * eg
    sg = np.where(parallel, 0.0, np.clip((bg * fg - cg * eg) / np.where(parallel, 1.0, denom), 0, 1))
    tg = (bg * sg + fg) / eg
    low, high = tg < 0, tg > 1
    sg = np.where(low, np.clip(-cg / ag, 0, 1), np.where(high, np.clip((bg - cg) / ag, 0, 1), sg))
    tg = np.clip(tg, 0, 1)
    s[g], t[g] = sg, tg
    return s, t


def closestSamples(A: _Prepared, B: _Prepared, upper: float = np.inf):
    """The indices (i, j) of the closest pair of samples of A and B (with a k-d
    tree of the larger one), or None if either has fewer than 2 points or no
    pair of samples is within `upper`."""
    if len(A.points) < 2 or len(B.points) < 2:
        return None
    if len(A.points) <= len(B.points):
        d, nearest = B.tree.query(A.points, distance_upper_bound=upper)
        i = int(np.argmin(d))
        return (i, int(nearest[i])) if np.isfinite(d[i]) else None
    d, nearest = A.tree.query(B.points, distance_upper_bound=upper)
    j = int(np.argmin(d))
    return (int(nearest[j]), j) if np.isfinite(d[j]) else None


def _neighborSegments(i: np.ndarray, count: np.ndarray, neighbors: int) -> np.ndarray:
    """For closest samples i of polylines with `count` points: the 2*neighbors
    segment indices around each (shape (F, 2*neighbors)), clamped into the
    polyline (so short polylines repeat segments, which does no harm)."""
    offsets = np.arange(-neighbors, neighbors)
    return np.clip(i[:, None] + offsets[None, :], 0, (count - 2)[:, None])


# ---------------------------------------------------------------------------
# Clearance of a tree
# ---------------------------------------------------------------------------

@dataclass
class ClearanceResult:
    """Per configuration (rows) and pair (columns): clearance (C, P), its
    gradient over the model's global q (C, P, n), and the closest points on
    the pair's first and second object (C, P, 3).  Pairs that could not be
    measured (an object of no length), or that are farther apart than the
    cutoff, have clearance inf, zero gradient and NaN points."""
    clearance: np.ndarray
    gradient: np.ndarray
    pointsA: np.ndarray
    pointsB: np.ndarray


class TreeClearance:
    """Clearances of a set of object pairs over a TreeModel's state, in several
    configurations.  objects: EdgeObject / FrameObject list; pairs: (a, b)
    index pairs into objects (b is the one a window may cut); bodyTransforms:
    one dict body -> 4x4 per configuration; pairLabels: names for reports;
    proximal: node -> S_p for nodes whose proximal part the PathTree does not
    hold (see nodeFrames)."""

    def __init__(self, model: TreeModel, objects: list, pairs: list, bodyTransforms: list,
                 pairLabels: Optional[list] = None, proximal: Optional[dict] = None):
        self.proximal = proximal or {}
        self.model = model
        self.objects = objects
        self.pairs = pairs
        self.bodyTransforms = bodyTransforms
        self.pairLabels = pairLabels or [f"{a}-{b}" for a, b in pairs]

    def evaluate(self, q: Optional[np.ndarray] = None, cutoff: Optional[float] = None,
                 neighbors: int = 2) -> ClearanceResult:
        """The clearances at q (default: the model's current state; given q is
        set on the model).  cutoff: if given, pairs whose clearance is more
        than this are not measured (left at inf): those whose bounding boxes
        are that far apart, or that have no samples that close (so a pair
        within about half a sample spacing of the cutoff may be left out).
        An optimizer only needs the pairs near contact.

        In three phases: the closest samples of each pair (k-d trees, one
        query per pair); the closest points on the segments around them (one
        vectorized call for every pair in every configuration); and the
        derivatives of the points those lie between (an edge sample's in
        configuration c is G_c's rotation times its current one, so each is
        computed once for all configurations, grouped by object)."""
        model = self.model
        if q is not None:
            model.set_q(q)
        n = model.n_total
        sectionFK = [forward_kinematics(sec.chain) for sec in model.sections]
        frames = nodeFrames(model, sectionFK, self.proximal)
        origins = {}
        for obj in self.objects:
            if isinstance(obj, FrameObject):
                for terms in obj.vertices:
                    for _, node, which, _ in terms:
                        if (node, which) not in origins:
                            world, Jw = frames[node][which].pointsAndJacobian(np.zeros(3), n)
                            origins[(node, which)] = (world[0], Jw[0])
        edgeBase = {k: _edgeSamples(obj, model, sectionFK)
                    for k, obj in enumerate(self.objects) if isinstance(obj, EdgeObject)}
        C, P, K = len(self.bodyTransforms), len(self.pairs), len(self.objects)
        clearance = np.full((C, P), np.inf)
        gradient = np.zeros((C, P, n))
        pointsA, pointsB = np.full((C, P, 3), np.nan), np.full((C, P, 3), np.nan)
        pairA = np.array([a for a, _ in self.pairs], dtype=int)
        pairB = np.array([b for _, b in self.pairs], dtype=int)
        radius = np.array([obj.radius for obj in self.objects])
        radii = radius[pairA] + radius[pairB]
        upper = np.full(P, np.inf) if cutoff is None else cutoff + radii

        # Phase 1: prepare every object in every configuration, and find each
        # pair's closest samples.
        prepared = []                                   # [c][k]
        found = []                                      # (c, p, i, j)
        for c, G in enumerate(self.bodyTransforms):
            objs = []
            for k, obj in enumerate(self.objects):
                samples = (_edgeInConfiguration(edgeBase[k], G[obj.body], n) if isinstance(obj, EdgeObject)
                           else _frameSamples(obj, origins, G, n))
                objs.append(_Prepared(samples, obj.window))
            prepared.append(objs)
            candidates = np.arange(P)
            if cutoff is not None:                      # bounding boxes, for all pairs at once
                lo = np.array([o.lo for o in objs])
                hi = np.array([o.hi for o in objs])
                gap = np.linalg.norm(np.maximum(0, np.maximum(lo[pairA] - hi[pairB], lo[pairB] - hi[pairA])), axis=1)
                candidates = np.nonzero(gap <= upper)[0]
            for p in candidates:
                ij = closestSamples(objs[pairA[p]], objs[pairB[p]], upper[p])
                if ij is not None:
                    found.append((c, p, ij[0], ij[1]))
        if not found:
            return ClearanceResult(clearance, gradient, pointsA, pointsB)
        fc, fp, fi, fj = (np.array(col) for col in zip(*found))

        # Phase 2: every prepared object's points in one array, and the closest
        # points on the segments around each pair's closest samples, at once.
        start = np.zeros((C, K), dtype=int)
        count = np.zeros((C, K), dtype=int)
        chunks, total = [], 0
        for c in range(C):
            for k in range(K):
                pts = prepared[c][k].points
                start[c, k], count[c, k] = total, len(pts)
                chunks.append(pts)
                total += len(pts)
        allPoints = np.concatenate(chunks)
        a, b = pairA[fp], pairB[fp]
        segA = _neighborSegments(fi, count[fc, a], neighbors)          # (F, 2*neighbors), local
        segB = _neighborSegments(fj, count[fc, b], neighbors)
        m = segA.shape[1]
        sa = np.repeat(segA, m, axis=1)                                 # (F, m*m) combinations
        sb = np.tile(segB, (1, m))
        ga = (start[fc, a][:, None] + sa).ravel()
        gb = (start[fc, b][:, None] + sb).ravel()
        s_, t_ = closestPointsOnSegments(allPoints[ga], allPoints[ga + 1], allPoints[gb], allPoints[gb + 1])
        pa = allPoints[ga] + s_[:, None] * (allPoints[ga + 1] - allPoints[ga])
        pb = allPoints[gb] + t_[:, None] * (allPoints[gb + 1] - allPoints[gb])
        dist = np.linalg.norm(pa - pb, axis=1).reshape(len(fp), m * m)
        best = np.argmin(dist, axis=1)
        rows = np.arange(len(fp))
        flat = rows * m * m + best
        ia, ib = sa[rows, best], sb[rows, best]
        s, t = s_[flat], t_[flat]
        pa, pb, d = pa[flat], pb[flat], dist[rows, best]
        clearance[fc, fp] = d - radii[fp]
        pointsA[fc, fp], pointsB[fc, fp] = pa, pb

        # Phase 3: derivatives of the segments' end points, grouped by object.
        # Slots 0, 1: A's segment ends; 2, 3: B's.
        reqObj = np.concatenate([a, a, b, b])
        reqC = np.tile(fc, 4)
        reqLocal = np.concatenate([ia, ia + 1, ib, ib + 1])
        J = np.zeros((len(reqObj), 3, n))
        for k in np.unique(reqObj):
            mine = np.nonzero(reqObj == k)[0]
            if isinstance(self.objects[k], EdgeObject):
                # sample indices (into the object's samples, the same in every
                # configuration), computed once, then rotated per configuration
                sample = np.array([prepared[c][k].index[i] for c, i in zip(reqC[mine], reqLocal[mine])])
                uniq, inverse = np.unique(sample, return_inverse=True)
                J0 = _edgeJacobian(edgeBase[k], uniq, n)[inverse]
                R = np.array([prepared[c][k].samples.rotation for c in range(C)])[reqC[mine]]
                J[mine] = np.einsum('mij,mjn->min', R, J0)
            else:
                for c in np.unique(reqC[mine]):
                    rowsC = mine[reqC[mine] == c]
                    J[rowsC] = prepared[c][k].jacAt(reqLocal[rowsC])
        F = len(fp)
        dpa = (1 - s)[:, None, None] * J[:F] + s[:, None, None] * J[F:2 * F]
        dpb = (1 - t)[:, None, None] * J[2 * F:3 * F] + t[:, None, None] * J[3 * F:]
        positive = d > 0
        unit = np.zeros((F, 3))
        unit[positive] = (pa - pb)[positive] / d[positive, None]
        gradient[fc, fp] = np.einsum('fi,fin->fn', unit, dpa - dpb)
        return ClearanceResult(clearance, gradient, pointsA, pointsB)


# ---------------------------------------------------------------------------
# From a KinematicTree
# ---------------------------------------------------------------------------

def bodyTransforms(tree: KinematicTree, configurations: list) -> list:
    """For each configuration (a state per joint), body -> G_c: the motion of
    each joint's distal side from the tree's current configuration
    (BASE_BODY: the identity)."""
    current = [joint.DistalDubinsFrame().A for joint in tree.Joints]
    out = []
    for configuration in configurations:
        moved = copy.deepcopy(tree)
        moved.setConfiguration(list(configuration))
        G = {BASE_BODY: np.eye(4)}
        for i, joint in enumerate(moved.Joints):
            G[i] = joint.DistalDubinsFrame().A @ np.linalg.inv(current[i])
        out.append(G)
    return out


def _edgeParameter(link_q: list, arcLength: float) -> float:
    """The edge parameter u (path joint index + fraction) at an arc length
    along the edge, from its path joints' lengths."""
    s = 0.0
    for local, length in enumerate(link_q):
        if length > 0 and arcLength <= s + length:
            return local + (arcLength - s) / length
        s += length
    return float(len(link_q))


def _samplesForPathJoint(joint, length: float, spacing: float) -> int:
    """Samples along one path joint: none for a roll; for an arc, enough for
    its largest angle (its upper bound, at most pi), so the chord error stays
    below spacing^2 / (8 r) however the arc grows; for a straight, by its
    current length (a straight is exact with any number of samples; more
    help the search for the closest samples)."""
    if joint.joint_type == 'revolute_x':
        return 0
    if joint.joint_type == 'revolute_z':
        radius = abs(joint.offset[1, 3])
        return max(2, int(np.ceil(radius * min(joint.q_max, np.pi) / spacing)) + 1)
    return max(2, int(np.ceil(length / spacing)) + 1)


def buildTreeClearance(tree: KinematicTree, configurations: Optional[list] = None,
                       spacing: Optional[float] = None, rootOnAxis: bool = True):
    """The TreeClearance of a KinematicTree's collision pairs
    (collisionCandidates, with its windows) in the given configurations
    (default: the current one), over the TreeModel of toPathTree(tree).
    spacing: sample spacing along the center lines (default r / 20).
    Returns (clearance, model, candidates): candidates as collisionCandidates
    gives them, one per pair, for comparing with KinematicTree.collision."""
    r = tree.r
    spacing = r / 20 if spacing is None else spacing
    if configurations is None:
        configurations = [[joint.state for joint in tree.Joints]]
    pathTree = toPathTree(tree, rootOnAxis).resolve_targets()
    model = TreeModel(pathTree)
    structure = tree.buildCollisionMatrices()
    candidates, structure = tree.collisionCandidates(None, structure)

    def parentBody(i):
        return BASE_BODY if tree.Parents[i] == -1 else tree.Parents[i]

    def edgeLengths(i):
        joints = pathTree.edge(nodeName(i)).chain.joints
        return [j.length_contribution() for j in joints]

    objectIndex = {}
    objects = []

    def objectFor(k, window):
        kind, node, which = structure.objects[k]
        key = (k, window)
        if key in objectIndex:
            return objectIndex[key]
        v = nodeName(node)
        if kind == 'link':
            lengths = edgeLengths(node)
            samples = [_samplesForPathJoint(j, L, spacing) for L, j in zip(lengths, pathTree.edge(v).chain.joints)]
            u = None if window is None else (_edgeParameter(lengths, window[0]), _edgeParameter(lengths, window[1]))
            obj = EdgeObject(v, tree.Links[node].r, parentBody(node), samples, u)
            length = sum(lengths)
        else:
            joint = tree.Joints[node]
            mine, before = node, parentBody(node)
            if kind == 'half' and isinstance(joint, Revolute):
                split = [(1.0, v, 'N', before if which == 'proximal' else mine)]
            else:
                split = [(0.5, v, 'P', before), (0.5, v, 'D', mine)]
            if kind == 'half' and which == 'proximal':
                vertices = [[(1.0, v, 'P', before)], split]
            elif kind == 'half':
                vertices = [split, [(1.0, v, 'D', mine)]]
            else:                                       # a whole joint: P, N, D
                vertices = [[(1.0, v, 'P', before)], [(1.0, v, 'N', before)], [(1.0, v, 'D', mine)]]
            length = tree.collisionObjectTube(structure, k).length()
            f = None if window is None or length <= 0 else (window[0] / length, window[1] / length)
            obj = FrameObject(vertices, joint.r, max(2, int(np.ceil(length / spacing)) + 1), f)
        objectIndex[key] = len(objects)
        objects.append(obj)
        return objectIndex[key]

    pairs, labels = [], []
    for x, y, tubeX, tubeY, keep in candidates:
        pairs.append((objectFor(x, None), objectFor(y, keep)))
        labels.append(f"{structure.label(x)} vs {structure.label(y)}")
    # A PathTree's root has no incoming edge, so no proximal segments; its
    # proximal half needs them (a fixed transform from its node frame).
    root = tree.Joints[0]
    rootProximal = {nodeName(0): np.linalg.inv(root.ProximalDubinsFrame().A) @ root.DubinsFrame().A}
    clearance = TreeClearance(model, objects, pairs, bodyTransforms(tree, configurations), labels,
                              rootProximal)
    return clearance, model, candidates
