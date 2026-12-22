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
(collisionCandidates; the windows are recomputed from the current link
lengths at every evaluation, see buildTreeClearance):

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
spacing^2 / (8 r) of an arc of radius r.  The number of samples is frozen
when the TreeClearance is built (straights are exact with any number); the
windows follow q, each cut interpolated between samples.  The clearance is a
smooth function of q apart from where the closest segments change and where
a window's end is the closest point.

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
from dataclasses import dataclass, field, replace
from typing import Optional

import numpy as np
from scipy.spatial import cKDTree
from spatialmath.base import trinv

from dubins_gd.kinematics import forward_kinematics
from dubins_gd.path_optimizer import TreeModel

from KinematicTree import KinematicTree, JointHalf, isWaypoint, Revolute, Prismatic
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
    number of points per arc or straight joint (one entry per joint of the
    edge's chain).  Its samples' parameter is u = (path joint index) +
    (fraction along it)."""
    child: str
    radius: float
    body: int
    samplesPerJoint: list


@dataclass
class FrameObject:
    """A polyline through vertices given as weighted sums of node frame
    origins: vertices[k] = [(weight, node, 'P'|'N'|'D', body), ...] (each term
    moves with its own body: a prismatic joint's split point is the midpoint
    of ends in different bodies), densified to `samples` points by arc length.
    Its samples' parameter is the fraction of its length."""
    vertices: list
    radius: float
    samples: int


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
    translation: Optional[np.ndarray] = None  # (and the translation)
    group: Optional[np.ndarray] = None   # frame objects: per point, the vertex interval it starts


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
    Kstart: int = 0                     # the edge's start and end frames: rigid after
    Kend: int = 0                       # the first Kstart / Kend joints of the chain
    startFrame: Optional[np.ndarray] = None
    endFrame: Optional[np.ndarray] = None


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
    Kstart, Kend = sec.n_junction_start, sec.n_junction_start + len(obj.samplesPerJoint)
    ends = dict(Kstart=Kstart, Kend=Kend, startFrame=fk.T_frames[Kstart], endFrame=fk.T_frames[Kend])
    if not pts:
        return _EdgeBase(np.empty((0, 3)), np.empty(0), np.empty(0, dtype=int), np.empty((0, 3)),
                         sec.chain, fk, sec.cols, **ends)
    return _EdgeBase(np.concatenate(pts), np.concatenate(params), np.concatenate(Ks),
                     np.concatenate(owns), sec.chain, fk, sec.cols, **ends)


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
                    edge=base, rotation=R, translation=t)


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
    return _Samples(points, fractions, jacAt, group=vi)


class _Prepared:
    """An object ready for pair queries in one configuration: its samples,
    or with a window (lo, hi) in the samples' parameter only the stretch
    between, its ends interpolated between the neighbouring samples (so the
    cut is exact up to the polyline), without repeated points (consecutive
    path joints share their boundary point, and a zero-angle arc's samples
    coincide, so the segments around the closest sample would have no length;
    the closest point on a zero-length segment is its start anyway), their
    bounding box, and a k-d tree of them built on first use.  Each point is
    (1 - w) samples[i0] + w samples[i1], and so is its derivative."""

    def __init__(self, samples: _Samples, window=None, windowGradient=None):
        V = len(samples.points)
        corrections = {}                                # point index -> extra dp/dq (3, n)
        if window is None or V == 0:
            i0 = np.arange(V)
            i1, w = i0, np.zeros(V)
        else:
            lo, hi = window
            param = samples.param

            def at(u):                                 # (i0, i1, w, dp/du or None) at parameter u
                if u <= param[0] or V == 1:
                    return 0, 0, 0.0, None
                if u >= param[-1]:
                    return V - 1, V - 1, 0.0, None
                j = int(np.clip(np.searchsorted(param, u, side='right') - 1, 0, V - 2))
                span = param[j + 1] - param[j]
                if span <= 0:
                    return j, j, 0.0, None
                return j, j + 1, (u - param[j]) / span, (samples.points[j + 1] - samples.points[j]) / span
            inside = np.nonzero((param > lo) & (param < hi))[0]
            (s0, s1, sw, sdu), (e0, e1, ew, edu) = at(lo), at(hi)
            i0 = np.concatenate([[s0], inside, [e0]]).astype(int)
            i1 = np.concatenate([[s1], inside, [e1]]).astype(int)
            w = np.concatenate([[sw], np.zeros(len(inside)), [ew]])
            if windowGradient is not None:
                # the cut ends move with q as the window does: dp/dq += dp/du du/dq
                dlo, dhi = windowGradient
                if sdu is not None and np.any(dlo):
                    corrections[0] = np.outer(sdu, dlo)
                if edu is not None and np.any(dhi):
                    corrections[len(i0) - 1] = np.outer(edu, dhi)
        points = (1 - w)[:, None] * samples.points[i0] + w[:, None] * samples.points[i1]
        if len(points) > 1:
            step = np.linalg.norm(np.diff(points, axis=0), axis=1)
            distinct = np.concatenate([[True], step > 1e-12])
            if corrections:                             # a removed repeat's correction goes to the point it repeats
                kept = np.cumsum(distinct) - 1
                corrections = {int(kept[k]): v for k, v in corrections.items()}
            i0, i1, w, points = i0[distinct], i1[distinct], w[distinct], points[distinct]
        self.samples = samples
        self.window, self.windowGradient = window, windowGradient
        self._pieces = None                             # (_viewPieces, built on first use)
        self.i0, self.i1, self.w = i0, i1, w            # into samples.points
        self.corrections = corrections
        self.points = points
        self.length = float(np.linalg.norm(np.diff(points, axis=0), axis=1).sum()) if len(points) > 1 else 0.0
        self.lo = self.points.min(axis=0) if len(points) else np.full(3, np.inf)
        self.hi = self.points.max(axis=0) if len(points) else np.full(3, -np.inf)
        self._tree = None

    @property
    def tree(self):
        if self._tree is None:
            self._tree = cKDTree(self.points)
        return self._tree

    def jacAt(self, i: np.ndarray) -> np.ndarray:
        i = np.asarray(i)
        J = self.samples.jacAt(np.concatenate([self.i0[i], self.i1[i]]))
        w = self.w[i][:, None, None]
        out = (1 - w) * J[:len(i)] + w * J[len(i):]
        for row, k in enumerate(i):
            if int(k) in self.corrections:
                out[row] += self.corrections[int(k)]
        return out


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
# Refinement onto the true arcs
# ---------------------------------------------------------------------------

DEFAULT_REFINE = False      # buildTreeClearance: refine closest points onto the true center lines (off: see NEWGD_HANDOFF "Clearance accuracy")
ARC_MIN_SWEEP = 1e-9        # arcs sweeping less (radius x angle) are left as their chords


def _viewPieces(view: _Prepared):
    """The view's center line as pieces on which closest points are found
    exactly: each arc of an edge (its chords replaced by the true arc,
    clipped to the stretch the view covers), and each straight stretch whose
    points move affinely with q (an edge's straight path joint, or a frame
    object's polyline between two vertices), however many samples it has.
    Returns (segPiece: per segment of the view, its piece; pieces: per piece
    arrays isArc, p0, p1 (a straight's ends), start, end (view point indices
    of its ends), and an arc's center, in-plane axes E1, E2 (its points are
    center + rho (cos th E1 + sin th E2)), rho and angle range [thLo, thHi];
    arcs: per piece, for an arc, what its points' derivatives need (path
    joint K, the arc's frame in the current configuration, phi0 and q: the
    fraction of the joint at angle th is (th - phi0) / q, and at a cut end
    of a moving window the cut's gradient), else None)."""
    if view._pieces is not None:
        return view._pieces
    base = view.samples.edge
    nSeg = max(len(view.points) - 1, 0)
    segPiece = np.zeros(nSeg, dtype=int)
    arcs, isArc, starts, ends = [], [], [], []
    if nSeg:
        if base is not None:
            param = view.samples.param
            up = (1 - view.w) * param[view.i0] + view.w * param[view.i1]
            # a segment's path joint: the one its end lies in (u in (L, L + 1]);
            # a segment can start at the end of the joint before a roll (no
            # samples, no length) and end in the arc after it
            local = (np.ceil(up[1:]) - 1).astype(int)
            group = base.Kstart + local
            Rc, tc = view.samples.rotation, view.samples.translation
            lo, hi = view.window if view.window is not None else (-np.inf, np.inf)
            dlo, dhi = view.windowGradient if view.windowGradient is not None else (None, None)
            arcAt = np.zeros(nSeg, dtype=bool)
            for seg in range(nSeg):
                joint = base.chain.joints[group[seg]]
                if joint.joint_type == 'revolute_z':
                    post = joint.post[:3, 3]
                    arcAt[seg] = abs(joint.q) * np.hypot(post[0], post[1]) >= ARC_MIN_SWEEP
        else:
            group = view.samples.group[view.i0[:-1]] if view.samples.group is not None else np.zeros(nSeg, dtype=int)
            arcAt = np.zeros(nSeg, dtype=bool)
        seg = 0
        while seg < nSeg:                              # runs of segments of one group
            end = seg
            while end + 1 < nSeg and group[end + 1] == group[seg]:
                end += 1
            k = len(starts)
            segPiece[seg:end + 1] = k
            starts.append(seg)
            ends.append(end + 1)
            isArc.append(bool(arcAt[seg]))
            if arcAt[seg]:
                K = int(group[seg])
                joint = base.chain.joints[K]
                F = base.fk.T_frames[K] @ joint.offset
                R, o = F[:3, :3], F[:3, 3]
                post = joint.post[:3, 3]
                L = K - base.Kstart
                fLo, fHi = max(up[seg] - L, 0.0), min(up[end + 1] - L, 1.0)
                phi0, q = float(np.arctan2(post[1], post[0])), float(joint.q)
                th = phi0 + q * np.array([fLo, fHi])
                arcs.append(dict(K=K, R=R, o=o, post=post, q=q, rho=float(np.hypot(post[0], post[1])), phi0=phi0,
                                 fLo=fLo, fHi=fHi, thLo=float(th.min()), thHi=float(th.max()),
                                 center=Rc @ (o + post[2] * R[:, 2]) + tc, E1=Rc @ R[:, 0], E2=Rc @ R[:, 1], Rc=Rc,
                                 cutLo=dlo if (np.isfinite(lo) and abs(L + fLo - lo) < 1e-12) else None,
                                 cutHi=dhi if (np.isfinite(hi) and abs(L + fHi - hi) < 1e-12) else None))
            else:
                arcs.append(None)
            seg = end + 1
    m = len(starts)
    pieces = dict(isArc=np.array(isArc, dtype=bool), start=np.array(starts, dtype=int), end=np.array(ends, dtype=int),
                  p0=view.points[np.array(starts, dtype=int)] if m else np.zeros((0, 3)),
                  p1=view.points[np.array(ends, dtype=int)] if m else np.zeros((0, 3)),
                  center=np.zeros((m, 3)), E1=np.zeros((m, 3)), E2=np.zeros((m, 3)),
                  rho=np.zeros(m), thLo=np.zeros(m), thHi=np.zeros(m))
    for k, a in enumerate(arcs):
        if a is not None:
            for key in ('center', 'E1', 'E2', 'rho', 'thLo', 'thHi'):
                pieces[key][k] = a[key]
    view._pieces = (segPiece, pieces, arcs)
    return view._pieces


def _projectOnPrimitives(x, isArc, p0, p1, center, E1, E2, rho, thLo, thHi):
    """Closest points to x (F, 3) on each row's primitives (F, M: segments
    p0-p1, or arcs center + rho (cos th E1 + sin th E2), th in [thLo, thHi]):
    returns the best (point (F, 3), slot (F,), parameter (F,): s along a
    segment or th on an arc)."""
    d = p1 - p0                                                     # segments
    dd = np.einsum('fmi,fmi->fm', d, d)
    sSeg = np.clip(np.einsum('fmi,fmi->fm', x[:, None] - p0, d) / np.maximum(dd, 1e-300), 0, 1)
    ptSeg = p0 + sSeg[..., None] * d
    v = x[:, None] - center                                          # arcs
    psi = np.arctan2(np.einsum('fmi,fmi->fm', v, E2), np.einsum('fmi,fmi->fm', v, E1))
    mid, half = (thLo + thHi) / 2, (thHi - thLo) / 2
    delta = np.mod(psi - mid + np.pi, 2 * np.pi) - np.pi
    th = mid + np.clip(delta, -half, half)
    ptArc = center + rho[..., None] * (np.cos(th)[..., None] * E1 + np.sin(th)[..., None] * E2)
    pts = np.where(isArc[..., None], ptArc, ptSeg)
    par = np.where(isArc, th, sSeg)
    dist = np.linalg.norm(pts - x[:, None], axis=2)
    slot = np.argmin(dist, axis=1)
    rows = np.arange(len(x))
    return pts[rows, slot], slot, par[rows, slot]


def _gatherPrimitives(views, fv, seg, neighbors):
    """Per row: the pieces (_viewPieces) of view fv[f] that its segments
    seg - neighbors .. seg + neighbors belong to (repeats allowed).  Returns
    the arrays _projectOnPrimitives takes (F, M) and each slot's piece."""
    used = np.unique(fv)
    where = {int(v): k for k, v in enumerate(used)}
    built = [_viewPieces(views[v]) for v in used]
    nSeg = np.array([len(b[0]) for b in built])
    segOffset = np.concatenate([[0], np.cumsum(nSeg)[:-1]])
    nPiece = np.array([len(b[1]['isArc']) for b in built])
    pieceOffset = np.concatenate([[0], np.cumsum(nPiece)[:-1]])
    segPieceAll = np.concatenate([b[0] + pieceOffset[k] for k, b in enumerate(built)])
    cat = lambda key: np.concatenate([b[1][key] for b in built])
    u = np.array([where[int(v)] for v in fv])
    segs = np.clip(seg[:, None] + np.arange(-neighbors, neighbors + 1)[None, :], 0, (nSeg[u] - 1)[:, None])
    g = segPieceAll[segOffset[u][:, None] + segs]                  # global piece index
    prims = tuple(cat(key)[g] for key in ('isArc', 'p0', 'p1', 'center', 'E1', 'E2', 'rho', 'thLo', 'thHi'))
    return prims, g - pieceOffset[u][:, None]


def _arcPointJacobians(items: list, n: int) -> list:
    """dp/dq (3, n) of points on arcs of edge views (see _edgeJacobian), for
    items (view, arc, th): the point at angle th, with a moving window's cut
    end's motion if th is there.  Grouped by path joint, as the samples'."""
    out = [None] * len(items)
    groups = {}
    for k, (view, arc, th) in enumerate(items):
        groups.setdefault((id(view.samples.edge), arc['K']), []).append(k)
    for (_, K), ks in groups.items():
        base = items[ks[0]][0].samples.edge
        arc0 = items[ks[0]][1]
        R, o, post, q, rho = arc0['R'], arc0['o'], arc0['post'], arc0['q'], arc0['rho']
        th = np.array([items[k][2] for k in ks])
        p = (o + post[2] * R[:, 2])[None] + rho * (np.cos(th)[:, None] * R[:, 0] + np.sin(th)[:, None] * R[:, 1])
        f = (th - arc0['phi0']) / q
        zxp = np.cross(R[:, 2], p - o)                                   # (m, 3)
        J = np.zeros((len(ks), 3, n))
        J[:, :, base.cols[:K]] = spatialPointJacobian(base.chain, base.fk, int(K), p)
        J[:, :, base.cols[K]] = f[:, None] * zxp
        for m, k in enumerate(ks):
            view, arc, _ = items[k]
            Jk = arc['Rc'] @ J[m]
            tangent = arc['Rc'] @ (q * zxp[m])                          # dp/du (u = local + f)
            for cut, fEnd in ((arc['cutLo'], arc['fLo']), (arc['cutHi'], arc['fHi'])):
                if cut is not None and np.any(cut) and abs(f[m] - fEnd) < 1e-12:
                    Jk = Jk + np.outer(tangent, cut)
            out[k] = Jk
    return out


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
    hold (see nodeFrames).

    windows: optional function of the model (at the state being evaluated)
    returning (lo, hi, dlo, dhi): lo and hi (C, P), the stretch of each
    pair's object b that counts in each configuration, in b's sample
    parameter (-inf, inf: all of it; hi <= lo: the pair is not measured), and
    their derivatives over the global q (C, P, n; may be None).  Evaluated
    at every evaluate, so windows that depend on q (KinematicTree's path
    window depends on the link lengths) follow it, and a clearance measured
    at a window's end includes the end's motion.

    Objects shorter than MIN_LENGTH (in a configuration) are not measured,
    as KinematicTree.collision skips them.

    flatEnds: measure as KinematicTree.collision does, with flat ends: for a
    pair without a window, max(d1, d2), d1 the smallest flat-ended distance
    from b to a point of a's center line, less a's radius (a round, b flat),
    d2 the other way round; for a windowed pair, d2 alone (the cut part b
    stays round).  Each is at least the round clearance, and at most the
    true distance between the flat-ended solids.  They differ from the round
    clearance only where a closest point is at a physical end of its part (not
    where a window cuts it) with the other part beyond that end's plane; there
    the end ball is replaced by the end disc (point to disc distance, closed
    form) and the minimum over the other center line is refined near it.
    Measured on the polyline tube (the center-line samples), which near the
    end of an arc of radius r (the Dubins radius equals the tube radius)
    ends exactly at the end disc while the true outer wall lies in the end
    plane: the clearance can exceed the true one there by up to ~2e-3 r
    (seen once in testFlatEnds).
    KinematicTree.collision also lets two parts touch end to end (closest
    points within r of an end of each) unless their end discs cross; that
    yes/no exemption is not modelled (conservative).  Pairs farther apart
    than FLAT_REACH_RADII radii (round) keep the round clearance, a lower
    bound (an optimizer only needs the pairs near contact)."""

    MIN_LENGTH = 1e-5
    FLAT_REACH_RADII = 2.0      # flatEnds: pairs farther apart than this (round, in radii) stay round
    REFINE_NEIGHBORS = 2        # refine: the pieces of the segments within this many of the closest
    REFINE_ITERATIONS = 30      # refine: alternating projections

    def __init__(self, model: TreeModel, objects: list, pairs: list, bodyTransforms: list,
                 pairLabels: Optional[list] = None, proximal: Optional[dict] = None,
                 windows=None, flatEnds: bool = False, refine: bool = True, spacing: Optional[float] = None):
        self.flatEnds = flatEnds
        self.refine = refine
        # straights longer than when built get more samples (evaluate);
        # samplePoints keeps the counts the objects were built with
        self.spacing = spacing
        self._builtCounts = [list(obj.samplesPerJoint) if isinstance(obj, EdgeObject) else None for obj in objects]
        self.proximal = proximal or {}
        self.model = model
        self.objects = objects
        self.pairs = pairs
        self.bodyTransforms = bodyTransforms
        self.pairLabels = pairLabels or [f"{a}-{b}" for a, b in pairs]
        self.windows = windows

    def _resampleStraights(self, model) -> None:
        """Give each straight path joint enough samples for its current
        length at the spacing: max(its count when built, ceil(L / h) + 1),
        a function of the current state alone (so evaluations, and runs
        resumed from a checkpoint, do not depend on the states visited
        before).  A straight that was short
        when the clearance was built (two-stage starts from a length-only
        result with many near-zero straights) would otherwise be sampled ever
        more sparsely as it grows, and the search for closest points between
        nearly parallel tubes would lose accuracy (see clearanceErrorBudget).
        Arcs need none: they are sampled for their largest angle."""
        if self.spacing is None:
            return
        for obj in self.objects:
            if not isinstance(obj, EdgeObject):
                continue
            sec = model.sections[model.section_into[obj.child]]
            built = self._builtCounts[self.objects.index(obj)]
            for local, count in enumerate(built):
                joint = sec.chain.joints[sec.n_junction_start + local]
                if count and joint.joint_type == 'prismatic_x':
                    obj.samplesPerJoint[local] = max(count, int(np.ceil(abs(joint.q) / self.spacing)) + 1)

    def samplePoints(self, q: Optional[np.ndarray] = None, byObject: bool = False, built: bool = True):
        """Every sample point of every object, in every configuration, at q
        (default: the model's current state): (C * V, 3), in the same order
        at any q (sample counts are fixed), so the motion of each point
        between two states is the difference.  byObject: instead, a list
        per configuration of each object's points.  built (default): with
        the sample counts the clearance was built with (fixed); False: with
        the counts evaluate has grown straights to."""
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
        perConfiguration = []
        for G in self.bodyTransforms:
            objs = []
            for k, obj in enumerate(self.objects):
                if isinstance(obj, EdgeObject):
                    base = _edgeSamples(replace(obj, samplesPerJoint=self._builtCounts[k]) if built else obj,
                                        model, sectionFK)
                    g = G[obj.body]
                    objs.append(base.points @ g[:3, :3].T + g[:3, 3])
                else:
                    objs.append(_frameSamples(obj, origins, G, n).points)
            perConfiguration.append(objs)
        if byObject:
            return perConfiguration
        return np.concatenate([p for objs in perConfiguration for p in objs])

    def largestSpacing(self, q: Optional[np.ndarray] = None) -> float:
        """The largest distance between consecutive samples of any object in
        any configuration at q (default: the model's current state).  Sample
        counts are fixed when the clearance is built, so a straight that has
        grown since is sampled more sparsely than the spacing asked for."""
        if q is not None:
            self.model.set_q(q)
        self._resampleStraights(self.model)             # as evaluate would at q
        largest = 0.0
        for objs in self.samplePoints(None, byObject=True, built=False):
            for points in objs:
                if len(points) > 1:
                    largest = max(largest, float(np.linalg.norm(np.diff(points, axis=0), axis=1).max()))
        return largest

    def evaluate(self, q: Optional[np.ndarray] = None, cutoff: Optional[float] = None,
                 neighbors: int = 2) -> ClearanceResult:
        """The clearances at q (default: the model's current state; given q is
        set on the model).  cutoff: if given, pairs whose clearance is more
        than this are not measured (left at inf): those whose bounding boxes
        are that far apart, or that have no samples that close (so a pair
        within about half a sample spacing of the cutoff may be left out).
        An optimizer only needs the pairs near contact.  Pairs whose window
        leaves nothing are not measured either.

        In three phases: the closest samples of each pair (k-d trees, one
        query per pair); the closest points on the segments around them (one
        vectorized call for every pair in every configuration); and the
        derivatives of the points those lie between (an edge sample's in
        configuration c is G_c's rotation times its current one, so each is
        computed once for all configurations, grouped by object).  A
        windowed pair measures a view of its object b clipped to the window
        (ends interpolated between samples); the window's own motion with q
        is not part of the derivative."""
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
        self._resampleStraights(model)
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
        dLo = dHi = None
        if self.windows is None:
            winLo, winHi = np.full((C, P), -np.inf), np.full((C, P), np.inf)
        else:
            winLo, winHi, dLo, dHi = self.windows(model)
        windowed = np.isfinite(winLo) | np.isfinite(winHi)

        # Phase 1: prepare every object in every configuration (and a clipped
        # view of b for each windowed pair), and find each pair's closest
        # samples.  views: every prepared view, of every configuration.
        views, viewC, viewK = [], [], []
        found = []                                      # (c, p, view a, view b, i, j)
        for c, G in enumerate(self.bodyTransforms):
            full = []
            for k, obj in enumerate(self.objects):
                samples = (_edgeInConfiguration(edgeBase[k], G[obj.body], n) if isinstance(obj, EdgeObject)
                           else _frameSamples(obj, origins, G, n))
                full.append(len(views))
                views.append(_Prepared(samples))
                viewC.append(c)
                viewK.append(k)
            va = np.array(full)[pairA]
            vb = np.array(full)[pairB]
            length = np.array([views[v].length for v in full])
            measured = ~(winHi[c] <= winLo[c]) & (length[pairA] >= self.MIN_LENGTH) & (length[pairB] >= self.MIN_LENGTH)
            for p in np.nonzero(windowed[c] & measured)[0]:
                vb[p] = len(views)
                gradient_ = None if dLo is None else (dLo[c, p], dHi[c, p])
                views.append(_Prepared(views[full[pairB[p]]].samples, (winLo[c, p], winHi[c, p]), gradient_))
                viewC.append(c)
                viewK.append(pairB[p])
            candidates = np.nonzero(measured)[0]
            if cutoff is not None:                      # bounding boxes, for all pairs at once
                lo = np.array([views[v].lo for v in range(len(views))])
                hi = np.array([views[v].hi for v in range(len(views))])
                gap = np.linalg.norm(np.maximum(0, np.maximum(lo[va] - hi[vb], lo[vb] - hi[va])), axis=1)
                candidates = candidates[gap[candidates] <= upper[candidates]]
            for p in candidates:
                ij = closestSamples(views[va[p]], views[vb[p]], upper[p])
                if ij is not None:
                    found.append((c, p, va[p], vb[p], ij[0], ij[1]))
        if not found:
            return ClearanceResult(clearance, gradient, pointsA, pointsB)
        fc, fp, fva, fvb, fi, fj = (np.array(col) for col in zip(*found))

        # Phase 2: every view's points in one array, and the closest points on
        # the segments around each pair's closest samples, at once.
        count = np.array([len(v.points) for v in views])
        start = np.concatenate([[0], np.cumsum(count)[:-1]])
        allPoints = np.concatenate([v.points for v in views])
        segA = _neighborSegments(fi, count[fva], neighbors)            # (F, 2*neighbors), local
        segB = _neighborSegments(fj, count[fvb], neighbors)
        m = segA.shape[1]
        sa = np.repeat(segA, m, axis=1)                                 # (F, m*m) combinations
        sb = np.tile(segB, (1, m))
        ga = (start[fva][:, None] + sa).ravel()
        gb = (start[fvb][:, None] + sb).ravel()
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
        viewC, viewK = np.array(viewC), np.array(viewK)

        # Phase 2b (flatEnds): where a closest point is at a physical end with
        # the other part beyond that end's plane, the one-sided flat-ended
        # values (see the class docstring); their gradients replace the round
        # ones after phase 3.
        flatGradient = {}                               # row f -> gradient (n,)
        if self.flatEnds:
            count = np.array([len(v.points) for v in views])

            def viewPointJacobians(v, idx):
                view, k = views[v], viewK[v]
                idx = np.atleast_1d(np.asarray(idx))
                both = np.concatenate([view.i0[idx], view.i1[idx]])
                if isinstance(self.objects[k], EdgeObject):
                    J0 = np.einsum('ij,vjn->vin', view.samples.rotation, _edgeJacobian(edgeBase[k], both, n))
                else:
                    J0 = view.samples.jacAt(both)
                w = view.w[idx][:, None, None]
                J = (1 - w) * J0[:len(idx)] + w * J0[len(idx):]
                for row, i in enumerate(idx):
                    if int(i) in view.corrections:
                        J[row] += view.corrections[int(i)]
                return J

            def pointOnView(v, seg, u):
                P = views[v].points
                x = P[seg] + u * (P[seg + 1] - P[seg])
                J = viewPointJacobians(v, [seg, seg + 1])
                return x, (1 - u) * J[0] + u * J[1]

            def physicalEnd(v, which):
                """(center, outward normal) of view v's start or end, if it is
                a physical end of its part (not a window's cut), else None."""
                view, k = views[v], viewK[v]
                P, S = view.points, view.samples.points
                if len(P) < 2:
                    return None
                i, inner, si = (0, 1, 0) if which == 'start' else (-1, -2, -1)
                if np.linalg.norm(P[i] - S[si]) > 1e-12:
                    return None
                if isinstance(self.objects[k], EdgeObject):
                    base = edgeBase[k]
                    x = (base.startFrame if which == 'start' else base.endFrame)[:3, 0]
                    out = view.samples.rotation @ (-x if which == 'start' else x)
                else:
                    out = P[i] - P[inner]
                    out = out / np.linalg.norm(out)
                return P[i], out

            def discJacobian(v, which, z):
                """dz/dq of a point z rigidly attached to view v's end frame."""
                k, c = viewK[v], viewC[v]
                obj, G = self.objects[k], self.bodyTransforms[viewC[v]]
                J = np.zeros((3, n))
                if isinstance(obj, EdgeObject):
                    base, g = edgeBase[k], G[obj.body]
                    zCurrent = g[:3, :3].T @ (z - g[:3, 3])
                    K = base.Kstart if which == 'start' else base.Kend
                    if K:
                        J[:, base.cols[:K]] = spatialPointJacobian(base.chain, base.fk, K, zCurrent)[0]
                    return g[:3, :3] @ J
                for weight, node, frameName, body in obj.vertices[0 if which == 'start' else -1]:
                    g = G[body]
                    zCurrent = g[:3, :3].T @ (z - g[:3, 3])
                    attached = frames[node][frameName]
                    local = attached.T[:3, :3].T @ (zCurrent - attached.T[:3, 3])
                    _, Jw = attached.pointsAndJacobian(local, n)
                    J += weight * (g[:3, :3] @ Jw[0])
                return J

            def oneSided(vRound, vFlat, rRound, rFlat, middle, reach):
                """min over vRound's center line of the distance to vFlat as a
                flat-ended tube, less rRound: (value, x, dx/dq, partner,
                dpartner/dq).  vFlat's distance at a point x is the smallest of
                the distances to its two end discs and to its sides: the
                perpendicular feet strictly inside its segments, and its
                interior vertices whose region holds x (the end vertices'
                balls, the round caps, are left out)."""
                Y = views[vFlat].points
                # only vFlat's segments near the contact (within `reach` of
                # `middle`): the minimum lies there, and leaving out far
                # segments can only raise h away from it
                near = np.linalg.norm(Y - middle, axis=1) <= reach
                segNear = near[:-1] | near[1:]
                segIdx = np.nonzero(segNear)[0]
                Ya, dY = Y[:-1][segNear], (Y[1:] - Y[:-1])[segNear]
                dY2 = np.maximum(np.einsum('ij,ij->i', dY, dY), 1e-300)
                vtxIdx = np.array([i for i in range(1, len(Y) - 1) if segNear[i - 1] and segNear[i]], dtype=int)
                discs = [(which,) + physicalEnd(vFlat, which) for which in ('start', 'end')
                         if physicalEnd(vFlat, which) is not None]
                # the first and last segments' sides reach the exact end
                # planes (a chord is tilted by half a sample angle from the
                # end tangent, which left a thin wedge behind the end plane
                # measured to the disc instead of the side)
                Tlo, Thi = np.zeros(len(segIdx)), np.ones(len(segIdx))
                for which, c0, e in discs:
                    j_ = 0 if which == 'start' else len(Y) - 2
                    hit = np.nonzero(segIdx == j_)[0]
                    if len(hit):
                        k_ = hit[0]
                        de = dY[k_] @ e
                        if abs(de) > 1e-12:
                            Tplane = ((c0 - Ya[k_]) @ e) / de
                            if which == 'start':
                                Tlo[k_] = min(Tplane, 0.0)
                            else:
                                Thi[k_] = max(Tplane, 1.0)

                def h(X):
                    best = np.full(len(X), np.inf)
                    kind = np.zeros(len(X), dtype=int)          # 0 disc start, 1 disc end, 2 segment, 3 vertex
                    arg = np.zeros(len(X), dtype=int)
                    targ = np.zeros(len(X))
                    for i_, (which, c0, e) in enumerate(discs):
                        rel = X - c0
                        axial = rel @ e
                        rho = np.linalg.norm(rel - axial[:, None] * e, axis=1)
                        dist = np.sqrt(axial ** 2 + np.maximum(rho - rFlat, 0.0) ** 2)   # to the planar disc
                        better = dist < best
                        best[better], kind[better] = dist[better], 0 if which == 'start' else 1
                    T = np.einsum('mij,ij->mi', X[:, None, :] - Ya[None], dY) / dY2
                    inside = (T > Tlo[None]) & (T < Thi[None])
                    D = np.linalg.norm(X[:, None, :] - (Ya[None] + np.clip(T, Tlo, Thi)[..., None] * dY[None]),
                                       axis=2) - rFlat
                    D[~inside] = np.inf
                    if len(segIdx):
                        j = np.argmin(D, axis=1)
                        dj = D[np.arange(len(X)), j]
                        better = dj < best
                        best[better], kind[better], arg[better] = dj[better], 2, segIdx[j[better]]
                        targ[better] = T[np.arange(len(X)), j][better]
                    if len(vtxIdx):                             # interior vertices near the contact
                        V = Y[vtxIdx]
                        before, after = Y[vtxIdx] - Y[vtxIdx - 1], Y[vtxIdx + 1] - Y[vtxIdx]
                        rel = X[:, None, :] - V[None]
                        region = (np.einsum('mij,ij->mi', rel, before) >= 0) & (np.einsum('mij,ij->mi', rel, after) <= 0)
                        DV = np.linalg.norm(rel, axis=2) - rFlat
                        DV[~region] = np.inf
                        jv = np.argmin(DV, axis=1)
                        dv = DV[np.arange(len(X)), jv]
                        better = dv < best
                        best[better], kind[better], arg[better] = dv[better], 3, vtxIdx[jv[better]]
                    return best, kind, arg, targ

                X = views[vRound].points
                candidates_ = np.nonzero(np.linalg.norm(X - middle, axis=1) <= reach)[0]
                if not len(candidates_):
                    return None
                vals = h(X[candidates_])[0]
                i = int(candidates_[np.argmin(vals)])
                best = (float(np.min(vals)), max(i - 1, 0), 1.0 if i > 0 else 0.0)
                for seg in (i - 1, i):
                    if 0 <= seg < len(X) - 1:
                        a_, b_ = X[seg], X[seg + 1]
                        us = np.linspace(0, 1, 65)          # a grid on the segment, then a finer one
                        for _ in range(2):
                            vals_ = h(a_ + us[:, None] * (b_ - a_))[0]
                            k_ = int(np.argmin(vals_))
                            u, val = us[k_], vals_[k_]
                            step = us[1] - us[0]
                            us = np.clip(np.linspace(u - step, u + step, 65), 0, 1)
                        if val < best[0]:
                            best = (val, seg, u)
                val, seg, u = best
                if not np.isfinite(val):
                    return None
                x, Jx = pointOnView(vRound, seg, u)
                _, kind, arg, targ = (q_[0] for q_ in h(x[None]))
                if kind in (0, 1):                          # an end disc's closest point
                    which = 'start' if kind == 0 else 'end'
                    _, c0, e = next(d_ for d_ in discs if d_[0] == which)
                    rel = x - c0
                    radial = rel - (rel @ e) * e
                    rho = np.linalg.norm(radial)
                    z = c0 + radial * min(1.0, rFlat / max(rho, 1e-300))
                    Jz = discJacobian(vFlat, which, z)
                elif kind == 2:                             # a side: the foot on segment arg
                    z, Jz = pointOnView(vFlat, int(arg), float(targ))
                else:                                       # a side: interior vertex arg
                    z, Jz = Y[int(arg)], viewPointJacobians(vFlat, [int(arg)])[0]
                # z: the disc's closest point, or the side's center-line point
                # (the gradient n . (dx - dz) is the same either way)
                return val - rRound, x, Jx, z, Jz

            for f in range(len(fp)):
                c, pIdx, va_, vb_ = fc[f], fp[f], fva[f], fvb[f]
                ra, rb = radius[pairA[pIdx]], radius[pairB[pIdx]]
                round_ = clearance[c, pIdx]
                if round_ > self.FLAT_REACH_RADII * max(ra, rb):
                    continue                                # far apart: round (a lower bound)
                best = None
                ends = {}
                for v, seg, u, other, tag in ((va_, ia[f], s[f], pb[f], 'a'), (vb_, ib[f], t[f], pa[f], 'b')):
                    for which, atEnd in (('start', seg == 0 and u <= 1e-12),
                                         ('end', seg == count[v] - 2 and u >= 1 - 1e-12)):
                        if atEnd:
                            end = physicalEnd(v, which)
                            if end is not None and (other - end[0]) @ end[1] > 1e-12:
                                ends[tag] = (end[0], end[1], which)
                candidatesF = []
                middle = (pa[f] + pb[f]) / 2
                reach = np.linalg.norm(pa[f] - pb[f]) + 4 * max(ra, rb)
                if 'b' in ends and not windowed[c, pIdx]:   # d1: a round, b flat (b's end capped)
                    out = oneSided(va_, vb_, ra, rb, middle, reach)
                    if out is not None:
                        value, x, Jx, z, Jz = out
                        candidatesF.append((value, x, z, Jx, Jz, False))
                if 'a' in ends:                             # d2: b round, a flat (a's end capped)
                    out = oneSided(vb_, va_, rb, ra, middle, reach)
                    if out is not None:
                        value, y, Jy, z, Jz = out
                        candidatesF.append((value, z, y, Jz, Jy, True))
                for value, pA, pB, JA, JB, _ in candidatesF:
                    if value > round_ and (best is None or value > best[0]):
                        best = (value, pA, pB, JA, JB)
                if best is not None:
                    value, pA, pB, JA, JB = best
                    clearance[c, pIdx] = value
                    pointsA[c, pIdx], pointsB[c, pIdx] = pA, pB
                    dvec = pA - pB
                    nrm = np.linalg.norm(dvec)
                    unitF = dvec / nrm if nrm > 0 else np.zeros(3)
                    flatGradient[f] = unitF @ (JA - JB)
        self.lastFlatEnds = len(flatGradient)

        # Phase 2c (refine): the closest points on the true center lines
        # rather than on the polylines near the closest samples: over the
        # pieces (_viewPieces: whole arcs, whole straights) around them,
        # alternating projections (each exact in closed form) from the
        # polyline's closest points, and the closest points of every pair of
        # straights in closed form (alternating projections converge slowly
        # between nearly parallel straights); the closer of the two.  Whole
        # pieces, because along nearly parallel tubes the closest samples can
        # be many segments from the closest points.  Not for pairs flat ends set.
        arcJacobian = {}                                # (row, 'a'|'b') -> dp/dq (3, n)
        if self.refine:
            flatRows = np.zeros(len(fp), dtype=bool)
            flatRows[list(flatGradient)] = True
            todo = np.nonzero(~flatRows)[0]
        if self.refine and len(todo):
            PA, pieceA = _gatherPrimitives(views, fva[todo], ia[todo], self.REFINE_NEIGHBORS)
            PB, pieceB = _gatherPrimitives(views, fvb[todo], ib[todo], self.REFINE_NEIGHBORS)
            xb = pb[todo]
            for _ in range(self.REFINE_ITERATIONS):
                xa, slotA, parA = _projectOnPrimitives(xb, *PA)
                xb, slotB, parB = _projectOnPrimitives(xa, *PB)
            xa, slotA, parA = _projectOnPrimitives(xb, *PA)
            dNew = np.linalg.norm(xa - xb, axis=1)
            # straight x straight, in closed form
            M = PA[0].shape[1]
            sA = np.repeat(np.arange(M), M)
            sB = np.tile(np.arange(M), M)
            straight = ~PA[0][:, sA] & ~PB[0][:, sB]                   # (T, M*M)
            if straight.any():
                rr, cc = np.nonzero(straight)
                a0, a1 = PA[1][rr, sA[cc]], PA[2][rr, sA[cc]]
                b0, b1 = PB[1][rr, sB[cc]], PB[2][rr, sB[cc]]
                u_, v_ = closestPointsOnSegments(a0, a1, b0, b1)
                qa = a0 + u_[:, None] * (a1 - a0)
                qb = b0 + v_[:, None] * (b1 - b0)
                dd = np.full(straight.shape, np.inf)
                dd[rr, cc] = np.linalg.norm(qa - qb, axis=1)
                best = np.argmin(dd, axis=1)
                use = dd[np.arange(len(todo)), best] < dNew
                if use.any():
                    lookup = np.full(straight.shape, -1)
                    lookup[rr, cc] = np.arange(len(rr))
                    hit = lookup[np.nonzero(use)[0], best[use]]
                    xa[use], xb[use] = qa[hit], qb[hit]
                    slotA[use], slotB[use] = sA[best[use]], sB[best[use]]
                    parA[use], parB[use] = u_[hit], v_[hit]
                    dNew[use] = dd[np.nonzero(use)[0], best[use]]
            pa, pb, d = pa.copy(), pb.copy(), d.copy()
            ia, ib, s, t = ia.copy(), ib.copy(), s.copy(), t.copy()
            pa[todo], pb[todo], d[todo] = xa, xb, dNew
            clearance[fc[todo], fp[todo]] = dNew - radii[fp[todo]]
            pointsA[fc[todo], fp[todo]], pointsB[fc[todo], fp[todo]] = xa, xb
            # back to (segment, parameter) for points on straights, and the
            # derivatives of points on arcs
            keys, items = [], []
            rows = np.arange(len(todo))
            for side, slot, par, piece, fv, x in (('a', slotA, parA, pieceA, fva, xa), ('b', slotB, parB, pieceB, fvb, xb)):
                which = piece[rows, slot]
                for k in range(len(todo)):
                    view = views[fv[todo[k]]]
                    _, pcs, arcs = _viewPieces(view)
                    w = which[k]
                    if arcs[w] is not None:
                        keys.append((todo[k], side))
                        items.append((view, arcs[w], par[k]))
                        continue
                    a, b = pcs['start'][w], pcs['end'][w]
                    pts = view.points[a:b + 1]
                    cum = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))])
                    target = par[k] * cum[-1]
                    j = int(np.clip(np.searchsorted(cum, target, side='right') - 1, 0, len(pts) - 2))
                    span = cum[j + 1] - cum[j]
                    local = float(np.clip((target - cum[j]) / span, 0, 1)) if span > 0 else 0.0
                    if side == 'a':
                        ia[todo[k]], s[todo[k]] = a + j, local
                    else:
                        ib[todo[k]], t[todo[k]] = a + j, local
            arcJacobian = dict(zip(keys, _arcPointJacobians(items, n)))

        # Phase 3: derivatives of the segments' end points, grouped by object.
        # Slots 0, 1: A's segment ends; 2, 3: B's.  Each view point is
        # (1 - w) sample i0 + w sample i1.
        reqV = np.concatenate([fva, fva, fvb, fvb])
        reqLocal = np.concatenate([ia, ia + 1, ib, ib + 1])
        reqK, reqC = viewK[reqV], viewC[reqV]
        reqI0 = np.array([views[v].i0[i] for v, i in zip(reqV, reqLocal)])
        reqI1 = np.array([views[v].i1[i] for v, i in zip(reqV, reqLocal)])
        reqW = np.array([views[v].w[i] for v, i in zip(reqV, reqLocal)])[:, None, None]
        J = np.zeros((len(reqV), 3, n))
        for k in np.unique(reqK):
            mine = np.nonzero(reqK == k)[0]
            if isinstance(self.objects[k], EdgeObject):
                # sample indices (the same in every configuration), computed
                # once, then rotated per configuration
                uniq, inverse = np.unique(np.concatenate([reqI0[mine], reqI1[mine]]), return_inverse=True)
                J0 = _edgeJacobian(edgeBase[k], uniq, n)[inverse]
                J0 = (1 - reqW[mine]) * J0[:len(mine)] + reqW[mine] * J0[len(mine):]
                R = np.array([views[v].samples.rotation for v in reqV[mine]])
                J[mine] = np.einsum('mij,mjn->min', R, J0)
            else:
                for c in np.unique(reqC[mine]):
                    rowsC = mine[reqC[mine] == c]
                    samples = views[reqV[rowsC[0]]].samples      # the object's samples in configuration c
                    Js = samples.jacAt(np.concatenate([reqI0[rowsC], reqI1[rowsC]]))
                    J[rowsC] = (1 - reqW[rowsC]) * Js[:len(rowsC)] + reqW[rowsC] * Js[len(rowsC):]
        for row, (v, i) in enumerate(zip(reqV, reqLocal)):       # moving window ends
            if views[v].corrections and int(i) in views[v].corrections:
                J[row] += views[v].corrections[int(i)]
        F = len(fp)
        dpa = (1 - s)[:, None, None] * J[:F] + s[:, None, None] * J[F:2 * F]
        dpb = (1 - t)[:, None, None] * J[2 * F:3 * F] + t[:, None, None] * J[3 * F:]
        for (row, side), Jp in arcJacobian.items():
            (dpa if side == 'a' else dpb)[row] = Jp
        positive = d > 0
        unit = np.zeros((F, 3))
        unit[positive] = (pa - pb)[positive] / d[positive, None]
        gradient[fc, fp] = np.einsum('fi,fin->fn', unit, dpa - dpb)
        for f, g in flatGradient.items():
            gradient[fc[f], fp[f]] = g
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


def _jointPartLengths(tree: KinematicTree) -> tuple:
    """Per node, the lengths along the path of its proximal and distal parts
    (as KinematicTree.collisionObjectIntervals: the two halves of a joint
    that splits into halves, otherwise 0 and its whole length).  They depend
    on the configuration (a prismatic joint's state), not on the optimizer's
    variables."""
    n = len(tree.Joints)
    prox, dist = np.zeros(n), np.zeros(n)
    for i, joint in enumerate(tree.Joints):
        if not isWaypoint(joint) and tree.splitsIntoHalves(joint):
            prox[i] = JointHalf(joint, 'proximal').length()
            dist[i] = JointHalf(joint, 'distal').length()
        else:
            p, d = np.asarray(joint.ProximalDubinsFrame().t), np.asarray(joint.DistalDubinsFrame().t)
            center = np.asarray(joint.Pose.t)
            dist[i] = np.linalg.norm(center - p) + np.linalg.norm(d - center)
    return prox, dist


def buildTreeClearance(tree: KinematicTree, configurations: Optional[list] = None,
                       spacing: Optional[float] = None, rootOnAxis: bool = True, flatEnds: bool = False,
                       refine: Optional[bool] = None):
    """The TreeClearance of a KinematicTree's collision pairs in the given
    configurations (default: the current one), over the TreeModel of
    toPathTree(tree).  spacing: sample spacing along the center lines
    (default r / 20).

    Pairs: every pair of KinematicTree's collision structure
    (buildCollisionMatrices: which pairs is a matter of structure only).  The
    path window (collisionCandidates: parts less than PATH_WINDOW_RADII * r
    apart along the path are cut back, or left out) depends on the link
    lengths, so on q, and on the configuration (prismatic joints); it is
    recomputed at every evaluation, in each configuration, exactly as
    collisionCandidates computes it.  Which part of a pair is cut, and from
    which end, is a matter of structure; each pair is (other, cut part).  A
    pair enters the window where its two parts are pi r apart along the path,
    and a center line of curvature <= 1/r has a chord of at least 2r there,
    so the clearance does not jump as pairs come and go.

    flatEnds: measure with flat ends, as KinematicTree.collision does (see
    TreeClearance).

    Returns (clearance, model, pairs): pairs[p] = (x, y), the indices into
    the collision structure's objects of pair p (checkedPairs gives
    KinematicTree's candidate for each in any configuration)."""
    r = tree.r
    spacing = r / 20 if spacing is None else spacing
    if configurations is None:
        configurations = [[joint.state for joint in tree.Joints]]
    pathTree = toPathTree(tree, rootOnAxis).resolve_targets()
    model = TreeModel(pathTree)
    structure = tree.buildCollisionMatrices()
    configuredTrees = [tree]
    for configuration in configurations:
        moved = copy.deepcopy(tree)
        moved.setConfiguration(list(configuration))
        configuredTrees.append(moved)
    nNodes = len(tree.Joints)

    def parentBody(i):
        return BASE_BODY if tree.Parents[i] == -1 else tree.Parents[i]

    objects = []
    for k, (kind, node, which) in enumerate(structure.objects):
        v = nodeName(node)
        if kind == 'link':
            joints = pathTree.edge(v).chain.joints
            samples = [_samplesForPathJoint(j, j.length_contribution(), spacing) for j in joints]
            objects.append(EdgeObject(v, tree.Links[node].r, parentBody(node), samples))
            continue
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
        # sampled for its longest configuration (a prismatic joint's parts
        # lengthen with its state), so no configuration is sampled more sparsely
        length = max(t.collisionObjectTube(structure, k).length() for t in configuredTrees)
        objects.append(FrameObject(vertices, joint.r, max(2, int(np.ceil(length / spacing)) + 1)))

    # Pairs, oriented (other, cut) as collisionCandidates orients a windowed
    # pair; for pairs along one path, which part is cut and from which end.
    pairs, labels, ordered = [], [], []             # ordered: (p, up, down, cutAtEnd)
    for x, y in structure.pairs.T:
        x, y = int(x), int(y)
        up = down = None
        if structure.before(x, y):
            up, down = x, y
        elif structure.before(y, x):
            up, down = y, x
        if up is not None:
            cutAtEnd = structure.objects[up][0] == 'link' and structure.objects[down][0] != 'link'
            x, y = (down, up) if cutAtEnd else (up, down)     # (other, cut)
            # the links strictly between them along the path (their lengths
            # make up the q-dependent part of the gap)
            nu, nd = structure.objects[up][1], structure.objects[down][1]
            downIsLink = structure.objects[down][0] == 'link'
            between = [i for i in range(nNodes) if tree.Parents[i] != -1
                       and (i == nd or i in structure.ancestors[nd]) and nu in structure.ancestors[i]
                       and not (downIsLink and i == nd)]
            ordered.append((len(pairs), up, down, cutAtEnd, between))
        pairs.append((x, y))
        labels.append(f"{structure.label(x)} vs {structure.label(y)}")

    # The window, from the current link lengths and each configuration's
    # joint part lengths (collisionObjectIntervals, collisionCandidates).
    order, stack = [], [0]
    while stack:
        i = stack.pop()
        order.append(i)
        stack.extend(tree.Children[i])
    partProx, partDist = [], []
    for configuration in configurations:
        moved = copy.deepcopy(tree)
        moved.setConfiguration(list(configuration))
        p_, d_ = _jointPartLengths(moved)
        partProx.append(p_)
        partDist.append(d_)
    edgeJointCount = {node: len(objects[k].samplesPerJoint) for k, (kind, node, _) in enumerate(structure.objects)
                      if kind == 'link'}
    for i in range(nNodes):                         # links of no collision object still have a length
        if tree.Parents[i] != -1 and i not in edgeJointCount:
            edgeJointCount[i] = len(pathTree.edge(nodeName(i)).chain.joints)
    window = tree.PATH_WINDOW_RADII * r
    P, C = len(pairs), len(configurations)

    def windows(m: TreeModel):
        n = m.n_total
        jointLengths, jointGradients, linkLength = {}, {}, np.zeros(nNodes)
        linkGradient = np.zeros((nNodes, n))
        for i, count in edgeJointCount.items():
            sec = m.sections[m.section_into[nodeName(i)]]
            K = np.arange(sec.n_junction_start, sec.n_junction_start + count)
            joints = [sec.chain.joints[k] for k in K]
            jointLengths[i] = [j.length_contribution() for j in joints]
            # d(length of each joint)/dq, as rows over the global q
            G = np.zeros((count, n))
            G[np.arange(count), sec.cols[K]] = [j.length_gradient_contribution() for j in joints]
            jointGradients[i] = G
            linkLength[i] = sum(jointLengths[i])
            linkGradient[i] = G.sum(axis=0)
        lo, hi = np.full((C, P), -np.inf), np.full((C, P), np.inf)
        dlo, dhi = np.zeros((C, P, n)), np.zeros((C, P, n))

        def edgeParameter(node, arc, dArc):
            """u at arc length `arc` along the link into node, and du/dq (from
            d(arc)/dq and the joints' lengths: u = j + (arc - S_j) / len_j)."""
            lengths, G = jointLengths[node], jointGradients[node]
            u = _edgeParameter(lengths, arc)
            j = int(np.floor(u))
            if j >= len(lengths) or lengths[j] <= 0:
                return u, np.zeros(n)
            f = u - j
            dS = G[:j].sum(axis=0) + f * G[j]       # d(arc length at fixed u)/dq
            return u, (dArc - dS) / lengths[j]

        for c in range(C):
            sProx, sSplit, sDist = np.zeros(nNodes), np.zeros(nNodes), np.zeros(nNodes)
            for i in order:
                parent = tree.Parents[i]
                sProx[i] = 0.0 if parent == -1 else sDist[parent] + linkLength[i]
                sSplit[i] = sProx[i] + partProx[c][i]
                sDist[i] = sSplit[i] + partDist[c][i]

            def interval(k):
                kind, node, which = structure.objects[k]
                if kind == 'link':
                    return sDist[tree.Parents[node]], sProx[node]
                if which == 'proximal':
                    return sProx[node], sSplit[node]
                if which == 'distal':
                    return sSplit[node], sDist[node]
                return sProx[node], sDist[node]
            for p, up, down, cutAtEnd, between in ordered:
                gap = interval(down)[0] - interval(up)[1]
                cutLength = window - gap
                if cutLength <= 0:
                    continue
                cut = pairs[p][1]
                a, b = interval(cut)
                L = b - a
                keep = (0.0, L - cutLength) if cutAtEnd else (cutLength, L)
                if keep[1] <= keep[0]:
                    lo[c, p], hi[c, p] = 1.0, 0.0       # entirely in the window: not measured
                    continue
                kind, node, _ = structure.objects[cut]
                dGap = linkGradient[between].sum(axis=0) if between else np.zeros(n)
                dL = linkGradient[node] if kind == 'link' else np.zeros(n)
                # d(keep)/dq: L - cutLength = L - window + gap, or cutLength = window - gap
                dKeep = (np.zeros(n), dL + dGap) if cutAtEnd else (-dGap, dL)
                if kind == 'link':
                    (lo[c, p], dlo[c, p]), (hi[c, p], dhi[c, p]) = (edgeParameter(node, keep[0], dKeep[0]),
                                                                    edgeParameter(node, keep[1], dKeep[1]))
                else:                                   # a joint part: rigid, u = arc / L
                    lo[c, p], hi[c, p] = keep[0] / L, keep[1] / L
                    dlo[c, p], dhi[c, p] = dKeep[0] / L, dKeep[1] / L
        return lo, hi, dlo, dhi

    # A PathTree's root has no incoming edge, so no proximal segments; its
    # proximal half needs them (a fixed transform from its node frame).
    root = tree.Joints[0]
    rootProximal = {nodeName(0): np.linalg.inv(root.ProximalDubinsFrame().A) @ root.DubinsFrame().A}
    clearance = TreeClearance(model, objects, pairs, bodyTransforms(tree, configurations), labels,
                              rootProximal, windows, flatEnds, refine=DEFAULT_REFINE if refine is None else refine,
                              spacing=spacing)
    return clearance, model, pairs


def checkedPairs(tree: KinematicTree, pairs: list) -> list:
    """KinematicTree's own candidate for each pair (x, y) of buildTreeClearance
    in the tree as it is (set its configuration first):
    collisionCandidates' (x, y, tubeX, tubeY, keepArcY), or None where the
    path window leaves the pair out."""
    candidates, _ = tree.collisionCandidates(None, tree.buildCollisionMatrices())
    byPair = {frozenset((x, y)): cand for cand in candidates for x, y in [cand[:2]]}
    return [byPair.get(frozenset(pair)) for pair in pairs]
