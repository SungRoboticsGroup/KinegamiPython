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
from scipy.optimize import nnls
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from spatialmath.base import trinv

from dubins_gd.kinematics import forward_kinematics
from dubins_gd.path_optimizer import TreeModel

from KinematicTree import KinematicTree, JointHalf, isWaypoint, Revolute, Prismatic
from dubinsGradientDescent import nodeName, toPathTree
from flatEndDistance import (SIDE, SURFACE, Piece, Tubes, clipPieces, distance, minimizeOverCenterLines,
                             minimizeOverSurfaces)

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
    Its samples' parameter is the fraction of its length.  capsule: round at
    both ends also with flatEnds (whole joints: tips and end effectors, as
    their sdf in KinematicTree.collision).  roundEnds: which of a joint half's
    ends (start, end) are, those outward at the root and the leaves
    (KinematicTree.isOutward)."""
    vertices: list
    radius: float
    samples: int
    capsule: bool = False
    roundEnds: tuple = (False, False)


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
    distinct: Optional[np.ndarray] = None  # per point: not a repeat of the one before (set by _Prepared)
    monotonic: Optional[bool] = None       # param nondecreasing (set by _Prepared)
    vertices: Optional[np.ndarray] = None  # for a frame object: its vertices (V, 3)
    vertexJacobians: Optional[np.ndarray] = None  # and their dp/dq (V, 3, n)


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
    ends = dict(Kstart=Kstart, Kend=Kend)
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
        return _Samples(vpts[:1], np.zeros(1), lambda idx: vjac[np.zeros(len(idx), dtype=int)],
                        vertices=vpts, vertexJacobians=vjac)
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
    return _Samples(points, fractions, jacAt, vertices=vpts, vertexJacobians=vjac)


@dataclass
class _Pieces:
    """An object's center line as flatEndDistance Pieces of positive length.
    index: per piece, its path joint in the section's chain (edges) or its
    first vertex (frame objects).  params: the samples' parameter of each
    piece's start and end (see EdgeObject, FrameObject).  ends (edges): how
    many joints of the chain come before the disc at each piece's start and
    end; the edge's own ends stay with its start and end frames when a piece
    of no length lies there (as it grows, the tube lengthens from that end)."""
    pieces: list
    index: list
    params: list
    ends: list = field(default_factory=list)

    def moved(self, g: np.ndarray) -> "_Pieces":
        R, t = g[:3, :3], g[:3, 3]
        return _Pieces([Piece(R @ p.origin + t, R @ p.e1, R @ p.e2, p.radius, p.length) for p in self.pieces],
                       self.index, self.params, self.ends)

    def arcLength(self, u: float):
        """The arc length at parameter u, and its derivative d(arc)/du (0 at or
        beyond the ends, and on a stretch of no length)."""
        s = 0.0
        if u <= self.params[0][0]:
            return 0.0, 0.0
        for piece, (a, b) in zip(self.pieces, self.params):
            if u <= a:
                return s, 0.0
            if u < b:
                return s + piece.length * (u - a) / (b - a), piece.length / (b - a)
            s += piece.length
        return s, 0.0


def _edgePieces(obj: EdgeObject, base: _EdgeBase) -> _Pieces:
    """An edge's true arcs and straight, in the current configuration (those
    of positive length: the optimizer's bounds keep every length >= 0)."""
    out = _Pieces([], [], [])
    for local, nSamples in enumerate(obj.samplesPerJoint):
        K = base.Kstart + local
        joint = base.chain.joints[K]
        if nSamples == 0:
            continue
        F = base.fk.T_frames[K] @ joint.offset
        R, o = F[:3, :3], F[:3, 3]
        if joint.joint_type == 'revolute_z':
            post = joint.post[:3, 3]
            radius = float(np.hypot(post[0], post[1]))
            e1 = R[:, :2] @ post[:2] / radius
            piece = Piece(o + post[2] * R[:, 2], e1, np.cross(R[:, 2], e1), radius, radius * joint.q)
        else:
            piece = Piece(o, R[:, 1], R[:, 0], 0.0, joint.q)
        if piece.length > 1e-12:
            out.pieces.append(piece)
            out.index.append(K)
            out.params.append((local, local + 1))
            out.ends.append([K, K + 1])
    if out.ends:
        out.ends[0][0], out.ends[-1][1] = base.Kstart, base.Kend
    return out


def _framePieces(obj: FrameObject, origins: dict, G: dict, vertices: Optional[np.ndarray] = None) -> _Pieces:
    """A frame object's segments in one configuration (vertices: if given,
    its vertices there, as _frameSamples computes them)."""
    if vertices is None:
        vertices = np.array([sum(w * (G[body][:3, :3] @ origins[(node, which)][0] + G[body][:3, 3])
                                 for w, node, which, body in terms) for terms in obj.vertices])
    lengths = _stepLengths(vertices)
    at = np.concatenate([[0], np.cumsum(lengths)]) / max(lengths.sum(), 1e-300)
    out = _Pieces([], [], [])
    for i, L in enumerate(lengths):
        if L > 1e-12:
            t = (vertices[i + 1] - vertices[i]) / L
            b = np.zeros(3)
            b[np.argmin(np.abs(t))] = 1.0
            e1 = np.array([t[1] * b[2] - t[2] * b[1], t[2] * b[0] - t[0] * b[2], t[0] * b[1] - t[1] * b[0]])
            out.pieces.append(Piece(vertices[i], e1 / np.sqrt(e1.dot(e1)), t, 0.0, float(L)))
            out.index.append(i)
            out.params.append((at[i], at[i + 1]))
    return out


def _stepLengths(points: np.ndarray) -> np.ndarray:
    """|points[i + 1] - points[i]| (as np.linalg.norm(np.diff(points, axis=0), axis=1))."""
    delta = points[1:] - points[:-1]
    return np.sqrt(np.add.reduce(delta * delta, axis=1))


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
        P = samples.points
        corrections = {}                                # point index -> extra dp/dq (3, n)
        self._length = None
        if window is None or V == 0:
            i0 = np.arange(V)
            i1, w = i0, np.zeros(V)
            points = P                                  # (1 - 0) p + 0 p is p
            step = _stepLengths(P)
            distinct = np.concatenate([[True], step > 1e-12]) if V else np.zeros(0, dtype=bool)
            samples.distinct = distinct                 # for the windowed views of these samples
            if distinct.all():
                self._length = float(step.sum())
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
                return j, j + 1, (u - param[j]) / span, (P[j + 1] - P[j]) / span
            if samples.monotonic is None:
                samples.monotonic = bool(np.all(param[1:] >= param[:-1]))
            if samples.monotonic:                       # the samples inside are a stretch a, ..., b - 1
                a = int(np.searchsorted(param, lo, side='right'))
                b = max(a, int(np.searchsorted(param, hi, side='left')))
                inside = np.arange(a, b)
            else:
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
            # the cut ends interpolated, the samples between as they are
            ends = (1 - w[[0, -1]])[:, None] * P[i0[[0, -1]]] + w[[0, -1]][:, None] * P[i1[[0, -1]]]
            points = np.concatenate([ends[:1], P[a:b] if samples.monotonic else P[inside], ends[1:]])
            if samples.monotonic and samples.distinct is not None and len(inside):
                # inside, a sample repeats the one before it as in the full view
                distinct = np.concatenate([[True], _stepLengths(points[:2]) > 1e-12, samples.distinct[a + 1:b],
                                           _stepLengths(points[-2:]) > 1e-12])
            else:
                distinct = np.concatenate([[True], _stepLengths(points) > 1e-12])
        if not distinct.all():
            if corrections:                             # a removed repeat's correction goes to the point it repeats
                kept = np.cumsum(distinct) - 1
                corrections = {int(kept[k]): v for k, v in corrections.items()}
            i0, i1, w, points = i0[distinct], i1[distinct], w[distinct], points[distinct]
        self.samples = samples
        self.i0, self.i1, self.w = i0, i1, w            # into samples.points
        self.corrections = corrections
        self.points = points
        self._box = None
        self._tree = None
        self._straight = None

    @property
    def length(self):
        """The polyline's length (computed on first use)."""
        if self._length is None:
            self._length = float(_stepLengths(self.points).sum())
        return self._length

    @property
    def lo(self):
        """The bounding box's lower corner (computed on first use)."""
        if self._box is None:
            self._box = ((self.points.min(axis=0), self.points.max(axis=0)) if len(self.points)
                         else (np.full(3, np.inf), np.full(3, -np.inf)))
        return self._box[0]

    @property
    def hi(self):
        self.lo
        return self._box[1]

    @property
    def straight(self):
        """Whether the points lie on one line, in order (computed on first use)."""
        if self._straight is None:
            along = self.points - self.points[0]
            end = along[-1]
            total = np.sqrt(end @ end)
            if total == 0:
                self._straight = False
            else:
                t = along @ (end / total)
                self._straight = bool(np.abs(along - t[:, None] * (end / total)).max() < 1e-9 * max(1.0, total)
                                      and np.all(t[1:] >= t[:-1]))
        return self._straight

    @property
    def tree(self):
        if self._tree is None:
            # sliding-midpoint splits, uncompacted nodes, larger leaves: for
            # these polylines about half the time (build and queries) of the
            # defaults, with the same nearest neighbours
            self._tree = cKDTree(self.points, leafsize=32, balanced_tree=False, compact_nodes=False)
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


def contactSamples(A: _Prepared, B: _Prepared, upper: float, stride: int = 4) -> list:
    """Sample pairs (i, j) of A and B at most `upper` apart that are local
    minima of the distance over both sample indices (no closer pair among the
    8 around (i, j)), the closest pair of all first.  Several may belong to
    one contact, so refine them before telling contacts apart
    (_separateSpots).  Looking along one part alone would not do: where B
    passes the same point of A twice, only the nearer pass is a minimum over
    B there.

    Two straight parts have only one (their distance is convex).  With one
    straight part, every one is a minimum along the other part of its samples'
    distance to the straight one.  Otherwise they are found by going down over all samples from two sets of starts:
    the minima, along the part with fewer samples, of each sample's distance
    to the other part (exact, but it cannot show a pass behind a nearer one),
    and the minima among every stride-th sample of both.  stride=1 finds
    every one; a larger stride can miss one that is both behind a nearer pass
    and in a shallow or narrow basin."""
    if len(A.points) < 2 or len(B.points) < 2:
        return []
    flip = len(A.points) > len(B.points)
    X, large = (B.points, A) if flip else (A.points, B)
    Y = large.points
    d, nearest = large.tree.query(X, distance_upper_bound=upper)
    closest = int(np.argmin(d))
    if not np.isfinite(d[closest]):
        return []

    def minima(d):                                      # indices of d's local minima (within upper)
        padded = np.concatenate([[np.inf], d, [np.inf]])
        return np.nonzero(np.isfinite(d) & (d <= padded[:-2]) & (d <= padded[2:]))[0]
    straightX, straightY = (B.straight, A.straight) if flip else (A.straight, B.straight)
    i, j = np.array([closest]), nearest[[closest]]
    if stride > 1 and straightX and straightY:
        pass
    elif stride > 1 and straightX:                      # along Y, the curved part
        d, nearest = (B if flip else A).tree.query(Y, distance_upper_bound=upper)
        more = minima(d)
        i, j = np.append(i, nearest[more]), np.append(j, more)
    else:
        more = minima(d)
        i, j = np.append(i, more), np.append(j, nearest[more])
        if stride == 1 or not straightY:
            more = _gridMinima(X, Y, np.isfinite(d), upper, stride)
            i, j = np.append(i, more[0]), np.append(j, more[1])

    # down to a local minimum over all samples
    value = np.linalg.norm(X[i] - Y[j], axis=1)
    moving = np.arange(1, len(i))
    while len(moving):
        ii = np.clip(i[moving, None] + _AROUND[:, 0], 0, len(X) - 1)
        jj = np.clip(j[moving, None] + _AROUND[:, 1], 0, len(Y) - 1)
        around = np.linalg.norm(X[ii] - Y[jj], axis=2)
        best = np.argmin(around, axis=1)
        row = np.arange(len(moving))
        lower = around[row, best] < value[moving]
        moving, row, best = moving[lower], row[lower], best[lower]
        i[moving], j[moving], value[moving] = ii[row, best], jj[row, best], around[row, best]
    pairs = dict.fromkeys((int(a), int(b)) for a, b, v in zip(i, j, value) if v <= upper)
    return [(b, a) for a, b in pairs] if flip else list(pairs)


def _gridMinima(X: np.ndarray, Y: np.ndarray, near: np.ndarray, upper: float, stride: int) -> tuple:
    """Indices (i, j) of the local minima of the distance among every
    stride-th sample (and the last) of X and Y; near: which samples of X are
    within `upper` of Y."""
    coarseX, coarseY = (np.append(np.arange(0, len(Z) - 1, stride), len(Z) - 1) for Z in (X, Y))
    keep = np.zeros(len(coarseX), dtype=bool)
    cell = np.nonzero(near)[0] // stride
    keep[cell] = keep[np.minimum(cell + 1, len(keep) - 1)] = True
    I = np.nonzero(keep)[0]
    lo, hi = X[coarseX[I]].min(axis=0) - upper, X[coarseX[I]].max(axis=0) + upper
    J = np.nonzero(np.all((Y[coarseY] >= lo) & (Y[coarseY] <= hi), axis=1))[0]
    if not len(J):
        return np.empty(0, dtype=int), np.empty(0, dtype=int)
    # their distances, with a border (and a gap wherever indices are skipped) of inf
    row, col = (np.arange(len(k)) + 1 + np.concatenate([[0], np.cumsum(np.diff(k) > 1)]) for k in (I, J))
    D = np.full((row[-1] + 2, col[-1] + 2), np.inf)
    D[np.ix_(row, col)] = cdist(X[coarseX[I]], Y[coarseY[J]])
    step = _stepLengths(X).max() + _stepLengths(Y).max()
    inner = D[1:-1, 1:-1]
    lowest = inner <= upper + stride * step / 2         # (a pair between them can be closer)
    for da, db in _AROUND:
        lowest &= inner <= D[1 + da:D.shape[0] - 1 + da, 1 + db:D.shape[1] - 1 + db]
    a, b = np.nonzero(lowest)
    return coarseX[I[np.searchsorted(row, a + 1)]], coarseY[J[np.searchsorted(col, b + 1)]]


_AROUND = np.array([(0, 1), (0, -1), (1, 0), (-1, 0), (1, 1), (1, -1), (-1, 1), (-1, -1)])


def _separateSpots(value: np.ndarray, pa: np.ndarray, pb: np.ndarray, apart: float) -> list:
    """Indices of the separate contact spots among a pair's refined ones,
    lowest first: each more than `apart` from every lower one kept, on at
    least one of the two parts."""
    kept = []
    for k in np.argsort(value, kind='stable'):
        if all(np.linalg.norm(pa[k] - pa[m]) > apart or np.linalg.norm(pb[k] - pb[m]) > apart for m in kept):
            kept.append(int(k))
    return kept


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
    cutoff, have clearance inf, zero gradient and NaN points.

    spots: with evaluate(spots=...), the pairs' other contact spots (else
    None)."""
    clearance: np.ndarray
    gradient: np.ndarray
    pointsA: np.ndarray
    pointsB: np.ndarray
    spots: Optional["ContactSpots"] = None


@dataclass
class ContactSpots:
    """Contact spots beyond each pair's lowest one (which ClearanceResult's
    arrays hold), one per row: its configuration and pair, clearance (S,),
    gradient (S, n) and closest points (S, 3).  Never below the pair's own
    clearance."""
    configuration: np.ndarray
    pair: np.ndarray
    clearance: np.ndarray
    gradient: np.ndarray
    pointsA: np.ndarray
    pointsB: np.ndarray

    @classmethod
    def none(cls, n: int) -> "ContactSpots":
        return cls(np.empty(0, dtype=int), np.empty(0, dtype=int), np.empty(0), np.empty((0, n)),
                   np.empty((0, 3)), np.empty((0, 3)))


class RiskySet:
    """The (configuration, pair)s of a TreeClearance that could be colliding,
    kept from one evaluation to the next (evaluate(risky=...)): only these
    are measured.  Every evaluation tests every pair's bounding boxes (of the
    center lines, the part a window leaves): a pair enters when they are at
    most the sum of the radii apart (plus ENTER_RADII, more than the boxes,
    of samples, can fall short of the true arcs), without which its tubes
    cannot overlap, and leaves once they are LEAVE_RADII radii farther apart
    than that, so that it does not flicker.  So every pair outside the set is
    collision-free at every state evaluated, whatever was evaluated before;
    the history only decides which of the pairs in between are measured.

    getState / setState: the set, for a checkpoint.  evaluate updates it at
    every state it is given, an optimizer's rejected trial steps included."""
    ENTER_RADII = 1e-2
    LEAVE_RADII = 0.5

    def __init__(self, r: float, shape: tuple):
        self.r = r
        self.members = np.zeros(shape, dtype=bool)

    def update(self, c: int, excess: np.ndarray) -> np.ndarray:
        """The set's pairs in configuration c, given how much farther apart
        than the sum of its radii each pair's boxes are (inf: not measured)."""
        now = (excess <= self.ENTER_RADII * self.r) | (self.members[c] & (excess <= self.LEAVE_RADII * self.r))
        self.members[c] = now
        return now

    def getState(self) -> np.ndarray:
        return self.members.copy()

    def setState(self, members: np.ndarray) -> None:
        self.members = np.array(members, dtype=bool)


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
    pair without a window, max(d1, d2), d1 the smallest signed distance from a
    point of a's center line to b's flat-ended solid, less a's radius (a round,
    b flat), d2 the other way round; for a windowed pair, d2 alone (the cut
    part b stays round).  Each is at least the round clearance, and for
    separated parts at most the true distance between the flat-ended solids.
    These values are closed-form distances to the true arcs, straights and end
    discs, minimized over the whole center line (flatEndDistance), so they add
    no sampling error to the round clearance's; where they equal the round
    clearance (the closest points on the sides), that is used as it is.
    Inside a solid the distance is minus the depth to its nearest surface, an
    end disc included, so the value stays continuous as a center line passes
    through an end.
    Whole joints (tips, end effectors) are capsules, here as in
    KinematicTree.collision, and the outward ends of the tree (the root's
    proximal end, a leaf's distal end) are round (FrameObject.roundEnds).
    KinematicTree.collision also lets two parts touch end to end (closest
    points within r of an end of each) unless their end discs cross or a cross
    section of one reaches the other; that yes/no exemption (never for what an outward end's ball reaches) is not modelled
    (conservative).  Pairs farther apart than FLAT_REACH_RADII radii (round)
    keep the round clearance, a lower bound (an optimizer only needs the pairs
    near contact).

    trueDistance (with flatEnds): the true distance between the flat-ended
    solids, which replaces that exemption by a value: where max(d1, d2) (call
    it m) is less, because ends are involved, the smallest signed distance
    from the side surface (rims included) of either part, and the centers of
    its end discs, to the other
    (flatEndDistance.minimizeOverSurfaces; D).  Always D >= m, with equality
    where the contact m measures is between points of both solids, which is
    checked first and is all that most pairs need.  When the parts overlap, D
    is minus the depth of the deepest surface point: negative exactly when
    they overlap, and continuous.  It cannot go below -r, where it would give
    no direction to separate the parts, so between m = -r (parts exactly end
    to end, D = 0) and TRUE_DEPTH_RADII it is blended back to m; and to save
    the search away from contact, likewise between the TRUE_REACH_RADII, where
    m is a positive lower bound.  A cut end of a windowed pair stays round;
    pairs with a capsule keep m (which is exact when they are apart)."""

    MIN_LENGTH = 1e-5
    FLAT_REACH_RADII = 2.0      # flatEnds: pairs farther apart than this (round, in radii) stay round
    TRUE_REACH_RADII = (0.1, 0.8)       # trueDistance: D up to the first (m, in radii), m from the second
    TRUE_DEPTH_RADII = (-1.0, -1.5)
    SPOT_APART_RADII = 0.5              # contact spots of a pair closer than this on both parts count as one
    TRUE_TOL_RADII = 5e-4               # m counts as the true distance if D is at most this much above it

    def __init__(self, model: TreeModel, objects: list, pairs: list, bodyTransforms: list,
                 pairLabels: Optional[list] = None, proximal: Optional[dict] = None,
                 windows=None, flatEnds: bool = False, spacing: Optional[float] = None,
                 trueDistance: bool = False):
        if trueDistance and not flatEnds:
            raise ValueError("trueDistance needs flatEnds")
        self.flatEnds = flatEnds
        self.trueDistance = trueDistance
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
        any configuration at q (default: the model's current state), with the
        sample counts evaluate uses there (for clearanceErrorBudget)."""
        if q is not None:
            self.model.set_q(q)
        self._resampleStraights(self.model)             # as evaluate would at q
        largest = 0.0
        for objs in self.samplePoints(None, byObject=True, built=False):
            for points in objs:
                if len(points) > 1:
                    largest = max(largest, float(np.linalg.norm(np.diff(points, axis=0), axis=1).max()))
        return largest

    def _flatAt(self) -> np.ndarray:
        """(objects, 2): whether each object's start and end are flat (with flatEnds)."""
        return np.array([[not (getattr(obj, 'capsule', False) or round_) for round_ in getattr(obj, 'roundEnds', (False, False))]
                         for obj in self.objects], dtype=bool).reshape(-1, 2)

    def _flatValues(self, n, views, viewC, viewK, frames, edgeBase, origins, windowed, window, radius, rows, closest,
                    round_, frameSamples=None):
        """Phase 2b of evaluate: the pairs whose flat-ended clearance exceeds
        the round one, as (rows f, clearance, points on a and b, gradient,
        whether the point on a is the center-line one).

        A one-sided value (a center line against the other part's flat-ended
        solid) equals the round clearance unless the round closest point on the
        flat part is at a flat physical end with the other point beyond its plane,
        or the other center line enters the solid, so only those are computed,
        all at once (flatEndDistance), over the whole of both parts."""
        fc, fp, fva, fvb, ka, kb = rows
        ia, ib, s, t, pa, pb = closest
        winLo, winHi, dLo, dHi = window
        count = np.array([len(v.points) for v in views])
        nothing = np.empty(0, dtype=int), np.empty(0), np.empty((0, 3)), np.empty((0, 3)), np.empty((0, n)), np.empty(0, dtype=bool)
        near = round_ <= self.FLAT_REACH_RADII * np.maximum(radius[ka], radius[kb])
        d = np.linalg.norm(pa - pb, axis=1)

        flatAt = self._flatAt()

        def differs(v, seg, u, k):
            atEnd = ((seg == 0) & (u <= 1e-9) & flatAt[k, 0]) | ((seg == count[v] - 2) & (u >= 1 - 1e-9) & flatAt[k, 1])
            return near & (atEnd | (d <= radius[k] * (1 + 1e-3)))
        # (flat part b, round a: only without a window), (flat part a, round b);
        # against a capsule the one-sided value is the round clearance
        flatEnded = np.array([not getattr(obj, 'capsule', False) for obj in self.objects])
        bFlat = np.nonzero(differs(fvb, ib, t, kb) & ~windowed[fc, fp] & flatEnded[kb])[0]
        aFlat = np.nonzero(differs(fva, ia, s, ka) & flatEnded[ka])[0]
        f = np.concatenate([bFlat, aFlat])
        if not len(f):
            return nothing
        flatIsB = np.arange(len(f)) < len(bFlat)
        kFlat, kRound = np.where(flatIsB, kb[f], ka[f]), np.where(flatIsB, ka[f], kb[f])
        c = fc[f]

        # every (object, configuration) needed, as a tube of true pieces
        K = len(self.objects)
        keys, inverse = np.unique(np.concatenate([kRound + K * c, kFlat + K * c]), return_inverse=True)
        tx, ty = inverse[:len(f)], inverse[len(f):]
        configured = self._configuredPieces(keys, edgeBase, origins, frameSamples)
        tubes = Tubes([shape.pieces for shape in configured], radius[keys % K],
                      [getattr(self.objects[k], 'roundEnds', (False, False)) for k in keys % K])
        total = tubes.S[np.arange(len(keys)), -1]
        lo, hi = np.zeros(len(f)), total[tx].copy()
        dArc = {}                                       # (row, end) -> d(cut point)/dq along the tangent
        for i in np.nonzero(~flatIsB & windowed[c, fp[f]])[0]:
            for end, (arc, moves) in self._cuts(configured[tx[i]], c[i], fp[f[i]], window).items():
                (lo if end == 0 else hi)[i] = arc
                if moves is not None:
                    dArc[(i, end)] = moves
        spacing = self.spacing if self.spacing is not None else radius.min() / 20
        value, where = minimizeOverCenterLines(tubes, tx, ty, lo, np.maximum(lo, hi), spacing)
        value = value - radius[kRound]

        # the larger one-sided value of each pair, where above the round clearance
        order = np.lexsort((value, f))
        lastOf = np.append(f[order][1:] != f[order][:-1], True)
        win = order[lastOf]
        win = win[np.isfinite(value[win]) & (value[win] > round_[f[win]])]
        if not len(win):
            return nothing
        X, tangent, pieceX, fracX = tubes.at(tx[win], where[win])
        closest_ = distance(tubes, ty[win], X)

        # derivatives: of x on its center line, and of the flat solid's point z
        jobs = [(int(kRound[i]), int(c[i]), configured[tx[i]], SIDE, int(pieceX[j]), float(fracX[j]), X[j])
                for j, i in enumerate(win)]
        jobs += [(int(kFlat[i]), int(c[i]), configured[ty[i]], int(closest_.kind[j]), int(closest_.piece[j]),
                  float(closest_.fraction[j]), closest_.z[j]) for j, i in enumerate(win)]
        J = self._materialJacobians(jobs, n, frames, edgeBase, origins, frameSamples)
        Jx, Jz = J[:len(win)], J[len(win):]
        for j, i in enumerate(win):                     # a cut end moves along the center line with q
            for end, cut in enumerate((lo[i], hi[i])):
                if (i, end) in dArc and where[i] == cut:
                    Jx[j] += np.outer(tangent[j], dArc[(i, end)])
        gradient = np.einsum('ji,jin->jn', closest_.normal, Jx - Jz)
        onB = flatIsB[win][:, None]
        return f[win], value[win], np.where(onB, X, closest_.z), np.where(onB, closest_.z, X), gradient, flatIsB[win]

    def _configuredPieces(self, keys, edgeBase, origins, frameSamples=None) -> list:
        """The _Pieces of objects in configurations: keys are object +
        (number of objects) * configuration.  frameSamples: optional, (object,
        configuration) -> the frame object's _Samples (for its vertices)."""
        K, shapes, out = len(self.objects), {}, []
        for key in keys:
            k, c = int(key % K), int(key // K)
            if isinstance(self.objects[k], EdgeObject):
                if k not in shapes:                      # in the current configuration, once
                    shapes[k] = _edgePieces(self.objects[k], edgeBase[k])
                out.append(shapes[k].moved(self.bodyTransforms[c][self.objects[k].body]))
            else:
                samples = frameSamples.get((k, c)) if frameSamples else None
                out.append(_framePieces(self.objects[k], origins, self.bodyTransforms[c],
                                        None if samples is None else samples.vertices))
        return out

    @staticmethod
    def _cuts(shape: _Pieces, c, p, window) -> dict:
        """Where the window of pair p in configuration c cuts its object:
        end (0, 1) -> (arc length, its derivative over q or None)."""
        winLo, winHi, dLo, dHi = window
        out = {}
        for end, (w, dw) in enumerate(((winLo, dLo), (winHi, dHi))):
            arc, rate = shape.arcLength(w[c, p])
            if rate > 0:
                out[end] = arc, None if dw is None else rate * dw[c, p]
        return out

    def _trueValues(self, n, frames, edgeBase, origins, windowed, window, radius, rows, m, dm, points, centerIsB,
                    frameSamples=None):
        """Phase 4 of evaluate (trueDistance): the pairs whose value changes,
        as (rows f, clearance, points on a and b, gradient).  m, dm: the
        clearances so far and their gradients; points: their closest points on
        a and b, the one on b's center line where centerIsB, otherwise the one
        on a's."""
        fc, fp, ka, kb = rows
        nothing = np.empty(0, dtype=int), np.empty(0), np.empty((0, 3)), np.empty((0, 3)), np.empty((0, n))
        rMin = np.minimum(radius[ka], radius[kb])
        capsule = np.array([getattr(obj, 'capsule', False) for obj in self.objects])
        f = np.nonzero((m < self.TRUE_REACH_RADII[1] * rMin) & (m > self.TRUE_DEPTH_RADII[1] * rMin)
                       & ~capsule[ka] & ~capsule[kb])[0]
        if not len(f):
            return nothing
        c, p, r = fc[f], fp[f], rMin[f]
        K, F = len(self.objects), len(f)
        # every object needed, whole, then the cut ones (b's kept stretch, round where cut)
        keys, inverse = np.unique(np.concatenate([ka[f] + K * c, kb[f] + K * c]), return_inverse=True)
        shapes = self._configuredPieces(keys, edgeBase, origins, frameSamples)
        chains, radii, roundEnds = [shape.pieces for shape in shapes], list(radius[keys % K]), [getattr(self.objects[k], 'roundEnds', (False, False)) for k in keys % K]
        shapeOf = list(range(len(keys)))
        source = [(range(len(chain)), [0.0] * len(chain)) for chain in chains]   # per piece: its whole piece, and start
        ta, tb = inverse[:F].copy(), inverse[F:].copy()
        cuts = {}
        for i in np.nonzero(windowed[c, p])[0]:
            whole = tb[i]
            cuts[i] = self._cuts(shapes[whole], c[i], p[i], window)
            length = sum(piece.length for piece in chains[whole])
            chain, index, start = clipPieces(chains[whole], *(cuts[i][e][0] if e in cuts[i] else e * length for e in (0, 1)))
            tb[i] = len(chains)
            if not chain:                               # nothing left: keep m
                tb[i] = whole
                r[i] = -1.0
                continue
            chains.append(chain)
            source.append((index, start))
            shapeOf.append(whole)
            radii.append(radii[whole])
            roundEnds.append(tuple(e in cuts[i] or roundEnds[whole][e] for e in (0, 1)))
        tubes = Tubes(chains, radii, roundEnds)

        # m is the true distance if the contact it measures, the center-line
        # point moved r towards the other part, is a point of its own part (D
        # exceeds m by at most the sum of what these two distances exceed)
        onB = centerIsB[f]
        tx, ty = np.where(onB, tb, ta), np.where(onB, ta, tb)
        center = np.where(onB[:, None], points[1][f], points[0][f])
        X = center - tubes.r[tx][:, None] * distance(tubes, ty, center).normal
        excess = np.maximum(distance(tubes, tx, X, False), 0) + distance(tubes, ty, X, False) - m[f]
        search = np.nonzero((excess > self.TRUE_TOL_RADII * r) & (r > 0))[0]
        self.lastSearched = len(search)
        if not len(search):
            return nothing
        found = minimizeOverSurfaces(tubes, ta[search], tb[search])
        higher = found.value > m[f[search]]
        search = search[higher]
        if not len(search):
            return nothing
        D, side, piece, along, X, ball = (x[higher] for x in (found.value, found.side, found.piece, found.along,
                                                              found.point, found.ball))
        tx, ty = np.where(side == 1, tb[search], ta[search]), np.where(side == 1, ta[search], tb[search])
        closest = distance(tubes, ty, X)

        def job(t, i, kind, piece_, fraction, point):   # on the whole object (see _materialJacobians)
            index, start = source[t]
            whole = shapes[shapeOf[t]]
            k = index[piece_]
            fraction = (start[piece_] + fraction * tubes.L[t, piece_]) / whole.pieces[k].length
            # (exactly 0 or 1 at its ends, which decides what the point is rigid with)
            fraction = 0.0 if fraction < 1e-12 else 1.0 if fraction > 1 - 1e-12 else float(fraction)
            return int(keys[shapeOf[t]] % K), int(c[i]), whole, kind, int(k), fraction, point
        jobs = [job(tx[j], i, SIDE if ball[j] else SURFACE, piece[j], along[j] / tubes.L[tx[j], piece[j]], X[j])
                for j, i in enumerate(search)]
        S = len(search)
        features = self._nearestSurfaces(tubes, tx, ty, X, D, piece, along, closest, ball,
                                         np.where(D < -0.1 * r[search], 1e-4, 1e-5) * r[search])
        jobs += [job(ty[j], search[j], int(z.kind[j]), z.piece[j], z.fraction[j], z.z[j]) for j, z, _ in features]
        J = self._materialJacobians(jobs, n, frames, edgeBase, origins, frameSamples)
        Jx = J[:S]
        for j, i in enumerate(search):                  # the ball on a cut end moves with the cut
            if ball[j]:
                end = int(along[j] > 0)
                moves = cuts[i][end][1] if end in cuts.get(i, {}) else None     # (or an outward end)
                if moves is not None:
                    outward = tubes.discN[tx[j], piece[j], end]
                    Jx[j] += np.outer(outward if end else -outward, moves)
        dD = np.zeros((S, n))
        for (j, z, weight), Jz in zip(features, J[S:]):
            dD[j] += weight * (z.normal[j] @ (Jx[j] - Jz))
        # on the other's center line D is at its lowest, whichever way the parts move
        dD[(D <= -tubes.r[ty] * (1 - 1e-4)) & ~ball] = 0.0

        # between the limits: D; beyond them back to m
        rows_, r = f[search], r[search]
        m_, dm_ = m[rows_], dm[rows_]
        w, dw = self.trueShare(m_, r)
        value = m_ + w * (D - m_)
        gradient = (1 - w)[:, None] * dm_ + w[:, None] * dD + (dw * (D - m_))[:, None] * dm_
        xOnB = (side == 1)[:, None]
        return rows_, value, np.where(xOnB, closest.z, X), np.where(xOnB, X, closest.z), gradient

    @classmethod
    def trueShare(cls, m, r):
        """trueDistance's value is m + w (D - m): w and dw/dm.  1 where D
        counts in full, 0 where m does (TRUE_REACH_RADII, TRUE_DEPTH_RADII)."""
        def ramp(x, whole, none):                       # 1 at `whole`, 0 at `none`, smooth
            u = np.clip((x - none) / (whole - none), 0, 1)
            return u * u * (3 - 2 * u), 6 * u * (1 - u) / (whole - none)
        (w, dw), (w2, dw2) = ramp(m / r, *cls.TRUE_REACH_RADII), ramp(m / r, *cls.TRUE_DEPTH_RADII)
        return w * w2, (dw * w2 + w * dw2) / r

    @staticmethod
    def _nearestSurfaces(tubes, tx, ty, X, D, piece, along, closest, ball, tolerance) -> list:
        """For each deepest surface point X[j] of tube tx[j] in tube ty[j]: the
        surfaces of ty it is nearest to, as (j, Closest, weight).  Usually one
        (closest), weight 1.  When parts overlap, X can be equally deep below
        several (the side and an end disc where two rims cross, both end discs
        midway between them); being the deepest point, it then has no direction
        along its own surface that leads away from all, so the derivative of D
        is their mean, weighted so that it vanishes along that surface."""
        inside = np.nonzero((D < 0) & ~ball)[0]
        each = [distance(tubes, ty, X, depthTo=which) for which in ('side', 'start', 'end')] if len(inside) else []
        total = tubes.S[tx, -1]
        s = tubes.S[tx, piece] + along
        onRim = (s <= 1e-7 * total) | (s >= total * (1 - 1e-7))
        center, tangent, _, _ = tubes.at(tx, s)
        out = []
        for j in range(len(X)):
            active = [z for z in each if abs(z.distance[j] - D[j]) < tolerance[j]] if D[j] < 0 and not ball[j] else []
            if len(active) < 2:
                out.append((j, closest, 1.0))
                continue
            along_ = [np.cross(tangent[j], X[j] - center[j]) / tubes.r[tx[j]]]
            if not onRim[j]:
                along_.append(tangent[j])
            slopes = np.array([[direction @ z.normal[j] for z in active] for direction in along_])
            weights, _ = nnls(np.vstack([slopes, 1e3 * np.ones(len(active))]), np.append(np.zeros(len(slopes)), 1e3))
            out += [(j, z, w / weights.sum()) for z, w in zip(active, weights) if w > 0]
        return out

    def _materialJacobians(self, jobs, n, frames, edgeBase, origins, frameSamples=None):
        """dp/dq (len(jobs), 3, n) of points of tubes of pieces.  Each job is
        (object, configuration, its _Pieces, kind, piece, fraction, point): on
        a center line (SIDE) the point at a fixed fraction of its piece, on
        the side itself (SURFACE) a point rigid with the cross section there;
        on a disc or a bend's ball, a point rigid with that end of the piece.
        frameSamples: optional, (object, configuration) -> the frame object's
        _Samples, whose vertex Jacobians are then reused.  The points rigid
        with a node frame are grouped by frame (one spatialPointJacobian call
        each); each term is still added in order, so the sums are unchanged."""
        out = np.zeros((len(jobs), 3, n))
        groups = {}
        terms = []                                      # (row, scale, rotation, frame key, world point)
        for row, (k, c, shape, kind, piece, fraction, point) in enumerate(jobs):
            obj, G = self.objects[k], self.bodyTransforms[c]
            if isinstance(obj, EdgeObject):
                g = G[obj.body]
                joint = shape.index[piece]              # in the section's chain
                # (the edge's own end points are rigid with its end frames too)
                atEdgeEnd = (piece == 0 and fraction <= 0) or (piece == len(shape.index) - 1 and fraction >= 1)
                rigid = kind not in (SIDE, SURFACE) or atEdgeEnd
                after = shape.ends[piece][int(fraction > 0.5)] if rigid else joint
                groups.setdefault((k, after, rigid), []).append((row, g[:3, :3], g[:3, :3].T @ (point - g[:3, 3]), fraction))
            elif kind == SIDE:
                samples = frameSamples.get((k, c)) if frameSamples else None
                i = shape.index[piece]
                if samples is not None:                 # as _vertexJacobian computes them
                    a, b = samples.vertexJacobians[i], samples.vertexJacobians[i + 1]
                else:
                    a, b = (self._vertexJacobian(obj.vertices[i + e], G, origins, n) for e in (0, 1))
                out[row] = (1 - fraction) * a + fraction * b
            else:
                ends = ((0, 1 - fraction), (1, fraction)) if kind == SURFACE else ((int(fraction > 0.5), 1.0),)
                for end, share in ends:
                    for weight, node, which, body in obj.vertices[shape.index[piece] + end] if share else ():
                        g, attached = G[body], frames[node][which]
                        world = g[:3, :3].T @ (point - g[:3, 3])
                        local = np.atleast_2d(attached.T[:3, :3].T @ (world - attached.T[:3, 3]))
                        # (as _Attached.pointsAndJacobian maps it back)
                        terms.append((row, share * weight, g[:3, :3], (node, which),
                                      (local @ attached.T[:3, :3].T + attached.T[:3, 3])[0]))
        if terms:
            byFrame = {}
            for t, term in enumerate(terms):
                byFrame.setdefault(term[3], []).append(t)
            Jt = np.zeros((len(terms), 3, n))
            for (node, which), members in byFrame.items():
                attached = frames[node][which]
                if attached.chain is not None and attached.nJoints:
                    world = np.array([terms[t][4] for t in members])
                    Jt[np.ix_(members, range(3), attached.cols)] = spatialPointJacobian(
                        attached.chain, attached.fk, attached.nJoints, world)
            for t, (row, scale, R, _, _) in enumerate(terms):
                out[row] += scale * (R @ Jt[t])
        for (k, joint, rigid), members in groups.items():
            base = edgeBase[k]
            row, R, points, fraction = (np.array(col) for col in zip(*members))
            J = np.zeros((len(row), 3, n))
            if joint:
                J[:, :, base.cols[:joint]] = spatialPointJacobian(base.chain, base.fk, joint, points)
            if not rigid:                               # its own path joint moves it by its fraction
                F = base.fk.T_frames[joint] @ base.chain.joints[joint].offset
                own = (np.cross(F[:3, 2], points - F[:3, 3]) if base.chain.joints[joint].joint_type == 'revolute_z'
                       else np.broadcast_to(F[:3, 0], points.shape))
                J[:, :, base.cols[joint]] = own * fraction[:, None]
            out[row] = np.einsum('mij,mjn->min', R, J)
        return out

    @staticmethod
    def _vertexJacobian(terms, G, origins, n):
        J = np.zeros((3, n))
        for weight, node, which, body in terms:
            J += weight * (G[body][:3, :3] @ origins[(node, which)][1])
        return J

    def evaluate(self, q: Optional[np.ndarray] = None, cutoff: Optional[float] = None,
                 neighbors: int = 2, risky: Optional[RiskySet] = None,
                 spots: Optional[float] = None) -> ClearanceResult:
        """The clearances at q (default: the model's current state; given q is
        set on the model).  cutoff: if given, pairs whose clearance is more
        than this are not measured (left at inf): those whose bounding boxes
        are that far apart, or that have no samples that close (so a pair
        within about half a sample spacing of the cutoff may be left out).
        An optimizer only needs the pairs near contact.  Pairs whose window
        leaves nothing are not measured either.  risky: if given, it is
        updated and only its pairs are measured (those within the cutoff);
        their values are the same as without it.

        spots: if given, look for every place where a pair comes that close
        (clearance at most spots), not only the closest: each separate local
        minimum of the distance between the center lines is refined, the
        lowest is the pair's clearance, and the others are result.spots.
        Without it the closest *samples* are chosen before refining, so where
        two spots are about equally close the value can be the higher one's
        (by about the sampling error, spacing^2 / (8 r)), and an optimizer
        learns of the second only once it is the closer one.  Spots within
        SPOT_APART_RADII of a lower one (on both parts) are left out: center
        lines bend with radius r or more, so their directions hardly differ.
        So is, with flatEnds, one at a flat end or inside a part, whose round
        distance is not the flat-ended clearance; the pair's own clearance
        still covers it.

        In three phases (a fourth with trueDistance: _trueValues, the search over
        the surfaces of the pairs near contact): the closest samples of each pair (k-d trees, one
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
        frameSamples = {}                               # (object, configuration) -> a frame object's _Samples
        found = []                                      # (c, p, view a, view b, i, j)
        for c, G in enumerate(self.bodyTransforms):
            full = []
            first = len(views)                          # this configuration's views are first, first + 1, ...
            for k, obj in enumerate(self.objects):
                if isinstance(obj, EdgeObject):
                    samples = _edgeInConfiguration(edgeBase[k], G[obj.body], n)
                else:
                    samples = frameSamples[(k, c)] = _frameSamples(obj, origins, G, n)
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
            if cutoff is not None or risky is not None:     # bounding boxes, for all pairs at once
                lo = np.array([views[v].lo for v in range(first, len(views))])
                hi = np.array([views[v].hi for v in range(first, len(views))])
                a_, b_ = va - first, vb - first
                gap = np.linalg.norm(np.maximum(0, np.maximum(lo[a_] - hi[b_], lo[b_] - hi[a_])), axis=1)
                if risky is not None:
                    candidates = np.nonzero(risky.update(c, np.where(measured, gap - radii, np.inf)))[0]
                candidates = candidates[gap[candidates] <= upper[candidates]]
            for p in candidates:
                if spots is not None:
                    several = contactSamples(views[va[p]], views[vb[p]], min(upper[p], spots + radii[p]))
                    found += [(c, p, va[p], vb[p], i, j) for i, j in several]
                    if several or upper[p] <= spots + radii[p]:         # (found, or nothing within upper)
                        continue
                ij = closestSamples(views[va[p]], views[vb[p]], upper[p])
                if ij is not None:
                    found.append((c, p, va[p], vb[p], ij[0], ij[1]))
        if not found:
            return ClearanceResult(clearance, gradient, pointsA, pointsB, None if spots is None else ContactSpots.none(n))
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
        viewC, viewK = np.array(viewC), np.array(viewK)

        # With several spots per pair: rows F.. are the others, after each
        # pair's lowest (rows 0..F-1, all that phases 2b and 4 look at).
        F = len(fp)
        if spots is not None:
            lowest, others = [], []
            first = np.nonzero(np.concatenate([[True], (np.diff(fc) != 0) | (np.diff(fp) != 0)]))[0]
            for a, b in zip(first, np.append(first[1:], F)):
                kept = [0] if b - a == 1 else _separateSpots(d[a:b], pa[a:b], pb[a:b], self.SPOT_APART_RADII * radii[fp[a]] / 2)
                lowest.append(a + kept[0])
                others += [a + k for k in kept[1:]]
            others = np.array(others, dtype=int)
            others = others[d[others] - radii[fp[others]] <= spots]
            if self.flatEnds and len(others):
                k = others
                ka, kb = pairA[fp[k]], pairB[fp[k]]
                capsule = np.array([getattr(obj, 'capsule', False) for obj in self.objects])

                flatAt = self._flatAt()

                def atEnd(v, seg, u, obj):
                    return ((seg == 0) & (u <= 1e-9) & flatAt[obj, 0]) | ((seg == count[v] - 2) & (u >= 1 - 1e-9) & flatAt[obj, 1])
                notFlat = ~capsule[ka] & (atEnd(fva[k], ia[k], s[k], ka) | (d[k] <= radius[ka] * (1 + 1e-3)))
                # (a windowed pair's b is round)
                notFlat |= ~capsule[kb] & ~windowed[fc[k], fp[k]] & (atEnd(fvb[k], ib[k], t[k], kb)
                                                                    | (d[k] <= radius[kb] * (1 + 1e-3)))
                others = others[~notFlat]
            order = np.concatenate([np.array(lowest, dtype=int), others])
            F = len(lowest)
            fc, fp, fva, fvb, ia, ib, s, t, pa, pb, d = (x[order] for x in (fc, fp, fva, fvb, ia, ib, s, t, pa, pb, d))
        allRows = fc, fp, fva, fvb, ia, ib, s, t, pa, pb, d
        fc, fp, fva, fvb, ia, ib, s, t, pa, pb, d = (x[:F] for x in allRows)
        clearance[fc, fp] = d - radii[fp]
        pointsA[fc, fp], pointsB[fc, fp] = pa, pb

        # Phase 2b (flatEnds): the one-sided flat-ended values (see the class
        # docstring); their gradients replace the round ones after phase 3.
        flatRows, flatGradient = np.empty(0, dtype=int), None
        centerIsB = np.zeros(len(fp), dtype=bool)       # which closest point is the center-line one (either, if round)
        if self.flatEnds:
            flatRows, value, xA, xB, flatGradient, centerIsA = self._flatValues(
                n, views, viewC, viewK, frames, edgeBase, origins, windowed, (winLo, winHi, dLo, dHi), radius,
                (fc, fp, fva, fvb, pairA[fp], pairB[fp]), (ia, ib, s, t, pa, pb), clearance[fc, fp],
                frameSamples)
            clearance[fc[flatRows], fp[flatRows]] = value
            pointsA[fc[flatRows], fp[flatRows]], pointsB[fc[flatRows], fp[flatRows]] = xA, xB
            centerIsB[flatRows] = ~centerIsA
        self.lastFlatEnds = len(flatRows)

        # Phase 3: derivatives of the segments' end points, grouped by object.
        allC, allP, fva, fvb, ia, ib, s, t, pa, pb, d = allRows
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
        N = len(allP)
        dpa = (1 - s)[:, None, None] * J[:N] + s[:, None, None] * J[N:2 * N]
        dpb = (1 - t)[:, None, None] * J[2 * N:3 * N] + t[:, None, None] * J[3 * N:]
        positive = d > 0
        unit = np.zeros((N, 3))
        unit[positive] = (pa - pb)[positive] / d[positive, None]
        slope = np.einsum('fi,fin->fn', unit, dpa - dpb)
        gradient[fc, fp] = slope[:F]
        if len(flatRows):
            gradient[fc[flatRows], fp[flatRows]] = flatGradient

        # Phase 4 (trueDistance): the true distance where ends are involved.
        self.lastSearched = 0
        if self.trueDistance:
            trueRows, value, xA, xB, trueGradient = self._trueValues(
                n, frames, edgeBase, origins, windowed, (winLo, winHi, dLo, dHi), radius, (fc, fp, pairA[fp], pairB[fp]),
                clearance[fc, fp], gradient[fc, fp], (pointsA[fc, fp], pointsB[fc, fp]), centerIsB,
                frameSamples)
            at = fc[trueRows], fp[trueRows]
            clearance[at], gradient[at], pointsA[at], pointsB[at] = value, trueGradient, xA, xB
        if spots is None:
            return ClearanceResult(clearance, gradient, pointsA, pointsB)

        # the other spots, without any that phases 2b or 4 moved the pair's lowest to
        oc, op = allC[F:], allP[F:]
        apart = (self.SPOT_APART_RADII * radii[op] / 2)
        new = ((np.linalg.norm(pa[F:] - pointsA[oc, op], axis=1) > apart)
               | (np.linalg.norm(pb[F:] - pointsB[oc, op], axis=1) > apart))
        others = ContactSpots(oc[new], op[new], (d[F:] - radii[op])[new], slope[F:][new], pa[F:][new], pb[F:][new])
        return ClearanceResult(clearance, gradient, pointsA, pointsB, others)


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
                       trueDistance: bool = False):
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

    flatEnds: measure with flat ends, as KinematicTree.collision does;
    trueDistance: and by the true distance between the parts (see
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
        objects.append(FrameObject(vertices, joint.r, max(2, int(np.ceil(length / spacing)) + 1), capsule=kind != 'half',
                                   roundEnds=((which == 'proximal' and tree.isOutward(node, which)),
                                              (which == 'distal' and tree.isOutward(node, which))) if kind == 'half' else (False, False)))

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
                              rootProximal, windows, flatEnds, spacing=spacing, trueDistance=trueDistance)
    return clearance, model, pairs


def checkedPairs(tree: KinematicTree, pairs: list) -> list:
    """KinematicTree's own candidate for each pair (x, y) of buildTreeClearance
    in the tree as it is (set its configuration first):
    collisionCandidates' (x, y, tubeX, tubeY, keepArcY), or None where the
    path window leaves the pair out."""
    candidates, _ = tree.collisionCandidates(None, tree.buildCollisionMatrices())
    byPair = {frozenset((x, y)): cand for cand in candidates for x, y in [cand[:2]]}
    return [byPair.get(frozenset(pair)) for pair in pairs]
