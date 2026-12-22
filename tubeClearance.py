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
from spatialmath.base import trinv

from dubins_gd.kinematics import forward_kinematics
from dubins_gd.path_optimizer import TreeModel

from KinematicTree import KinematicTree, isWaypoint, Revolute, Prismatic
from dubinsGradientDescent import nodeName, toPathTree

BASE_BODY = -1     # the body of the root's proximal side (moves in no configuration)


# ---------------------------------------------------------------------------
# Kinematics of points on dubins_gd chains
# ---------------------------------------------------------------------------

def spatialPointJacobian(chain, fk, nJoints: int, points: np.ndarray) -> np.ndarray:
    """dp/dq (shape (P, 3, nJoints)) of world points rigidly attached after the
    first nJoints joints of chain (fk its forward kinematics)."""
    points = np.atleast_2d(points)
    J = np.zeros((len(points), 3, nJoints))
    for j in range(nJoints):
        joint = chain.joints[j]
        F = fk.T_frames[j] @ joint.offset             # the pre-joint frame
        twist = joint.twist
        if joint.joint_type.startswith('revolute'):
            J[:, :, j] = np.cross(F[:3, :3] @ twist[3:], points - F[:3, 3])
        else:
            J[:, :, j] = F[:3, :3] @ twist[:3]
    return J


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
class _Dense:
    """An object's center line in one configuration: points (V, 3), their dp/dq
    (V, 3, n), and a parameter (u for edges, fraction for frame objects)."""
    points: np.ndarray
    jac: np.ndarray
    param: np.ndarray


def _edgeSamples(obj: EdgeObject, model: TreeModel, sectionFK: list) -> _Dense:
    k = model.section_into[obj.child]
    sec, fk = model.sections[k], sectionFK[k]
    n = model.n_total
    pts, jacs, params = [], [], []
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
        J = np.zeros((len(world), 3, n))
        J[:, :, sec.cols[:K]] = spatialPointJacobian(sec.chain, fk, K, world)
        J[:, :, sec.cols[K]] = own
        pts.append(world)
        jacs.append(J)
        params.append(local + fractions)
    if not pts:
        return _Dense(np.empty((0, 3)), np.empty((0, 3, n)), np.empty(0))
    return _Dense(np.concatenate(pts), np.concatenate(jacs), np.concatenate(params))


def _frameSamples(obj: FrameObject, origins: dict, G: dict, n: int) -> _Dense:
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
        return _Dense(vpts[:1], vjac[:1], np.zeros(1))
    vfrac = np.concatenate([[0], np.cumsum(seg)]) / total
    fractions = np.linspace(0, 1, obj.samples)
    if obj.window is not None:
        fractions = np.union1d(fractions, [w for w in obj.window if 0 < w < 1])
    # linear interpolation of points and Jacobians between the vertices (the
    # fractions are frozen: only the vertices depend on q)
    idx = np.clip(np.searchsorted(vfrac, fractions, side='right') - 1, 0, len(vpts) - 2)
    span = np.maximum(vfrac[idx + 1] - vfrac[idx], 1e-300)
    t = np.clip((fractions - vfrac[idx]) / span, 0, 1)
    points = (1 - t)[:, None] * vpts[idx] + t[:, None] * vpts[idx + 1]
    jac = (1 - t)[:, None, None] * vjac[idx] + t[:, None, None] * vjac[idx + 1]
    return _Dense(points, jac, fractions)


def _withoutRepeats(dense: _Dense) -> _Dense:
    """Drop points equal to the one before (consecutive path joints share
    their boundary point, and a zero-angle arc's samples coincide), so that
    the segments around the closest sample are real ones.  A repeat's
    derivative can differ (a point along a zero-angle arc moves as the arc
    grows), but the closest point on a zero-length segment is its start."""
    if len(dense.points) < 2:
        return dense
    keep = np.concatenate([[True], np.linalg.norm(np.diff(dense.points, axis=0), axis=1) > 1e-12])
    return _Dense(dense.points[keep], dense.jac[keep], dense.param[keep])


def _clip(dense: _Dense, window) -> _Dense:
    if window is None:
        return dense
    keep = (dense.param >= window[0] - 1e-12) & (dense.param <= window[1] + 1e-12)
    return _Dense(dense.points[keep], dense.jac[keep], dense.param[keep])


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


def polylineClearance(A: _Dense, B: _Dense, neighbors: int = 2):
    """The closest points of two sampled center lines: (distance, point on A,
    its dp/dq, point on B, its dp/dq), from the segments within `neighbors`
    of the closest pair of samples.  None if either has fewer than 2 points."""
    if len(A.points) < 2 or len(B.points) < 2:
        return None
    diff = A.points[:, None, :] - B.points[None, :, :]
    i, j = np.unravel_index(np.argmin(np.einsum('ijk,ijk->ij', diff, diff)), diff.shape[:2])
    segA = np.arange(max(0, i - neighbors), min(len(A.points) - 1, i + neighbors))
    segB = np.arange(max(0, j - neighbors), min(len(B.points) - 1, j + neighbors))
    sa, sb = np.repeat(segA, len(segB)), np.tile(segB, len(segA))
    s, t = closestPointsOnSegments(A.points[sa], A.points[sa + 1], B.points[sb], B.points[sb + 1])
    pa = A.points[sa] + s[:, None] * (A.points[sa + 1] - A.points[sa])
    pb = B.points[sb] + t[:, None] * (B.points[sb + 1] - B.points[sb])
    dist = np.linalg.norm(pa - pb, axis=1)
    m = int(np.argmin(dist))
    Ja = (1 - s[m]) * A.jac[sa[m]] + s[m] * A.jac[sa[m] + 1]
    Jb = (1 - t[m]) * B.jac[sb[m]] + t[m] * B.jac[sb[m] + 1]
    return dist[m], pa[m], Ja, pb[m], Jb


# ---------------------------------------------------------------------------
# Clearance of a tree
# ---------------------------------------------------------------------------

@dataclass
class ClearanceResult:
    """Per configuration (rows) and pair (columns): clearance (C, P), its
    gradient over the model's global q (C, P, n), and the closest points on
    the pair's first and second object (C, P, 3).  Pairs that could not be
    measured (an object of no length) have clearance inf and zero gradient."""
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

    def evaluate(self, q: Optional[np.ndarray] = None) -> ClearanceResult:
        """The clearances at q (default: the model's current state; given q is
        set on the model)."""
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
        edgeDense = {}
        for k, obj in enumerate(self.objects):
            if isinstance(obj, EdgeObject):
                edgeDense[k] = _edgeSamples(obj, model, sectionFK)
        C, P = len(self.bodyTransforms), len(self.pairs)
        clearance = np.full((C, P), np.inf)
        gradient = np.zeros((C, P, n))
        pointsA, pointsB = np.full((C, P, 3), np.nan), np.full((C, P, 3), np.nan)
        for c, G in enumerate(self.bodyTransforms):
            dense = {}
            for k, obj in enumerate(self.objects):
                if isinstance(obj, EdgeObject):
                    g, base = G[obj.body], edgeDense[k]
                    dense[k] = _Dense(base.points @ g[:3, :3].T + g[:3, 3],
                                      np.einsum('ij,vjn->vin', g[:3, :3], base.jac), base.param)
                else:
                    dense[k] = _frameSamples(obj, origins, G, n)
            for p, (a, b) in enumerate(self.pairs):
                found = polylineClearance(_withoutRepeats(dense[a]),
                                          _withoutRepeats(_clip(dense[b], self.objects[b].window)))
                if found is None:
                    continue
                dist, pa, Ja, pb, Jb = found
                clearance[c, p] = dist - self.objects[a].radius - self.objects[b].radius
                if dist > 0:
                    gradient[c, p] = (pa - pb) @ (Ja - Jb) / dist
                pointsA[c, p], pointsB[c, p] = pa, pb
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
