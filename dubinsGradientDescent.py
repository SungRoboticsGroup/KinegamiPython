"""
Gradient-descent optimization of a KinematicTree's links, using the dubins_gd
package (the DubinsPathOptimization submodule in external/).

dubins_gd minimizes the total length of a tree of 3D Dubins paths (a
dubins_gd.PathTree) subject to conditions on its nodes.  This module converts
between the two representations:

    KinematicTree                                  PathTree
    -------------                                  --------
    joint i                                        node nodeName(i)
      node frame: joint.DubinsFrame()                (frame N)
      proximal frame: joint.ProximalDubinsFrame()    (frame P; N = P S_p)
      distal frame: joint.DistalDubinsFrame()        (frame D; D = N A_d)
    link i (parent distal -> joint i proximal)     edge into nodeName(i):
      a CSC path (PathCSC)                           Rx, ArcY, Tx, Rx, ArcY, Rx

and sets each node's condition from what the PSO optimizer
(optimizationFunctions.py) lets the joint do:

    real joint (anything but a Waypoint)   OnAxis on its z axis (slides along
                                           and rotates about its axis of motion)
    internal Waypoint                      Free (6 DOF)
    leaf Waypoint                          Pinned (a free leaf would shrink its
                                           link to nothing)
    root                                   as above if it is a real joint
                                           (rootOnAxis=True, the default; PSO's
                                           dfs and bfs traversals move it too),
                                           otherwise Pinned

Both repositories use Dubins frames with x along the path.  A joint's Dubins
frames are its joint frames with their columns cycled so that the path
direction (column pathIndex()) comes first, so its axis of motion (joint z) is
Dubins axis 'zyx'[pathIndex()].

The joint's fixed geometry between its proximal and distal frames (half its
neutral length on each side, and on the distal side also the motion of its
current state) becomes the node's fixed proximal and distal segments, so the
optimization is of the tree in its current configuration.  Collisions are not
considered: dubins_gd minimizes length only.

Entry points:
    toPathTree(tree)                  KinematicTree -> PathTree (targets unset,
                                      as optimize_tree expects)
    fromPathTree(tree, pathTree)      a copy of tree with joint poses and links
                                      taken from pathTree
    optimizeTreeLength(tree, ...)     both, around dubins_gd.optimize_tree
"""
from __future__ import annotations

import copy
import warnings
from dataclasses import dataclass
from typing import Optional

import numpy as np
from numpy.linalg import norm
from spatialmath import SE3
from spatialmath.base import transl, trotx, trotz

from dubins_gd import (ArcYSegment, DubinsChain, Free, Joint as GDJoint, OnAxis, PathTree,
                       Pinned, RxSegment, TxSegment, optimize_tree)
from dubins_gd.path_optimizer import TreeRun
from dubins_gd.stopping import DEFAULT_STOPPING, FeasibleWithin

from KinematicTree import KinematicTree, isWaypoint
from PathCSC import PathCSC
from geometryHelpers import unitNormalToBoth

# Kinegami links need turn angles strictly below pi (LinkCSC rejects theta >= pi,
# and PathCSC can't represent exactly pi), so the arcs' upper bound stays this
# far below it.
ARC_ANGLE_MARGIN = 1e-6

# A fixed transform within this of a straight translation (entrywise) is
# represented as a TxSegment; otherwise as a general fixed joint.
FIXED_SEGMENT_TOLERANCE = 1e-9

# Shortest straight segment dubins_gd allows (its TxSegment default lower bound).
_TX_MIN = TxSegment().q_min


def nodeName(index: int) -> str:
    """The PathTree node name of joint `index`."""
    return f'j{index}'


def dubinsAxis(joint) -> str:
    """The Dubins frame axis ('x', 'y' or 'z') along the joint's axis of motion
    (joint frame z)."""
    return 'zyx'[joint.pathIndex()]


def jointFrameFromDubins(joint, dubinsFrame: np.ndarray) -> np.ndarray:
    """The joint frame (Pose) whose Dubins frame is dubinsFrame, for the
    joint's column order: the inverse of joint.DubinsFrame()."""
    joint_frame = np.empty((4, 4))
    joint_frame[:, joint.dubinsColumnOrder()] = dubinsFrame
    return joint_frame


# ---------------------------------------------------------------------------
# Building blocks
# ---------------------------------------------------------------------------

def _arc(radius: float, angle: float) -> np.ndarray:
    """An ArcYSegment's transform: arc of the given radius curving toward +y."""
    return transl(0, radius, 0) @ trotz(angle) @ transl(0, -radius, 0)


def _roll(frame: np.ndarray, target: np.ndarray) -> float:
    """The roll about the frame's x axis that turns its y axis toward target
    (which should be perpendicular to x); 0 when target has no component
    perpendicular to x."""
    x, y, z = frame[:3, 0], frame[:3, 1], frame[:3, 2]
    target = target - np.dot(target, x) * x
    if norm(target) < 1e-12:
        return 0.0
    return float(np.arctan2(np.dot(target, z), np.dot(target, y)))


def _fixedSegments(T: np.ndarray, length: float):
    """Fixed module segments realising the transform T, a joint's proximal or
    distal part, of path length `length`: none for the identity, a TxSegment
    for a straight translation, or else one fixed joint whose transform is
    exactly T (counted as `length` long)."""
    straight = transl(length, 0, 0)
    if np.max(np.abs(T - straight)) < FIXED_SEGMENT_TOLERANCE:
        return [TxSegment(q_init=length, q_min=length, q_max=length)] if length > 0 else []
    joint = GDJoint(joint_type='prismatic_x', offset=T @ transl(-length, 0, 0), post=np.eye(4),
                    q=length, q_min=length, q_max=length)
    return DubinsChain(joints=[joint], T_base=np.eye(4), constraint_indices=[])


def cscParameters(link) -> dict:
    """The CSC section (csc_segments keyword arguments rx1, psi1, d, rx2, psi2,
    rx3) that reproduces a link's path, starting from its StartDubinsPose.

    Each roll turns the frame's y axis toward the center of the next arc (the
    ArcY segments curve toward +y), and the last one matches the roll of the
    link's EndDubinsPose."""
    path = link.path
    r = path.r
    frame = link.StartDubinsPose.A.copy()
    rx1 = _roll(frame, path.w1)
    frame = frame @ trotx(rx1) @ _arc(r, path.theta1)
    frame = frame @ transl(path.tMag, 0, 0)
    rx2 = _roll(frame, path.y2)
    frame = frame @ trotx(rx2) @ _arc(r, path.theta2)
    rx3 = _roll(frame, link.EndDubinsPose.A[:3, 1])
    return dict(rx1=rx1, psi1=float(path.theta1), d=float(path.tMag),
                rx2=rx2, psi2=float(path.theta2), rx3=rx3)


def edgeSegments(link) -> list:
    """The six dubins_gd segments of a link's path, with the bounds Kinegami
    links need (arc angles below pi)."""
    p = cscParameters(link)
    r = link.path.r
    arc_max = np.pi - ARC_ANGLE_MARGIN
    for name in ('psi1', 'psi2'):
        if not 0 <= p[name] <= arc_max:
            raise ValueError(f"link turn angle {name}={p[name]} is outside [0, pi - {ARC_ANGLE_MARGIN}]")
    return [
        RxSegment(q_init=p['rx1']),
        ArcYSegment(radius=r, q_init=p['psi1'], q_max=arc_max),
        TxSegment(q_init=max(p['d'], _TX_MIN)),
        RxSegment(q_init=p['rx2']),
        ArcYSegment(radius=r, q_init=p['psi2'], q_max=arc_max),
        RxSegment(q_init=p['rx3']),
    ]


def pathFromEdge(edgeFrames: np.ndarray, r: float, start: SE3, end: SE3) -> PathCSC:
    """The PathCSC from start to end (Dubins frames) following an edge's CSC
    section, given the edge's forward kinematics frames (edgeFrames[k] after
    its k-th joint; 7 frames for Rx, ArcY, Tx, Rx, ArcY, Rx).

    The straight part's direction and length come from the edge; each circle
    sign is the one that puts its circle's center where the edge's arc has it."""
    startDir, endDir = start.R[:, 0], end.R[:, 0]
    tUnit = edgeFrames[2][:3, 0]
    tMag = float(norm(edgeFrames[3][:3, 3] - edgeFrames[2][:3, 3]))
    center1Dir = edgeFrames[1][:3, 1]                       # toward the first arc's center
    center2 = edgeFrames[4][:3, 3] + r * edgeFrames[4][:3, 1]
    center2Dir = (center2 - end.t) / r                      # from the end to the second center

    def sign(direction, toCenter):
        w = np.cross(direction, unitNormalToBoth(tUnit, direction))
        return 1 if np.dot(w, toCenter) >= 0 else -1

    return PathCSC(np.append(tUnit, tMag), r, start.t, startDir, end.t, endDir,
                   sign(startDir, center1Dir), sign(endDir, center2Dir))


# ---------------------------------------------------------------------------
# Conversion
# ---------------------------------------------------------------------------

def nodeCondition(tree: KinematicTree, index: int, rootOnAxis: bool = True):
    """The PathTree condition for joint `index` (see the module docstring)."""
    joint = tree.Joints[index]
    if isWaypoint(joint):
        if index == 0 or not tree.Children[index]:
            return Pinned()
        return Free()
    if index == 0 and not rootOnAxis:
        return Pinned()
    return OnAxis(None, dubinsAxis(joint))


def toPathTree(tree: KinematicTree, rootOnAxis: bool = True) -> PathTree:
    """The PathTree of a KinematicTree: one node per joint (named
    nodeName(i)), one edge per link, conditions from nodeCondition.  Condition
    targets are left unset (None), so they are the joints' current frames once
    resolved (optimize_tree resolves them)."""
    joints = tree.Joints

    def moduleSegments(joint):
        N = joint.DubinsFrame().A
        S_p = np.linalg.inv(joint.ProximalDubinsFrame().A) @ N
        A_d = np.linalg.inv(N) @ joint.DistalDubinsFrame().A
        half = joint.neutralLength / 2
        return _fixedSegments(S_p, half), _fixedSegments(A_d, half)

    root = joints[0]
    _, rootDistal = moduleSegments(root)
    pathTree = PathTree(root.DubinsFrame().A, root=nodeName(0),
                        root_condition=nodeCondition(tree, 0, rootOnAxis), root_distal=rootDistal)
    order = [0]
    for parent in order:                    # breadth first, so parents come before children
        for child in tree.Children[parent]:
            proximal, distal = moduleSegments(joints[child])
            pathTree.add_node(nodeName(child), nodeCondition(tree, child, rootOnAxis),
                              proximal=proximal, distal=distal)
            pathTree.add_edge(nodeName(parent), nodeName(child), edgeSegments(tree.Links[child]))
            order.append(child)
    if len(order) != len(joints):
        raise ValueError(f"tree has {len(joints)} joints but only {len(order)} are reachable from the root")
    return pathTree


def _orthonormalized(T: np.ndarray) -> np.ndarray:
    T = T.copy()
    U, _, Vt = np.linalg.svd(T[:3, :3])
    T[:3, :3] = U @ Vt
    T[3] = [0, 0, 0, 1]
    return T


EXACT_LINK_EPSILON = 1e-6     # fromPathTree's fallback LinkCSC EPSILON (see there)


def fromPathTree(tree: KinematicTree, pathTree: PathTree, inPlace: bool = False) -> KinematicTree:
    """A copy of `tree` (or `tree` itself, with inPlace) with each joint's
    pose set from its node frame in pathTree, and each link rebuilt along its
    edge's CSC section (not recomputed with shortestCSC, which could choose a
    different CSC).  pathTree must have the structure toPathTree(tree) gives."""
    result = tree if inPlace else copy.deepcopy(tree)
    fk = pathTree.forward_kinematics()
    for i, joint in enumerate(result.Joints):
        newPose = SE3(_orthonormalized(jointFrameFromDubins(joint, fk.N[nodeName(i)])), check=False)
        joint.transformPoseBy(newPose * joint.Pose.inv())
        joint.recomputeCollisionCapsules()

    makeLink = result._get_link_constructor()
    rootProximal = result.Joints[0].ProximalDubinsFrame()
    result.Links[0] = makeLink(result.r, rootProximal, rootProximal, result.maxAnglePerElbow)
    for i in range(1, len(result.Joints)):
        start = result.Joints[result.Parents[i]].DistalDubinsFrame()
        end = result.Joints[i].ProximalDubinsFrame()
        path = pathFromEdge(fk.edges[nodeName(i)].T_frames, result.r, start, end)
        try:
            result.Links[i] = makeLink(result.r, start, end, result.maxAnglePerElbow, path=path)
        except AssertionError:
            # LinkCSC builds no elbow for a turn below its EPSILON (0.01 by
            # default) and goes straight on; after a small turn and a long
            # straight, its own consistency check then fails (the second
            # elbow starts tMag * theta from where the straight ends: 0.018
            # for theta 0.0042, tMag 4.2).  Build the elbow instead, so the
            # link follows the optimized path exactly.
            result.Links[i] = makeLink(result.r, start, end, result.maxAnglePerElbow, path=path,
                                       EPSILON=EXACT_LINK_EPSILON)
    result.recomputeBoundingBall()
    return result


def clearanceInequality(tree: KinematicTree, configurations: Optional[list] = None,
                        margin: float = 0.0, cutoff: Optional[float] = None,
                        spacing: Optional[float] = None, ignoreInitialOverlaps: bool = False,
                        rootOnAxis: bool = True):
    """The tubes' clearances (tubeClearance.py) as inequality constraints for
    dubins_gd.optimize_tree: g = clearance - margin >= 0 for every pair
    KinematicTree checks, in every configuration (default: the current one).

    Only pairs within `cutoff` (default 2r) of the margin are reported, so
    the number of rows changes as the tree moves.  With
    ignoreInitialOverlaps, pairs that overlap (clearance < 0) in the initial
    tree are left out in that configuration, as the PSO optimizer tolerates
    collisions a tree already had; otherwise the optimizer tries to separate
    them.  Returns (inequality, clearance): the function to pass to
    optimize_tree, and the TreeClearance it evaluates."""
    from tubeClearance import buildTreeClearance            # (tubeClearance imports this module)
    clearance, model, _ = buildTreeClearance(tree, configurations, spacing, rootOnAxis)
    cutoff = 2 * tree.r if cutoff is None else cutoff
    initial = clearance.evaluate()
    ignore = (initial.clearance < 0) if ignoreInitialOverlaps else np.zeros_like(initial.clearance, dtype=bool)

    def inequality(optimizerModel):
        result = clearance.evaluate(optimizerModel.get_q(), cutoff=margin + cutoff)
        rows = np.isfinite(result.clearance) & ~ignore
        return result.clearance[rows] - margin, result.gradient[rows]
    return inequality, clearance


@dataclass
class CollisionFreeSearch:
    """What searchCollisionFree found along a length-only run's recorded
    states: index (into result.q_history) and q of the collision-free state
    chosen (None if the first recorded state already collides), its length,
    the number of states and of clearance evaluations, and the length-only
    run itself."""
    index: Optional[int]
    q: Optional[np.ndarray]
    length: float
    states: int
    evaluations: int
    lengthRun: TreeRun


def searchCollisionFree(lengthRun: TreeRun, inequality, inequalityTol: float = 1e-4,
                        search: str = 'binary') -> CollisionFreeSearch:
    """Search a length-only run's recorded states (result.q_history, on the
    model of the same tree) for a collision-free one: every clearance - margin
    (inequality, as clearanceInequality gives it) >= -inequalityTol, and the
    node conditions met to constraint_tol (1e-4) as recorded.  The run's
    final state, if collision-free, is taken as it is.  search='binary': a
    collision-free state followed by a colliding one (the first recorded
    state must be collision-free); 'linear': the last collision-free state,
    searching back from the end."""
    if search not in ('binary', 'linear'):
        raise ValueError(f"search must be 'binary' or 'linear', got {search!r}")
    r = lengthRun.result
    candidates = [k for k, e in enumerate(r.constraint_error_history) if e < 1e-4]
    model = _QModel(len(r.q_final))
    evaluations = 0

    def collisionFree(k):
        nonlocal evaluations
        evaluations += 1
        model.q = r.q_history[k]
        g, _ = inequality(model)
        return not np.any(g < -inequalityTol)

    def found(k):
        return CollisionFreeSearch(k, None if k is None else np.array(r.q_history[k]),
                                   np.nan if k is None else r.path_length_history[k],
                                   len(r.q_history), evaluations, lengthRun)
    if not candidates:
        return found(None)
    if collisionFree(candidates[-1]):
        return found(candidates[-1])
    if search == 'linear':
        for k in reversed(candidates[:-1]):
            if collisionFree(k):
                return found(k)
        return found(None)
    lo, hi = 0, len(candidates) - 1                 # candidates[hi] collides
    if not collisionFree(candidates[lo]):
        return found(None)
    while hi - lo > 1:                              # candidates[lo] free, candidates[hi] colliding
        mid = (lo + hi) // 2
        if collisionFree(candidates[mid]):
            lo = mid
        else:
            hi = mid
    return found(candidates[lo])


class _QModel:
    """Stands in for the optimizer's TreeModel where clearanceInequality's
    function only needs get_q (it evaluates on its own model)."""

    def __init__(self, n):
        self.q = np.zeros(n)
        self.n_total = n

    def get_q(self):
        return self.q


DEFAULT_MARGIN_RADII = 1e-3       # optimizeTreeLength's default clearance margin, in units of r
DEFAULT_FEASIBLE_WITHIN = 20      # outer steps a collision-avoiding run may take to become feasible


def optimizeTreeLength(tree: KinematicTree, rootOnAxis: bool = True, avoidCollisions: bool = False,
                       configurations: Optional[list] = None, margin: Optional[float] = None,
                       cutoff: Optional[float] = None, spacing: Optional[float] = None,
                       ignoreInitialOverlaps: bool = False, checkCollisions: Optional[bool] = None,
                       start: str = 'tree', search: str = 'binary',
                       **optimizeKwargs) -> tuple[KinematicTree, TreeRun]:
    """Minimize the total link length of a copy of `tree` with
    dubins_gd.optimize_tree (keyword arguments are passed on to it), keeping
    every joint on its axis of motion.  Returns the optimized copy and
    optimize_tree's run (run.tree_after is the optimized PathTree,
    run.result.message says why it stopped).

    avoidCollisions: also keep the tubes from overlapping (clearance >=
    margin) in every configuration given (default: the current one), as
    inequality constraints (clearanceInequality; cutoff, spacing and
    ignoreInitialOverlaps go to it).  The clearance treats tubes as
    round-ended, so it is slightly conservative next to flat ends.  Without
    it, collisions are not checked.  With it:
    - margin defaults to DEFAULT_MARGIN_RADII * r (1e-3 r): the optimizer
      accepts clearances down to -inequality_tol (1e-4) on the sampled center
      lines, which are within spacing^2 / (8 r) (3e-4 r) of the true ones, and
      KinematicTree counts an overlap beyond CONTACT_TOLERANCE (1e-4 r) as a
      collision (a run with margin 0 ended at -1.1e-4 r, one collision);
    - stopping defaults to DEFAULT_STOPPING plus
      FeasibleWithin(DEFAULT_FEASIBLE_WITHIN): a start that cannot be made
      collision-free (tubes passing through each other) is given up after 20
      outer steps instead of Patience's 200 (run.result.converged is False);
    - max_inequality_violation defaults to r/2: a step that leaves two tubes
      overlapping by more than half a radius is halved, so a step cannot
      carry one tube through another.

    start (with avoidCollisions): where the collision-avoiding run starts.
    - 'tree' (default): from the tree as given.
    - 'search': first optimize for length alone, keeping its recorded states;
      if its result collides, search those states for a collision-free one
      (search='binary': a binary search for a collision-free state followed
      by a colliding one, about log2(states) clearance evaluations;
      search='linear': back from the end, for the last collision-free state)
      and run the collision-avoiding optimization from it (q_initial).  The
      state found is usually far shorter than the tree, and collision-free,
      so the run need not separate tubes that pass through each other (which
      a run started from the length-only result cannot do).  Collisions need
      not come and go only once along the descent, so a binary search finds
      a boundary, not necessarily the last collision-free state.  If the
      first recorded state already collides, the run starts from the tree.
      run.search records what was found (see searchCollisionFree).

    checkCollisions (default: avoidCollisions): run KinematicTree's own
    detectCollisions on the result in every configuration (about 0.2-0.4 s
    each); the counts are run.collisions (one per configuration), with a
    warning if any is nonzero.

    The iteration budget max_iter_before_final_pass defaults to 50000, as in
    NewGD's sweeps (experiments.BASE_KWARGS), rather than optimize_tree's
    500, which stops random 5-7 joint trees well before they converge."""
    optimizeKwargs.setdefault('max_iter_before_final_pass', 50000)
    if start not in ('tree', 'search'):
        raise ValueError(f"start must be 'tree' or 'search', got {start!r}")
    if configurations is None:
        configurations = [[joint.state for joint in tree.Joints]]
    pathTree = toPathTree(tree, rootOnAxis)
    searchInfo = None
    if avoidCollisions:
        margin = DEFAULT_MARGIN_RADII * tree.r if margin is None else margin
        inequality, clearance = clearanceInequality(tree, configurations, margin, cutoff, spacing,
                                                    ignoreInitialOverlaps, rootOnAxis)
        constrained = dict(optimizeKwargs)
        constrained['inequality'] = inequality
        constrained.setdefault('max_inequality_violation', tree.r / 2)
        constrained.setdefault('stopping', DEFAULT_STOPPING + (FeasibleWithin(DEFAULT_FEASIBLE_WITHIN),))
        if start == 'search':
            lengthRun = optimize_tree(pathTree, **optimizeKwargs)
            searchInfo = searchCollisionFree(lengthRun, inequality,
                                             constrained.get('inequality_tol', 1e-4), search)
            if searchInfo.index is not None:
                constrained['q_initial'] = searchInfo.q
        run = optimize_tree(pathTree, **constrained)
    else:
        run = optimize_tree(pathTree, **optimizeKwargs)
    if searchInfo is not None:
        run.search = searchInfo
    result = fromPathTree(tree, run.tree_after)
    if avoidCollisions if checkCollisions is None else checkCollisions:
        run.collisions = []
        for configuration in configurations:
            moved = copy.deepcopy(result)
            moved.setConfiguration(list(configuration))
            run.collisions.append(moved.detectCollisions())
        if any(run.collisions):
            warnings.warn(f"optimizeTreeLength: the result collides in {sum(c > 0 for c in run.collisions)} of "
                          f"{len(configurations)} configurations (collisions per configuration: {run.collisions}; "
                          f"{run.result.message})", RuntimeWarning, stacklevel=2)
    return result, run
