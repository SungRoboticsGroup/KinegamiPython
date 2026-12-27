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
    Tip with fixedToParent=True            PinnedToParent (moves rigidly with
                                           the joint before it, as a tool)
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
import dataclasses
import time
import traceback
import warnings
from dataclasses import dataclass, field
from typing import Optional

import numpy as np
from numpy.linalg import norm
from spatialmath import SE3
from spatialmath.base import transl, trotx, trotz

from dubins_gd import (ArcYSegment, DubinsChain, Free, Joint as GDJoint, OnAxis, PathTree,
                       Pinned, PinnedToParent, RxSegment, TxSegment, optimize_tree)
from dubins_gd.path_optimizer import STOPPED_FEASIBLE, TreeModel, TreeRun
from dubins_gd.stopping import Custom, DEFAULT_STOPPING, FeasibleWithin, Patience, ProjectedGradient, Stop

from KinematicTree import KinematicTree, isWaypoint
from PathCSC import PathCSC
from geometryHelpers import unitNormalToBoth

# Kinegami links need turn angles strictly below pi (LinkCSC rejects theta >= pi,
# and PathCSC can't represent exactly pi), so the arcs' upper bound stays this
# far below it.
ARC_ANGLE_MARGIN = 1e-6
ARC_ROUNDING = 1e-9            # edgeSegments: arc angles this far past [0, pi - ARC_ANGLE_MARGIN] are clamped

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
        if not -ARC_ROUNDING <= p[name] <= arc_max + ARC_ROUNDING:
            raise ValueError(f"link turn angle {name}={p[name]} is outside [0, pi - {ARC_ANGLE_MARGIN}]")
        # an optimized arc at its bound (a U-turn) comes back from the
        # KinematicTree rounded, up to a few ulps past it
        p[name] = float(np.clip(p[name], 0.0, arc_max))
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
    if index > 0 and getattr(joint, 'fixedToParent', False):
        return PinnedToParent()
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
                        rootOnAxis: bool = True, flatEnds: bool = True, trueDistance: bool = False,
                        riskyOnly: bool = False, allSpots: bool = True):
    """The tubes' clearances (tubeClearance.py) as inequality constraints for
    dubins_gd.optimize_tree: g = clearance - margin >= 0 for every pair
    KinematicTree checks, in every configuration (default: the current one).

    Every pair within `cutoff` (default DEFAULT_CUTOFF_RADII * r, 0.5r) of
    the margin is reported; most farther ones are skipped (none overlaps), so
    the number of rows changes as the tree moves.  With
    ignoreInitialOverlaps, pairs that overlap (clearance < 0) in the initial
    tree are left out in that configuration, as the PSO optimizer tolerates
    collisions a tree already had; otherwise the optimizer tries to separate
    them.  flatEnds, trueDistance: see optimizeTreeLength.

    riskyOnly: measure (and report) only the pairs whose bounding boxes have
    come near enough for the tubes to overlap (tubeClearance.RiskySet, kept in
    inequality.risky).  The function then depends on the states it was given
    before, not on q alone: use one for one run, and riskyCheckpoint(inequality)
    as one of the run's stopping rules, so that its checkpoints keep the set.

    allSpots (default True): a pair that comes within the cutoff in several
    separate places has a row for each (evaluate(spots=...)), the lowest of
    every pair first, then the others; False: only the closest place.

    Returns (inequality, clearance): the function to pass to
    optimize_tree, and the TreeClearance it evaluates."""
    from tubeClearance import RiskySet, buildTreeClearance  # (tubeClearance imports this module)
    clearance, model, _ = buildTreeClearance(tree, configurations, spacing, rootOnAxis, flatEnds, trueDistance)
    cutoff = DEFAULT_CUTOFF_RADII * tree.r if cutoff is None else cutoff
    initial = clearance.evaluate()
    ignore = (initial.clearance < 0) if ignoreInitialOverlaps else np.zeros_like(initial.clearance, dtype=bool)
    risky = RiskySet(tree.r, initial.clearance.shape) if riskyOnly else None

    def inequality(optimizerModel):
        result = clearance.evaluate(optimizerModel.get_q(), cutoff=margin + cutoff, risky=risky,
                                    spots=margin + cutoff if allSpots else None)
        rows = np.isfinite(result.clearance) & ~ignore
        g, dg = result.clearance[rows] - margin, result.gradient[rows]
        if allSpots:
            more = ~ignore[result.spots.configuration, result.spots.pair]
            g = np.concatenate([g, result.spots.clearance[more] - margin])
            dg = np.concatenate([dg, result.spots.gradient[more]])
        return g, dg
    inequality.risky = risky
    return inequality, clearance


def withoutPassingThrough(clearance, r: float):
    """An accept_step for dubins_gd (optimizeTreeLength's noPassThrough): False
    for a step between two states (q_before, q_after) in which two parts of a
    pair move PASS_THROUGH_RADII r or more relative to each other in some
    configuration, bounded by the sum of how far any sample of each moves."""
    pairs = np.array(clearance.pairs)
    last = {}

    def points(q):
        key = q.tobytes()
        if key not in last:
            found = clearance.samplePoints(q, byObject=True)
            if len(last) > 1:                       # keep the state stepped from, and the last trial
                last.pop(next(iter(last)))
            last[key] = found
        return last[key]

    def accept(before, after):
        if not len(pairs):
            return True
        for A, B in zip(points(before), points(after)):
            moved = np.array([np.linalg.norm(b - a, axis=1).max() if len(a) else 0. for a, b in zip(A, B)])
            if (moved[pairs[:, 0]] + moved[pairs[:, 1]]).max() >= PASS_THROUGH_RADII * r:
                return False
        return True
    return accept


class _RiskyCheckpoint:
    """A Custom stopping rule's checker that never stops the run: it puts a
    risky set in the run's checkpoints."""

    def __init__(self, risky):
        self.risky = risky

    def __call__(self, state):
        return None

    def get_state(self):
        return self.risky.getState()

    def set_state(self, state):
        self.risky.setState(state)


def riskyCheckpoint(inequality) -> Custom:
    """The stopping rule that checkpoints inequality.risky (see clearanceInequality)."""
    return Custom(lambda: _RiskyCheckpoint(inequality.risky), name='riskySet')


@dataclass
class CollisionFreeSearch:
    """What searchCollisionFree found along a length-only run's recorded
    states: index (into result.q_history) and q of the collision-free state
    chosen (None if the first recorded state already collides), its length,
    the number of states and of clearance evaluations, the length-only run
    itself, and for search='periodic' the states checked on the schedule
    (before the final binary search) and how many single steps could move a
    point farther than `travel` on their own (no schedule can guard those)."""
    index: Optional[int]
    q: Optional[np.ndarray]
    length: float
    states: int
    evaluations: int
    lengthRun: TreeRun
    checked: list = field(default_factory=list)
    unguardedSteps: int = 0


def searchCollisionFree(lengthRun: TreeRun, inequality, inequalityTol: float = 1e-4,
                        search: str = 'binary', clearance=None, checkEvery='auto',
                        travel: Optional[float] = None, schedule: Optional['PeriodicSchedule'] = None,
                        constraintTol: float = 1e-4) -> CollisionFreeSearch:
    """Search a length-only run's recorded states (result.q_history, on the
    model of the same tree) for a collision-free one: every clearance - margin
    (inequality, as clearanceInequality gives it) >= -inequalityTol, and the
    node conditions met to constraintTol (optimize_tree's constraint_tol,
    1e-4) as recorded.

    search='binary': if the final state collides, a collision-free state
    followed by a colliding one, anywhere (the first recorded state must be
    collision-free).  'periodic': forward along the descent, checking only
    some states, then a binary search between the last collision-free check
    and the first colliding one, for the first collision of the descent
    (if the first state collides, from the first collision-free check on).
    checkEvery=N checks every N-th state; checkEvery='auto' checks before
    any point of the tree could have moved more than `travel` (default 2r;
    it needs clearance, the TreeClearance the inequality evaluates) since the
    last check: two tubes of radius r must move 4r relative to each other to
    pass through each other from collision-free to collision-free, so with
    every point moving less than 2r between checks, no tube passes through
    another unseen.  The motion is measured: the largest motion of any
    sample point, in any configuration, between consecutive states
    (TreeClearance.samplePoints, 4-15 ms a state), summed since the last
    check.  (A bound from the change in q alone, |dq| for sliding variables
    and |dq| times the tree's extent for turning ones, was 33-98 times the
    measured motion.)  A single step that moves a point farther than
    `travel` cannot be guarded; they are counted (unguardedSteps).

    schedule (periodic only): the PeriodicSchedule that already walked part
    of this run, as the stopping rule stopAtFirstCollision leaves it after
    stopping the length-only run at its first collision (or after the run
    ended without one): the walk continues from where it stopped, with no
    state checked twice.  The walk is the same either way, so the result is
    the same as for the whole run."""
    if search not in ('binary', 'periodic'):
        raise ValueError(f"search must be 'binary' or 'periodic', got {search!r}")
    if search == 'periodic' and checkEvery == 'auto' and clearance is None and schedule is None:
        raise ValueError("search='periodic' with checkEvery='auto' needs the TreeClearance (clearance=)")
    r = lengthRun.result
    candidates = [k for k, e in enumerate(r.constraint_error_history) if e < constraintTol]
    model = _QModel(len(r.q_final))
    evaluations = 0

    def collisionFree(k):
        nonlocal evaluations
        evaluations += 1
        model.q = r.q_history[k]
        g, _ = inequality(model)
        return not np.any(g < -inequalityTol)

    def found(k, walk=None):
        return CollisionFreeSearch(k, None if k is None else np.array(r.q_history[k]),
                                   np.nan if k is None else r.path_length_history[k],
                                   len(r.q_history), evaluations + (walk.evaluations if walk else 0), lengthRun,
                                   list(walk.checked) if walk else [], walk.unguarded if walk else 0)

    def bisect(lo, hi, walk=None):                  # candidates[lo] free, candidates[hi] colliding
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if collisionFree(candidates[mid]):
                lo = mid
            else:
                hi = mid
        return found(candidates[lo], walk)

    if not candidates:
        return found(None)
    if search == 'periodic':
        walk = schedule if schedule is not None else PeriodicSchedule(inequality, inequalityTol, clearance,
                                                                      checkEvery, travel)
        for pos, k in enumerate(candidates):
            if pos < len(walk.candidates):          # walked already (while the run went)
                if walk.candidates[pos] != k:
                    raise ValueError("the schedule walked other states than this run's")
                continue
            if walk.feed(k, r.q_history[k]):
                break
        walk.finish()
        if walk.result[0] == 'bisect':
            return bisect(walk.result[1], walk.result[2], walk)
        return found(walk.result[1], walk)
    if collisionFree(candidates[-1]):
        return found(candidates[-1])
    if not collisionFree(candidates[0]):
        return found(None)
    return bisect(0, len(candidates) - 1)


class PeriodicSchedule:
    """The periodic search's walk along a descent (see searchCollisionFree),
    fed its recorded states one at a time, so that it can go along with the
    run (stopAtFirstCollision) as well as after it.

    feed(k, q) adds recorded state k (one that meets the node conditions)
    and returns True once the walk is decided: a check collides after a
    collision-free one, so the first collision lies between the last two
    checks (result = ('bisect', lo, hi), positions in `candidates`; the
    binary search between them needs the run's recorded states, and is done
    by searchCollisionFree).  finish() decides at the end of the states
    (result = ('found', k or None)).  A start that collides (the tree as
    given) is passed over: the walk continues until a check is
    collision-free.

    The checks: with checkEvery='auto', at the state before the one whose
    motion would take the motion summed since the last check past `travel`
    (so a check can be one state late, and the state it checks is kept), and
    at the end; with checkEvery=N, every N-th state and the end."""

    def __init__(self, inequality, inequalityTol, clearance, checkEvery='auto', travel=None):
        self.inequality, self.inequalityTol, self.clearance = inequality, inequalityTol, clearance
        self.checkEvery = checkEvery
        self.auto = checkEvery == 'auto'
        if self.auto:
            radius = max(obj.radius for obj in clearance.objects)
            self.limit = 2 * radius if travel is None else travel
        self.model = None
        self.candidates = []            # recorded state indices fed so far
        self.checked = []               # those checked
        self.evaluations = 0
        self.unguarded = 0
        self.seeking = False            # no collision-free check yet
        self.last = 0                   # position (in candidates) of the last check
        self.moved = 0.0                # motion summed since then
        self.checkedLast = False        # the latest feed checked the state before it
        self.lastFree = None
        self.points = None
        self.previousQ = None
        self.result = None

    def getState(self) -> dict:
        """The walk's state (plain values), for a checkpoint."""
        return copy.deepcopy({k: getattr(self, k) for k in (
            'candidates', 'checked', 'evaluations', 'unguarded', 'seeking', 'last', 'moved', 'checkedLast',
            'lastFree', 'points', 'previousQ', 'result')})

    def setState(self, state: dict) -> None:
        for k, v in copy.deepcopy(state).items():
            setattr(self, k, v)

    def _free(self, q) -> bool:
        self.evaluations += 1
        if self.model is None:
            self.model = _QModel(len(q))
        self.model.q = q
        g, _ = self.inequality(self.model)
        return not np.any(g < -self.inequalityTol)

    def _check(self, c, q):
        self.checked.append(self.candidates[c])
        free = self._free(q)
        self.lastFree = free
        if not free and not self.seeking:
            self.result = ('bisect', self.last, c)
            return
        self.seeking = self.seeking and not free
        self.last = c

    def feed(self, k: int, q) -> bool:
        if self.result is not None:
            return True
        q = np.array(q, dtype=float)
        self.candidates.append(k)
        i = len(self.candidates) - 1
        self.checkedLast = False
        if i == 0:
            self.checked.append(k)
            self.lastFree = self._free(q)
            self.seeking = not self.lastFree
            if self.auto:
                self.points = self.clearance.samplePoints(q)
        elif self.auto:
            points = self.clearance.samplePoints(q)
            step = float(np.linalg.norm(points - self.points, axis=1).max())
            self.points = points
            if step > self.limit:
                self.unguarded += 1
            if self.moved + step > self.limit and i - 1 > self.last:
                self._check(i - 1, self.previousQ)  # before the motion passes the limit
                self.checkedLast = True
                self.moved = step                   # the motion since that check
            else:
                self.moved += step
        elif i == self.last + self.checkEvery:
            self._check(i, q)
        self.previousQ = q
        return self.result is not None

    def finish(self) -> None:
        """Decide at the end of the states (if feed has not)."""
        if self.result is not None:
            return
        n = len(self.candidates)
        if n == 0:
            self.result = ('found', None)
            return
        if n == 1 or (self.auto and self.checkedLast):
            self.result = ('found', None if self.seeking else self.candidates[self.last])
            return
        if self.last != n - 1:
            self._check(n - 1, self.previousQ)      # the end
            if self.result is not None:
                return
        self.result = ('found', self.candidates[n - 1] if self.lastFree else None)


class _StopAtFirstCollision:
    """The stopping rule's checker (stopAtFirstCollision): feeds each recorded
    state that meets the node conditions to a PeriodicSchedule, and stops
    the run once the walk is decided.  The outer iteration's state is the
    run's latest recorded one (q_history[k], k counted here)."""

    def __init__(self, schedule: PeriodicSchedule):
        self.schedule = schedule
        self.calls = 0

    def __call__(self, state):
        k = self.calls
        self.calls += 1
        if state.feasible and self.schedule.feed(k, state.q):
            return Stop(f"stopped at the descent's first collision (between recorded states "
                        f"{self.schedule.candidates[self.schedule.result[1]]} and "
                        f"{self.schedule.candidates[self.schedule.result[2]]}; stopAtFirstCollision)",
                        restore_best=False, converged=False)
        return None

    def get_state(self):
        return dict(calls=self.calls, schedule=self.schedule.getState())

    def set_state(self, state):
        self.calls = state['calls']
        self.schedule.setState(state['schedule'])


def stopAtFirstCollision(inequality, inequalityTol, clearance, checkEvery='auto', travel=None):
    """A dubins_gd Custom stopping rule that stops a length-only run at its
    first collision, as the periodic search would find it afterwards (see
    PeriodicSchedule).  Returns (rule, schedules): schedules[-1] is the
    latest run's PeriodicSchedule, to pass to searchCollisionFree."""
    schedules = []

    def make():
        schedules.append(PeriodicSchedule(inequality, inequalityTol, clearance, checkEvery, travel))
        return _StopAtFirstCollision(schedules[-1])
    label = f"stopAtFirstCollision(checkEvery={checkEvery}, travel={travel}, tol={inequalityTol:g})"
    return Custom(make, label), schedules


class _QModel:
    """Stands in for the optimizer's TreeModel where clearanceInequality's
    function only needs get_q (it evaluates on its own model)."""

    def __init__(self, n):
        self.q = np.zeros(n)
        self.n_total = n

    def get_q(self):
        return self.q


def clearanceErrorBudget(r: float, spacing: float, inequalityTol: float, margin: float,
                         contactTolerance: float, finalTol: float = 1e-5) -> dict:
    """How far a collision-avoiding result's true overlap can exceed what the
    optimizer accepted, against what KinematicTree counts as contact (round
    ends; all lengths absolute):

    - chord: the clearance measures arcs by their chords (sample spacing h,
      arc radius = the Dubins radius r): up to the sagitta r - sqrt(r^2 -
      h^2/4) ~ h^2 / (8 r) optimistic;
    - parallel: along nearly parallel tubes the closest samples can be far
      from the closest points (the search then looks in the wrong place),
      by at most the samples' misalignment, h^2 / (8 D) with D = 2r at contact;
    - accepted: the optimizer accepts clearance - margin >= -inequality_tol,
      i.e. overlaps up to inequality_tol - margin;
    - rebuild: the KinematicTree rebuilt from the final state differs by
      about final_tol.

    ok: their sum is at most contactTolerance (KinematicTree's
    CONTACT_TOLERANCE times r).  exactContacts: margin <= inequality_tol, so
    exact contacts (a U-turn: an arc of pi laying a link alongside its
    parent joint, clearance 0) are feasible.  The budget also covers flat
    end caps (flatEnds): their values are exact distances to the true arcs,
    straights and end discs (flatEndDistance), without the chord and parallel
    terms, and otherwise the round clearance is used."""
    chord = r - np.sqrt(max(r ** 2 - spacing ** 2 / 4, 0.0))      # the sagitta, ~ h^2 / (8r)
    parallel = spacing ** 2 / (16 * r)
    accepted = inequalityTol - margin
    total = chord + parallel + accepted + finalTol
    return dict(chord=chord, parallel=parallel, accepted=accepted, rebuild=finalTol, total=total,
                allowed=contactTolerance, ok=total <= contactTolerance, exactContacts=margin <= inequalityTol)


def largestValidSpacing(r: float, inequalityTol: float, margin: float, contactTolerance: float,
                        finalTol: float = 1e-5) -> Optional[float]:
    """The largest sample spacing clearanceErrorBudget accepts, h_max =
    sqrt((contactTolerance - (inequalityTol - margin) - finalTol) / (3 /
    (16 r))) with the sagitta approximated by h^2 / (8 r) (None if no spacing
    does: the other terms already exceed the contact tolerance)."""
    room = contactTolerance - (inequalityTol - margin) - finalTol
    return float(np.sqrt(room / (3 / (16 * r)))) if room > 0 else None


def defaultSpacing(r: float, inequalityTol: float, margin: float, contactTolerance: float,
                   finalTol: float = 1e-5) -> Optional[float]:
    """optimizeTreeLength's default sample spacing: r / N for the smallest
    whole N with r / N <= largestValidSpacing, checked against the budget
    with the exact sagitta (N raised until it passes), so the spacing is a
    readable fraction of r with some slack, not the boundary value itself.
    r/20 for CONTACT_TOLERANCE 6e-4, inequality_tol 1e-4, margin 0.  None if
    no spacing satisfies the budget."""
    largest = largestValidSpacing(r, inequalityTol, margin, contactTolerance, finalTol)
    if largest is None:
        return None
    N = int(np.ceil(r / largest))
    while not clearanceErrorBudget(r, r / N, inequalityTol, margin, contactTolerance, finalTol)['ok']:
        N += 1
    return r / N


def _budgetWarnings(budget: dict, spacing: float, r: float, actual: bool = False,
                    marginGiven: bool = True) -> list:
    out = []
    if not budget['ok']:
        what = "the largest spacing of the final state's samples" if actual else "spacing"
        out.append(f"clearance error budget exceeded: {what} {spacing / r:.3g} r gives chord {budget['chord'] / r:.1e} r "
                   f"+ parallel {budget['parallel'] / r:.1e} r + accepted overlap {budget['accepted'] / r:.1e} r + "
                   f"rebuild {budget['rebuild'] / r:.1e} r = {budget['total'] / r:.1e} r > contact tolerance "
                   f"{budget['allowed'] / r:.1e} r: a result the optimizer accepts may collide by KinematicTree's check")
    if not actual and marginGiven and not budget['exactContacts']:
        out.append("margin > inequality_tol: exact contacts (a link's U-turn alongside its parent joint) are infeasible")
    return out


DEFAULT_MARGIN_RADII = 0.0        # optimizeTreeLength's default clearance margin, in units of r
DEFAULT_CUTOFF_RADII = 0.5        # collision-avoiding runs measure pairs within this of the margin, in units of r (2 before 2026-12-24)
# stopping rules of the collision-avoiding runs; the gradient tolerance (3e-3, as in DEFAULT_STOPPING, before
# 2026-12-24) trades steps against stopping at saddles (toleranceStudy.py)
DEFAULT_AVOID_STOPPING = (Patience(rtol=1e-6), ProjectedGradient(5e-3))
DEFAULT_FEASIBLE_WITHIN = 20      # outer steps a collision-avoiding run may take to become feasible
DEFAULT_MAX_VIOLATION_RADII = 0.01   # optimizeTreeLength's default max_inequality_violation, in units of r


COLLISION_CHECKS = ('adaptive', 'always', 'never', 'staged', 'binary')   # or an int N: every N-th state


def stageName(collisionCheck) -> str:
    """The name a collisionCheck value gives its run (run.strategy, the
    record's stage folder): the value itself, or 'everyN' for an int N."""
    return f"every{collisionCheck}" if isinstance(collisionCheck, int) else collisionCheck


def legacyCollisionCheck(arguments: dict):
    """The collisionCheck equivalent to a call recorded before 2026-12-23
    with avoidCollisions, start, search, checkEvery (and stopAtCollision,
    which did not change the result); None where there is none
    (search='linear')."""
    if 'collisionCheck' in arguments:
        return arguments['collisionCheck']
    if not arguments.get('avoidCollisions', False):
        return 'never'
    start = arguments.get('start', 'tree')
    if start == 'tree':
        return 'always'
    if start == 'auto':
        return 'staged'
    search = arguments.get('search', 'binary')
    if search == 'binary':
        return 'binary'
    if search == 'periodic':
        every = arguments.get('checkEvery', 'auto')
        return 'adaptive' if every == 'auto' else every
    return None


VALID_CONDITION_ERROR = 1e-4      # lastValidState: largest node condition error norm of a valid tree
# noPassThrough: tubes of radius r must move 4r relative to each other to pass
# through one another; less what a point between two samples can move further
PASS_THROUGH_RADII = 3.99
VALID_LENGTH_RTOL = 1e-6          # ... and how much longer than the start it may be (relative)


def countCollisions(tree: KinematicTree, configurations: list) -> list:
    """KinematicTree.detectCollisions in each configuration."""
    counts = []
    for configuration in configurations:
        moved = copy.deepcopy(tree)
        moved.setConfiguration(list(configuration))
        counts.append(moved.detectCollisions())
    return counts


def lastValidState(tree: KinematicTree, result: KinematicTree, run: TreeRun, sources: list, configurations: list,
                   rootOnAxis: bool = True) -> KinematicTree:
    """optimizeTreeLength's fallback (keepValid): `result` if it is valid, else
    a valid tree from an earlier state, else a copy of `tree` if that is valid,
    else `result` after all (None if it could not be built or checked).  Valid: no collisions in any configuration, node
    condition error at most VALID_CONDITION_ERROR, and no longer than `tree`.

    sources: (pathTree, optimize_tree arguments, OptimizeResult, last index or
    None) of each run to look in, in that order.  From its last recorded state
    that is feasible by its own histories, go back 1, 2, 4, ... states to one
    that is valid once finished by the optimizer's final pass, then bisect
    toward the last one that was not.  (Validity need not be monotone along a
    run, so this is not always the latest valid state; what is returned has
    been checked.)

    On a fallback, run.tree_after, run.collisions and run.result (q_final,
    length, message) become those of the tree returned, and run.fallback
    says where it is from: dict(source: index in sources or 'start', state)."""
    startPath = toPathTree(tree, rootOnAxis)
    limit = startPath.edge_length() * (1 + VALID_LENGTH_RTOL)

    def fits(pathTree):
        return pathTree.condition_error_norm() <= VALID_CONDITION_ERROR and pathTree.edge_length() <= limit
    if result is not None and not any(run.collisions) and fits(run.tree_after):
        return result
    startCollisions = countCollisions(tree, configurations)
    if any(startCollisions):                    # nothing to preserve: a longer result may be the repair's price
        limit = np.inf
        if result is not None and not any(run.collisions) and fits(run.tree_after):
            return result

    def attempt(source, k):
        """(tree, TreeRun, collisions) of state k of the source if valid, else None."""
        pathTree, kwargs, recorded, _ = sources[source]
        options = {**kwargs, 'max_iter_before_final_pass': 0}
        try:
            finished = optimize_tree(pathTree, q_initial=recorded.q_history[k], **options)
            if not fits(finished.tree_after):
                return None
            candidate = fromPathTree(tree, finished.tree_after)
            collisions = countCollisions(candidate, configurations)
        except Exception:                           # a link that cannot be built, a failed factorization
            return None
        return None if any(collisions) else (candidate, finished, collisions)

    def replace(candidate, pathTree, q, collisions, fallback, note):
        why = ("it cannot be rebuilt or checked" if result is None else
               f"collisions {run.collisions}" if any(run.collisions) else "node condition or length")
        run.tree_after, run.collisions, run.fallback = pathTree, collisions, fallback
        run.result = dataclasses.replace(run.result, q_final=q, path_length_final=pathTree.edge_length(),
                                         message=f"{run.result.message}; result not valid ({why}): returned {note}")
        warnings.warn(f"optimizeTreeLength: {run.result.message}", RuntimeWarning, stacklevel=3)
        return candidate

    for source, (_, kwargs, recorded, last) in enumerate(sources):
        n = len(recorded.alpha_history) + 1 if last is None else last + 1       # (without the final pass)
        e = np.array(recorded.constraint_error_history[:n])
        g = np.array(recorded.inequality_min_history[:n], dtype=float)
        states = np.nonzero((e < kwargs.get('constraint_tol', 1e-4)) & ~(g < -kwargs.get('inequality_tol', 1e-4)))[0]
        bad, back, found = len(states), 1, None
        while bad > 0:
            i = max(len(states) - back, 0)
            found = attempt(source, states[i])
            if found is not None:
                break
            bad, back = i, 2 * back
        if found is None:
            continue
        good = i
        while bad - good > 1:
            middle = (good + bad) // 2
            better = attempt(source, states[middle])
            if better is None:
                bad = middle
            else:
                good, found = middle, better
        candidate, finished, collisions = found
        k = int(states[good])
        return replace(candidate, finished.tree_after, finished.result.q_final, collisions,
                       dict(source=source, state=k), f"state {k} of {'the run' if source == 0 else 'the length-only run'}")
    if any(startCollisions):
        return result
    startPath = startPath.copy().resolve_targets()
    return replace(copy.deepcopy(tree), startPath, TreeModel(startPath.copy()).get_q(), startCollisions,
                   dict(source='start', state=0), "the tree as given")


def optimizeTreeLength(tree: KinematicTree, rootOnAxis: bool = True, collisionCheck='adaptive',
                       configurations: Optional[list] = None, margin: Optional[float] = None,
                       cutoff: Optional[float] = None, spacing: Optional[float] = None,
                       ignoreInitialOverlaps: bool = False, verifyFinal: Optional[bool] = None,
                       flatEnds: bool = True, trueDistance: bool = False, record=True, checkpointEvery: Optional[int] = None,
                       avoidStopping: Optional[tuple] = None, riskyOnly: bool = False,
                       keepValid: bool = True, allSpots: bool = True, noPassThrough: bool = False,
                       **optimizeKwargs) -> tuple[KinematicTree, TreeRun]:
    """Minimize the total link length of a copy of `tree` with
    dubins_gd.optimize_tree (keyword arguments are passed on to it), keeping
    every joint on its axis of motion and, unless collisionCheck='never',
    the tubes from overlapping.  Returns the optimized copy and the run whose
    result it is (run.tree_after is the optimized PathTree,
    run.result.message says why it stopped).

    collisionCheck: how collisions are avoided.
    - 'adaptive' (default): optimize for length alone, checking the
      clearance along the descent as it goes, before any point of the tree
      could have moved 2r since the last check (two tubes of radius r must
      move 4r relative to each other to pass through each other unseen); at
      the first check that collides, the length-only run stops (a dubins_gd
      Custom stopping rule, stopAtFirstCollision), a binary search back to
      the last check finds the descent's first collision, and the
      collision-avoiding run starts from the state before it.  That state is
      usually far shorter than the tree, and collision-free, so the run need
      not separate tubes that pass through each other.  If the length-only
      descent never collides, the run starts from its end.
    - an int N: the same, checking every N-th recorded state instead.
    - 'always': the collision-avoiding run from the tree as given.
    - 'staged': length-only to the end, then the collision-avoiding run from
      its result rebuilt as a tree ('twoStage'; it separates overlapping
      tubes when they do not pass through each other); if that gives up (not
      converged), the adaptive search along the same length-only run and the
      run from the state it finds.  Two-stage is the shortest whenever it
      works, which depends on the tree.
    - 'binary': length-only to the end; if its result collides, a binary
      search of its states for a collision-free one followed by a colliding
      one (about log2(states) clearance evaluations), and the run from it.
      Collisions need not come and go only once along a descent, so this
      finds a boundary, not necessarily the first collision.
    - 'never': length only; the result may collide.
    When a search finds no collision-free state (the first one collides),
    the run starts from the tree.  run.strategy names the run whose result
    is returned ('adaptive', 'everyN', 'binary', 'twoStage', 'always' or
    'never'; also its record's stage folder), run.attempts every
    collision-avoiding run made as (strategy, message, link length), and
    run.search what the search found (searchCollisionFree; its lengthRun is
    the length-only run, stopped early for 'adaptive' and N).

    The collision constraints: clearance >= margin in every configuration
    given (default: the current one), as inequality constraints
    (clearanceInequality; cutoff, spacing and ignoreInitialOverlaps go to it).
    - margin defaults to DEFAULT_MARGIN_RADII * r (0), so exact contacts (a
      link's U-turn alongside its parent joint, clearance 0) are feasible
      (any margin <= inequality_tol is);
    - cutoff defaults to DEFAULT_CUTOFF_RADII * r (0.5r): pairs farther than
      that from the margin, which cannot overlap, may be skipped;
    - spacing defaults to defaultSpacing: the sample spacing for which the
      clearance error budget (clearanceErrorBudget: chord and near-parallel
      sampling errors, the overlap the optimizer accepts, the rebuild) fits
      within KinematicTree's CONTACT_TOLERANCE, so a result the optimizer
      accepts passes KinematicTree's check (r/20 at the defaults).  The budget
      is checked before the run (with a given spacing too) and after it, with
      the largest spacing in the final state (run.clearanceBudget), with a
      warning if it fails;
    - avoidStopping, the collision-avoiding runs' stopping rules, defaults to
      DEFAULT_AVOID_STOPPING (projected gradient 5e-3; the length-only run
      keeps DEFAULT_STOPPING's 3e-3) plus
      FeasibleWithin(DEFAULT_FEASIBLE_WITHIN): a start that cannot be made
      collision-free (tubes passing through each other) is given up after 20
      outer steps instead of Patience's 200 (run.result.converged is False).
      FeasibleWithin(DEFAULT_FEASIBLE_WITHIN) is added to an avoidStopping
      that has no FeasibleWithin.  Passing stopping replaces the rules of
      every run, the length-only one included (avoidStopping, if also given,
      still sets the collision-avoiding runs');
    - max_inequality_violation defaults to DEFAULT_MAX_VIOLATION_RADII r
      (0.01 r): an outer step that leaves two tubes overlapping by more is
      halved (up to 8 times).  This keeps a step from carrying one tube
      through another, and from overshooting a curved contact: the step
      keeps an active contact tangent to first order, and where the
      clearance curves away along it (seed108: -0.036 r over a full step)
      the inner loop's repair would give back the length the step gained,
      stalling the run.  (r/2 before 2026-12-22.)

    flatEnds (default True since 2026-12-22): measure clearances with flat
    ends, as KinematicTree.collision does (tubeClearance.TreeClearance).
    False: treat tubes as round-ended, which is conservative next to flat
    ends.  On 25 random trees with collisionCheck='staged', flat ends were
    never longer, 6.8% shorter in total and always valid, at a median 1.5x
    the time.

    trueDistance (with flatEnds; default False): measure by the true distance
    between the flat-ended parts, which lets parts touch end to end, as
    KinematicTree.collision's exemption for them does
    (tubeClearance.TreeClearance).

    riskyOnly (default False): the collision-avoiding runs measure only the
    pairs whose bounding boxes have come near enough for the tubes to overlap,
    instead of every pair within the cutoff (clearanceInequality).  A step
    sees a pair only once it is in that set; one that enters already
    overlapping by more than max_inequality_violation has the step halved.

    allSpots (default True): the optimizer sees every separate place where a
    pair of parts comes within the cutoff, not only its closest one
    (clearanceInequality).  With one place per pair, a step kept clear of it
    can run into the other, so that where a pair touches in two places the
    run can creep, halving every step.

    keepValid (default True; not for collisionCheck='never'): if the tree
    given is valid (no collisions by detectCollisions in the configurations
    given), so is the result, and it is no longer (to VALID_LENGTH_RTOL):
    - the collision-avoiding runs use dubins_gd's keep_feasible: a step is
      accepted only if the state after its repair meets the node conditions
      and has no overlap, else the run goes back and halves it;
    - verifyFinal's check decides: a result that collides, misses a node
      condition by more than VALID_CONDITION_ERROR or is longer than the tree
      is replaced by a late state of the run that passes the same checks, and
      if there is none by the tree itself (lastValidState; run.fallback says
      which, None normally; run.fallbackSeconds).  With verifyFinal=False
      this part is left out.
    - an exception does not lose the run, with a warning that shows it: during
      a collision-avoiding run NewGD ends it at the shortest feasible state
      (run.result.error); a length-only run that fails is left out, and the
      collision-avoiding run starts from the tree as given; if the result cannot
      be rebuilt or checked, an earlier valid state is returned as above.
      (Unusable arguments still raise, as does a tree given that is not valid.)
    It says nothing of configurations not given, nor of the states between two
    recorded ones (tubes could pass through each other from one valid state to
    the next; see noPassThrough).

    noPassThrough (default False; needs keepValid, and collisionCheck='adaptive'
    or 'always'): refuse (and halve) a step of the collision-avoiding run in
    which two parts could move PASS_THROUGH_RADII r relative to each other in
    some configuration.  Two tubes of radius r with no overlap before and after
    a step must move 4r to have changed sides, so no tube passes through
    another between two states of the run.  ('adaptive' checks its length-only
    descent that often anyway; the other schedules run it to the end.)  This
    keeps the arrangement of the tubes, not the local minimum a perfectly smooth
    descent would reach: shorter steps than this can lead to another one.
    In the 144,584 steps measured on 2026-12-25 the largest motion was 1.03 r,
    so it would have changed nothing there.

    verifyFinal (default: True unless collisionCheck='never'): run
    KinematicTree's own detectCollisions once on the result in every
    configuration (about 0.2-0.4 s each), as an independent check; the
    counts are run.collisions (one per configuration), with a warning if any
    is nonzero.  Its time is run.verifySeconds (wall), which timings leave
    out, as they do recording.

    The iteration budget max_iter_before_final_pass defaults to 50000, as in
    NewGD's sweeps (experiments.BASE_KWARGS), rather than optimize_tree's
    500, which stops random 5-7 joint trees well before they converge.

    record (default True): record the call and each optimize_tree run in it
    (runRecord.py) in a new directory under runRecord.DEFAULT_RECORD_ROOT
    (save/runs, or $KINEGAMI_RUN_DIR), or in the directory record names: if
    that directory already holds a record of this call, finished runs are
    loaded and a stopped one resumes from its last checkpoint
    (runRecord.resumeRun does this).  False: no record.  checkpointEvery: a
    checkpoint of the optimizer's state every this many outer steps
    (default runRecord.DEFAULT_CHECKPOINT_EVERY); each step's history is
    recorded regardless.  run.record is the directory (None without one);
    run.recordingSeconds / recordingCpuSeconds the time spent recording,
    which run.cpu_seconds leaves out.  Scripts that time a call on the wall
    clock subtract run.recordingSeconds and run.verifySeconds."""
    from runRecord import RecordMismatch            # (runRecord imports this module)
    optimizeKwargs.setdefault('max_iter_before_final_pass', 50000)
    periodic = isinstance(collisionCheck, int) and not isinstance(collisionCheck, bool)
    if periodic and collisionCheck < 1 or not periodic and collisionCheck not in COLLISION_CHECKS:
        raise ValueError(f"collisionCheck must be one of {', '.join(map(repr, COLLISION_CHECKS))} "
                         f"or a positive int, got {collisionCheck!r}")
    avoid = collisionCheck != 'never'
    if verifyFinal is None:
        verifyFinal = avoid
    if configurations is None:
        configurations = [[joint.state for joint in tree.Joints]]
    if avoid and cutoff is None:                    # (resolved here so that the record states it)
        cutoff = DEFAULT_CUTOFF_RADII * tree.r
    if avoid and avoidStopping is None and 'stopping' not in optimizeKwargs:
        avoidStopping = DEFAULT_AVOID_STOPPING
    recorder = None
    # options added since records exist: in the record only if set, so that
    # earlier records still match their call
    added = {} if avoidStopping is None else dict(avoidStopping=tuple(avoidStopping))
    if riskyOnly:
        added['riskyOnly'] = True
    allSpots = allSpots and avoid
    if allSpots:
        added['allSpots'] = True
    keepValid = keepValid and avoid
    if keepValid:
        added['keepValid'] = True
    if noPassThrough:
        if not keepValid or collisionCheck not in ('adaptive', 'always'):
            raise ValueError("noPassThrough needs keepValid=True and collisionCheck='adaptive' or 'always'")
        added['noPassThrough'] = True
    if record:
        from runRecord import Recorder, newRecordDirectory
        recorder = Recorder(newRecordDirectory() if record is True else record, checkpointEvery)
        recorder.saveCall(dict(tree=tree, rootOnAxis=rootOnAxis, collisionCheck=collisionCheck,
                               configurations=configurations, margin=margin, cutoff=cutoff, spacing=spacing,
                               ignoreInitialOverlaps=ignoreInitialOverlaps, verifyFinal=verifyFinal,
                               flatEnds=flatEnds, trueDistance=trueDistance, **added,
                               optimizeKwargs=dict(optimizeKwargs)))

    # A q_initial passed through optimizeKwargs is in the layout of `tree`'s own
    # model, so it starts the runs that start from `tree` (lengthOnly, always,
    # never), not two-stage (a rebuilt tree) or the run from a searched state.
    givenStart = optimizeKwargs.pop('q_initial', None)

    def runStage(name, startTree, stagePathTree, kwargs, q_initial=None, clearanceOptions=None):
        if q_initial is None and startTree is tree:
            q_initial = givenStart
        if recorder is None:
            return optimize_tree(stagePathTree, q_initial=q_initial, **kwargs)
        return recorder.stage(name, startTree, rootOnAxis, stagePathTree, kwargs, q_initial, clearanceOptions)

    def failed(what, error, then):
        warnings.warn(f"optimizeTreeLength: {what} failed; {then}\n" + ''.join(traceback.format_exception(error)),
                      RuntimeWarning, stacklevel=3)

    pathTree = toPathTree(tree, rootOnAxis)
    searchInfo = None
    if avoid:
        marginGiven = margin is not None
        margin = DEFAULT_MARGIN_RADII * tree.r if margin is None else margin
        # the clearance error budget (clearanceErrorBudget), before and after
        budgetArgs = dict(r=tree.r, inequalityTol=optimizeKwargs.get('inequality_tol', 1e-4), margin=margin,
                          contactTolerance=tree.CONTACT_TOLERANCE * tree.r,
                          finalTol=optimizeKwargs.get('final_tol', 1e-5) or 0.0)
        if spacing is None:                         # derived from the budget (defaultSpacing)
            spacing = defaultSpacing(**budgetArgs)
            if spacing is None:
                spacing = tree.r / 20
                warnings.warn("optimizeTreeLength: no sample spacing satisfies the clearance error budget "
                              "(inequality_tol - margin + final_tol exceeds the contact tolerance); using r/20",
                              RuntimeWarning, stacklevel=2)
        nominal = spacing
        clearanceOptions = dict(configurations=configurations, margin=margin, cutoff=cutoff, spacing=spacing,
                                ignoreInitialOverlaps=ignoreInitialOverlaps, flatEnds=flatEnds, trueDistance=trueDistance,
                                **(dict(allSpots=True) if allSpots else {}))      # (recorded like `added`)
        inequality, clearance = clearanceInequality(tree, configurations, margin, cutoff, spacing,
                                                    ignoreInitialOverlaps, rootOnAxis, flatEnds, trueDistance,
                                                    allSpots=allSpots)
        for message in _budgetWarnings(clearanceErrorBudget(spacing=nominal, **budgetArgs), nominal, tree.r,
                                       marginGiven=marginGiven):
            warnings.warn(f"optimizeTreeLength: {message}", RuntimeWarning, stacklevel=2)
        runClearance = clearance                    # the clearance the returned run optimized against
        inequalityTol = optimizeKwargs.get('inequality_tol', 1e-4)
        constrained = dict(optimizeKwargs)
        constrained.setdefault('max_inequality_violation', DEFAULT_MAX_VIOLATION_RADII * tree.r)
        if keepValid:
            constrained.setdefault('keep_feasible', True)
        giveUp = (FeasibleWithin(DEFAULT_FEASIBLE_WITHIN),)
        if avoidStopping is not None:
            constrained['stopping'] = tuple(avoidStopping) + (
                () if any(isinstance(rule, FeasibleWithin) for rule in avoidStopping) else giveUp)

        def limited(kwargs, stageClearance):
            if noPassThrough:
                kwargs['accept_step'] = withoutPassingThrough(stageClearance, tree.r)
            return kwargs

        def avoiding(inequality, startTree, stageClearance):
            """The collision-avoiding run's arguments; with riskyOnly, with an
            inequality (and set) of its own."""
            if not riskyOnly:
                return limited({**constrained, 'inequality': inequality}, stageClearance), clearanceOptions, stageClearance
            own, ownClearance = clearanceInequality(startTree, configurations, margin, cutoff, spacing,
                                                    ignoreInitialOverlaps, rootOnAxis, flatEnds, trueDistance, True,
                                                    allSpots)
            return (limited({**constrained, 'inequality': own,
                             'stopping': tuple(constrained['stopping']) + (riskyCheckpoint(own),)}, ownClearance),
                    {**clearanceOptions, 'riskyOnly': True}, ownClearance)
        attempts = []                               # (strategy, message, link length) of each run
        run = None
        if collisionCheck != 'always':
            # the length-only run: stopped at its first collision for the
            # periodic checks ('adaptive', N), to the end otherwise
            schedule, lengthKwargs = None, optimizeKwargs
            checkEvery = collisionCheck if periodic else 'auto'
            if collisionCheck == 'adaptive' or periodic:
                rule, schedules = stopAtFirstCollision(inequality, inequalityTol, clearance, checkEvery)
                lengthKwargs = {**optimizeKwargs,
                                'stopping': (rule,) + tuple(optimizeKwargs.get('stopping', DEFAULT_STOPPING))}
            try:
                lengthRun = runStage('lengthOnly', tree, pathTree, lengthKwargs)
            except Exception as error:
                if not keepValid or isinstance(error, RecordMismatch):
                    raise
                failed('the length-only run', error, 'starting from the tree as given')
                lengthRun = None                    # (if the arguments are at fault, the next run raises again)
            if lengthKwargs is not optimizeKwargs and schedules:    # (none if loaded from its record)
                schedule = schedules[-1]
            if collisionCheck == 'staged' and lengthRun is not None:
                # two-stage: from the length-only result rebuilt as a tree (and
                # a clearance built on it: its model's node variables have
                # other anchors).  (From the length-only run's final state
                # instead, q_initial, seed1 ended at 20.853 rather than 20.533:
                # the rebuilt tree's edges and anchors are parameterized
                # afresh, and the optimizer takes another path.)
                try:
                    shortTree = fromPathTree(tree, lengthRun.tree_after)
                    shortInequality, shortClearance = clearanceInequality(shortTree, configurations, margin, cutoff,
                                                                          spacing, ignoreInitialOverlaps, rootOnAxis,
                                                                          flatEnds, trueDistance, allSpots=allSpots)
                    kwargs, options, runClearance = avoiding(shortInequality, shortTree, shortClearance)
                    run = runStage('twoStage', shortTree, toPathTree(shortTree, rootOnAxis), kwargs,
                                   clearanceOptions=options)
                    attempts.append(('twoStage', run.result.message, run.tree_after.edge_length()))
                except Exception as error:          # (the start may overlap, so NewGD need not have a state to keep)
                    if not keepValid or isinstance(error, RecordMismatch):
                        raise
                    failed("the two-stage run", error, 'falling back to the adaptive search')
                    attempts.append(('twoStage', f'{type(error).__name__}: {error}', float('nan')))
                if run is None or not run.result.converged and not run.result.message.startswith(STOPPED_FEASIBLE):
                    run, runClearance = None, clearance  # gave up: fall back to the adaptive search
            if run is None and lengthRun is not None:
                searched = 'adaptive' if collisionCheck == 'staged' else collisionCheck
                try:
                    searchInfo = searchCollisionFree(lengthRun, inequality, inequalityTol,
                                                     'binary' if searched == 'binary' else 'periodic',
                                                     clearance, checkEvery, schedule=schedule,
                                                     constraintTol=optimizeKwargs.get('constraint_tol', 1e-4))
                except Exception as error:
                    if not keepValid:
                        raise
                    failed('searching the length-only run', error, 'starting from the tree as given')
                if searchInfo is not None and searchInfo.index is not None:
                    kwargs, options, runClearance = avoiding(inequality, tree, clearance)
                    run = runStage(stageName(searched), tree, pathTree, kwargs, q_initial=searchInfo.q,
                                   clearanceOptions=options)
                    attempts.append((stageName(searched), run.result.message, run.tree_after.edge_length()))
        if run is None:                             # from the tree as given
            kwargs, options, runClearance = avoiding(inequality, tree, clearance)
            run = runStage('always', tree, pathTree, kwargs, clearanceOptions=options)
            attempts.append(('always', run.result.message, run.tree_after.edge_length()))
        run.strategy = attempts[-1][0]
        run.attempts = attempts
        # sample counts are fixed at the start: a straight that grew is sampled
        # more sparsely, which the budget must allow for too
        actual = runClearance.largestSpacing(run.result.q_final)
        run.clearanceBudget = clearanceErrorBudget(spacing=max(actual, nominal), **budgetArgs)
        run.clearanceBudget['spacing'] = max(actual, nominal)
        for message in _budgetWarnings(run.clearanceBudget, max(actual, nominal), tree.r, actual=True):
            warnings.warn(f"optimizeTreeLength: {message}", RuntimeWarning, stacklevel=2)
    else:
        run = runStage('never', tree, pathTree, optimizeKwargs)
        run.strategy, run.attempts = 'never', []
    run.collisionCheck = collisionCheck
    if searchInfo is not None:
        run.search = searchInfo
    run.verifySeconds, run.fallbackSeconds, run.fallback, broken = 0.0, 0.0, None, None
    try:
        result = fromPathTree(tree, run.tree_after)
        if verifyFinal:                             # timed apart, and left out of timings
            began = time.perf_counter()
            run.collisions = countCollisions(result, configurations)
            run.verifySeconds = time.perf_counter() - began
    except Exception as error:                      # e.g. a link that cannot be built
        if not (keepValid and verifyFinal):
            raise
        failed('rebuilding or checking the result', error, 'looking for an earlier valid state')
        result, run.collisions, broken = None, None, error
    if verifyFinal:
        if keepValid:
            began = time.perf_counter()
            sources = []                            # runs to look for a valid state in, best first
            if run.strategy == 'twoStage':
                sources.append((toPathTree(shortTree, rootOnAxis), kwargs, run.result, None))
            else:
                sources.append((pathTree, kwargs, run.result, None))
                if searchInfo is not None and searchInfo.index is not None:
                    sources.append((pathTree, kwargs, searchInfo.lengthRun.result, searchInfo.index))
            result = lastValidState(tree, result, run, sources, configurations, rootOnAxis)
            if result is None:                      # not even the tree given is valid
                raise broken
            run.fallbackSeconds = time.perf_counter() - began
        if any(run.collisions):
            warnings.warn(f"optimizeTreeLength: the result collides in {sum(c > 0 for c in run.collisions)} of "
                          f"{len(configurations)} configurations (collisions per configuration: {run.collisions}; "
                          f"{run.result.message})", RuntimeWarning, stacklevel=2)
    run.record = None if recorder is None else recorder.directory
    if recorder is not None:
        recorder.finish(run, result)
    run.recordingSeconds = 0.0 if recorder is None else recorder.seconds
    run.recordingCpuSeconds = 0.0 if recorder is None else recorder.cpuSeconds
    return result, run
