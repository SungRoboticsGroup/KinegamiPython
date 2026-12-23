"""
Tests for dubinsGradientDescent.py: converting a KinematicTree to a dubins_gd
PathTree and back.

- The PathTree reproduces the tree: its node, proximal and distal frames are
  the joints' Dubins frames, each edge's CSC section ends where its link does
  with the same length, and every node condition holds.
- Round trip: converting back without optimizing leaves the joints and links
  unchanged.
- Both hold for trees with nonzero joint states and with an empty link (a
  waypoint sitting on its parent's distal frame).
- A short optimization run shortens the tree, keeps every real joint on its
  axis of motion, and gives a tree whose links are consistent with its joints.

Run: python test_dubinsGradientDescent.py
"""
import copy
import sys
import os
import time

import numpy as np
from spatialmath import SE3

from KinematicTree import *
from makeKinematicTree import JointSpecificationTree, makeTubularKinematicTree
from dubinsGradientDescent import (cscParameters, fromPathTree, nodeName, optimizeTreeLength,
                                   toPathTree, Free, OnAxis, Pinned)

r = 1.0
# Kinegami's links reach their end frames only to the accuracy of the fsolve
# solution in PathCSC (up to ~1e-8 on these trees), so the conversion is
# checked to a looser tolerance than its own arithmetic would need.
TOL = 1e-6
ROUND_TRIP_TOL = 1e-6


def randomTree(seed, nJoints, probabilityOfBranching=0.5, cubeSize=10):
    """A random tree as randomTree.py builds them (same joint types), with its
    own random generator so tests don't depend on each other."""
    rng = np.random.default_rng(seed)
    np.random.seed(seed)   # SE3.Rand uses numpy's global generator
    bounds = (-cubeSize / 2, cubeSize / 2)
    constructors = [
        lambda pose: TransverseRevolute(r=r, Pose=pose, minAngle=-np.pi / 2, maxAngle=np.pi / 2),
        lambda pose: CoaxialRevolute(r=r, Pose=pose, neutralLength=2, minAngle=-np.pi / 2, maxAngle=np.pi / 2),
        lambda pose: Prismatic(r=r, neutralLength=3, minLength=1, maxLength=5, Pose=pose),
    ]

    def newJoint():
        pose = SE3.Rand(xrange=bounds, yrange=bounds, zrange=bounds)
        return constructors[rng.integers(len(constructors))](pose)

    spec = JointSpecificationTree(newJoint())
    for i in range(1, nJoints):
        if rng.random() < probabilityOfBranching and i > 1:
            candidates = spec.nonLeaves()
        else:
            candidates = spec.leaves()
        spec.addJoint(candidates[rng.integers(len(candidates))], newJoint())
    return makeTubularKinematicTree(spec)


def randomChain(seed, nJoints, cubeSize=10):
    """A random serial chain built by the gimbal algorithm, as randomChain.py and
    parameterSweep.generateRandomChain build them (same joint types and poses
    from SE3.Rand in the cube), with its own random generator like randomTree.
    nJoints counts real joints; appendGeneralizedGimbal adds waypoints between
    them, so the returned KinematicChain has more joints than that."""
    from KinematicChain import KinematicChain
    rng = np.random.default_rng(seed)
    np.random.seed(seed)   # SE3.Rand uses numpy's global generator
    bounds = (-cubeSize / 2, cubeSize / 2)
    constructors = [
        lambda pose: TransverseRevolute(r=r, Pose=pose, minAngle=-np.pi / 2, maxAngle=np.pi / 2),
        lambda pose: CoaxialRevolute(r=r, Pose=pose, neutralLength=2, minAngle=-np.pi / 2, maxAngle=np.pi / 2),
        lambda pose: Prismatic(r=r, neutralLength=3, minLength=1, maxLength=5, Pose=pose),
    ]

    def newJoint():
        pose = SE3.Rand(xrange=bounds, yrange=bounds, zrange=bounds)
        return constructors[rng.integers(len(constructors))](pose)

    chain = KinematicChain(newJoint(), gimbal=True)
    for _ in range(1, nJoints):
        chain.appendGeneralizedGimbal(newJoint())
    return chain


def frameError(A, B):
    """Largest entry of A - B (4x4 arrays or SE3)."""
    A = A.A if isinstance(A, SE3) else A
    B = B.A if isinstance(B, SE3) else B
    return float(np.max(np.abs(A - B)))


def treeFrameErrors(tree, pathTree):
    """How far the PathTree's frames and edge lengths are from the tree's."""
    fk = pathTree.forward_kinematics()
    errors = {'node': 0.0, 'proximal': 0.0, 'distal': 0.0, 'edge length': 0.0}
    for i, joint in enumerate(tree.Joints):
        v = nodeName(i)
        errors['node'] = max(errors['node'], frameError(fk.N[v], joint.DubinsFrame()))
        errors['distal'] = max(errors['distal'], frameError(fk.D[v], joint.DistalDubinsFrame()))
        if i > 0:
            errors['proximal'] = max(errors['proximal'], frameError(fk.P[v], joint.ProximalDubinsFrame()))
            edgeLength = sum(j.length_contribution() for j in pathTree.edge(v).chain.joints)
            errors['edge length'] = max(errors['edge length'], abs(edgeLength - tree.Links[i].path.length))
    return errors


def checkReproduces(tree, label):
    pathTree = toPathTree(tree)
    errors = treeFrameErrors(tree, pathTree)
    for name, err in errors.items():
        assert err < TOL, f"{label}: {name} error {err:.2e}"
    resolved = pathTree.copy().resolve_targets()
    conditionError = resolved.condition_error_norm()
    assert conditionError < TOL, f"{label}: condition error {conditionError:.2e}"
    return pathTree


def checkRoundTrip(tree, label):
    back = fromPathTree(tree, toPathTree(tree))
    assert back is not tree
    assert back.Parents == tree.Parents and back.Children == tree.Children
    worst = 0.0
    for i, (a, b) in enumerate(zip(tree.Joints, back.Joints)):
        assert type(a) is type(b)
        assert a.state == b.state
        worst = max(worst, frameError(a.Pose, b.Pose))
    for i, (a, b) in enumerate(zip(tree.Links, back.Links)):
        if i == 0:
            continue
        pa, pb = a.path, b.path
        for name in ('theta1', 'theta2', 'tMag', 'length'):
            worst = max(worst, abs(getattr(pa, name) - getattr(pb, name)))
        for name in ('tUnit', 'turn1end', 'turn2start'):
            worst = max(worst, float(np.max(np.abs(getattr(pa, name) - getattr(pb, name)))))
        # A turn's circle only matters when there is a turn: LinkCSC builds an
        # elbow only above its EPSILON, and below it PathCSC's circle direction is
        # an arbitrary normal (from a near-zero cross product), which the round
        # trip need not keep.
        for turn, names in ((1, ('w1', 'circleCenter1')), (2, ('w2', 'circleCenter2'))):
            if getattr(pa, f'theta{turn}') > a.EPSILON:
                for name in names:
                    worst = max(worst, float(np.max(np.abs(getattr(pa, name) - getattr(pb, name)))))
        worst = max(worst, frameError(a.StartDubinsPose, b.StartDubinsPose),
                    frameError(a.EndDubinsPose, b.EndDubinsPose),
                    float(np.max(np.abs(np.array(a.branchingParameters()) - b.branchingParameters()))))
        # the path's shape: points along it
        t = np.linspace(0, 1, 50)
        worst = max(worst, float(np.max(np.abs(a.interpolate_vectorized(t) - b.interpolate_vectorized(t)))))
    assert worst < ROUND_TRIP_TOL, f"{label}: round trip changed the tree by {worst:.2e}"
    return worst


def setRandomStates(tree, seed):
    """Put every real joint at a random state within its range (moving the
    subtree after it), so distal frames include the state's motion."""
    rng = np.random.default_rng(seed)
    for i, joint in enumerate(tree.Joints):
        if isWaypoint(joint):
            continue
        low, high = joint.stateRange()
        assert tree.setJointState(i, low + (high - low) * rng.uniform(0.2, 0.8))
    return tree


def addEmptyLinkWaypoint(tree, parent):
    """Add a leaf waypoint on parent's distal frame, so its link is empty."""
    joint = tree.Joints[parent]
    waypoint = Waypoint(r, joint.DistalFrame(), pathIndex=joint.pathIndex())
    index = tree.addJoint(parent, waypoint, relative=False, safe=False,
                          fixedPosition=True, fixedOrientation=True)
    assert tree.Links[index].path.length < 1e-9
    return index


# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------

TREES = {}


def trees():
    if not TREES:
        for seed, n, branching in [(0, 4, 0.0), (1, 5, 0.5), (2, 6, 0.5), (3, 7, 0.7)]:
            TREES[f"seed{seed}_{n}joints"] = randomTree(seed, n, branching)
    return TREES


def testConditions():
    """Real joints are on their axes, internal waypoints free, leaf waypoints pinned."""
    for label, tree in trees().items():
        pathTree = toPathTree(tree)
        for i, joint in enumerate(tree.Joints):
            condition = pathTree.nodes[nodeName(i)].condition
            if isWaypoint(joint):
                expected = Free if tree.Children[i] and i > 0 else Pinned
            else:
                expected = OnAxis
            assert isinstance(condition, expected), f"{label}: joint {i} has {condition}"
            if expected is OnAxis:
                # the Dubins axis named is the joint's z axis
                axis = 'xyz'.index(condition.axis)
                assert np.allclose(joint.DubinsFrame().R[:, axis], joint.Pose.R[:, 2])
        rootPinned = toPathTree(tree, rootOnAxis=False).nodes[nodeName(0)].condition
        assert isinstance(rootPinned, Pinned)


def testCscParameters():
    """Each link's CSC section ends exactly at the link's end frame (all 6 DOF)."""
    for label, tree in trees().items():
        pathTree = toPathTree(tree)
        fk = pathTree.forward_kinematics()
        for i in range(1, len(tree.Joints)):
            tip = fk.edges[nodeName(i)].T_frames[-1]
            parentDistal = fk.D[nodeName(tree.Parents[i])]
            err = max(frameError(tip, tree.Links[i].EndDubinsPose),
                      frameError(parentDistal, tree.Links[i].StartDubinsPose))
            assert err < TOL, f"{label}: link {i} reproduced to {err:.2e}, {cscParameters(tree.Links[i])}"


def testReproducesTree():
    for label, tree in trees().items():
        checkReproduces(tree, label)


def testRoundTrip():
    for label, tree in trees().items():
        checkRoundTrip(tree, label)


def testNonzeroStates():
    for label, tree in trees().items():
        moved = setRandomStates(copy.deepcopy(tree), seed=len(tree.Joints))
        assert any(j.state != 0 for j in moved.Joints)
        checkReproduces(moved, label + " (states set)")
        checkRoundTrip(moved, label + " (states set)")


def testEmptyLink():
    for label, tree in trees().items():
        withWaypoint = copy.deepcopy(tree)
        index = addEmptyLinkWaypoint(withWaypoint, parent=len(tree.Joints) - 1)
        pathTree = checkReproduces(withWaypoint, label + " (empty link)")
        assert isinstance(pathTree.nodes[nodeName(index)].condition, Pinned)
        checkRoundTrip(withWaypoint, label + " (empty link)")


def testSmallTurnBeforeLongStraight():
    """fromPathTree rebuilds a link whose first turn is below LinkCSC's EPSILON
    (0.01) and followed by a long straight: LinkCSC with its default EPSILON
    skips the turn and fails its own check, so fromPathTree builds the elbow
    (seen after a collision-avoiding optimization: theta1 0.0042, straight
    4.2)."""
    tree = trees()["seed1_5joints"]
    pathTree = toPathTree(tree)
    child = 1
    joints = pathTree.edge(nodeName(child)).chain.joints      # Rx, ArcY, Tx, Rx, ArcY, Rx
    joints[1].q, joints[2].q = 0.0042, 5.0
    if joints[4].q < 0.05:
        joints[4].q = 0.5                                     # a second elbow to check against
    rebuilt = fromPathTree(tree, pathTree)
    link = rebuilt.Links[child]
    assert abs(link.path.theta1 - 0.0042) < 1e-9 and link.elbow1 is not None
    start = rebuilt.Joints[rebuilt.Parents[child]].DistalDubinsFrame()
    end = rebuilt.Joints[child].ProximalDubinsFrame()
    assert np.linalg.norm(link.path.turn1end + link.path.tMag * link.path.tUnit - link.path.turn2start) < 1e-9
    try:
        LinkCSC(rebuilt.r, start, end, rebuilt.maxAnglePerElbow, path=link.path)
        raise RuntimeError("LinkCSC with its default EPSILON no longer fails here; the fallback may be unneeded")
    except AssertionError:
        pass
    return f"link {child}: theta1 {link.path.theta1:.4f}, straight {link.path.tMag:.2f}, elbow built"


def testOptimizeShortens():
    """A full run: shorter, valid, joints still on their axes, links matching the edges."""
    tree = trees()["seed1_5joints"]
    before = sum(link.path.length for link in tree.Links)
    optimized, run = optimizeTreeLength(tree, collisionCheck='never')
    after = sum(link.path.length for link in optimized.Links)
    assert run.result.converged, run.result.message
    assert after < before, f"length {before:.3f} -> {after:.3f}"
    assert abs(after - run.tree_after.edge_length()) < 1e-6 * before, \
        f"links {after} vs edges {run.tree_after.edge_length()}"
    conditionError = run.tree_after.condition_error_norm()
    assert conditionError < 1e-5, f"condition error {conditionError:.2e}"   # optimize_tree's final_tol
    # the rebuilt tree is what the PathTree describes, so it converts back to it
    errors = treeFrameErrors(optimized, run.tree_after)
    assert max(errors.values()) < 1e-5, f"optimized tree vs its PathTree: {errors}"
    for i, (a, b) in enumerate(zip(tree.Joints, optimized.Joints)):
        if isWaypoint(a):
            continue
        za, zb = a.Pose.R[:, 2], b.Pose.R[:, 2]
        offset = b.Pose.t - a.Pose.t
        assert np.allclose(za, zb, atol=1e-5), f"joint {i}'s axis turned"
        assert np.linalg.norm(offset - np.dot(offset, za) * za) < 1e-5, f"joint {i} left its axis"
    # the original is untouched
    assert sum(link.path.length for link in tree.Links) == before
    return before, after, run.result.message


def testOptimizeInBentConfiguration():
    """Optimizing with nonzero joint states, then setting them back to 0, puts
    every real joint on its original (neutral) axis.  (A revolute's motion is a
    rotation about its own axis line, and a prismatic's a translation along it,
    so sliding or turning the joint along that line doesn't change them.)  For
    length alone the configuration doesn't matter: each link's ends move
    together with the joint states, so the result is as long as optimizing at
    neutral."""
    tree = trees()["seed0_4joints"]
    bent = setRandomStates(copy.deepcopy(tree), seed=1)
    optimized, run = optimizeTreeLength(bent, collisionCheck='never')
    assert run.result.converged, run.result.message
    assert run.tree_after.condition_error_norm() < 1e-5
    for i, joint in enumerate(optimized.Joints):
        if not isWaypoint(joint):
            assert optimized.setJointState(i, 0.0)
    assert optimized.isConsistent(1e-6), "links don't connect the joints back at neutral"
    for i, (a, b) in enumerate(zip(tree.Joints, optimized.Joints)):
        if isWaypoint(a):
            continue
        za, zb = a.Pose.R[:, 2], b.Pose.R[:, 2]
        offset = b.Pose.t - a.Pose.t
        assert np.allclose(za, zb, atol=1e-6), f"joint {i}'s neutral axis turned"
        assert np.linalg.norm(offset - np.dot(offset, za) * za) < 1e-6, f"joint {i} left its neutral axis"
    neutral, _ = optimizeTreeLength(tree, collisionCheck='never')
    bentLength = sum(link.path.length for link in optimized.Links)
    neutralLength = sum(link.path.length for link in neutral.Links)
    assert abs(bentLength - neutralLength) < 1e-4 * neutralLength, f"{bentLength} vs {neutralLength} at neutral"
    return bentLength, neutralLength


if __name__ == '__main__':
    import runRecord
    runRecord.temporaryRecordRoot()             # run records, deleted at exit
    tests = [testConditions, testCscParameters, testReproducesTree, testRoundTrip,
             testNonzeroStates, testEmptyLink, testSmallTurnBeforeLongStraight, testOptimizeShortens, testOptimizeInBentConfiguration]
    failed = 0
    for test in tests:
        start = time.time()
        try:
            out = test()
            note = f"  {out}" if out is not None else ""
            print(f"PASS {test.__name__} ({time.time() - start:.1f} s){note}")
        except Exception as e:
            failed += 1
            print(f"FAIL {test.__name__}: {type(e).__name__}: {e}")
    print(f"{len(tests) - failed}/{len(tests)} passed")
    sys.exit(1 if failed else 0)
