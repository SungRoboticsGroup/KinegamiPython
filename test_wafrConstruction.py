"""
Tests of the WAFR tree construction (makeKinematicTree.makeTubularKinematicTree).

It guarantees a tree without collisions in its neutral configuration (every
joint state 0), whose links' turns are all under pi.  (It says nothing of other
configurations.)  Checked on random joint axes, among them the seeds that broke
it before 2026-12-25, when KinematicTree.addJoint could turn a joint's xhat
(its path direction) backward: 406 could not be built (a turn of 189 degrees),
230, 243, 249 and 418 collided.  And on trees made so that the hemisphere on a
leaf's outward end is in the way of a later branch, which collided before the
construction made room for it (2026-12-26).

Run: python test_wafrConstruction.py [number of further seeds, default 25]
"""
import sys
import warnings
from multiprocessing import Pool

import numpy as np

BROKEN_BEFORE = (230, 243, 249, 406, 418)


def check(seed):
    """(seed, joints, collisions in neutral, largest turn (rad), how far a joint's
    path direction is from as forward as its axis allows (rad))"""
    warnings.simplefilter('ignore')
    import KinematicTree as K
    from benchmarkCollisionAvoidance import spec
    from test_dubinsGradientDescent import randomTree
    worst, place = [0.], K.moveJointNearNeighborBut4rPastPlane
    placed = []

    def recorded(joint, neighbor, plane):
        placed.append(plane.nhat)
        return place(joint, neighbor, plane)
    K.moveJointNearNeighborBut4rPastPlane = recorded
    _, n, branching = spec(seed, (4, 10))
    tree = randomTree(seed, n, branching)
    K.moveJointNearNeighborBut4rPastPlane = place
    growth = placed[0]
    for joint in tree.Joints[1:]:
        if not K.isWaypoint(joint):
            x, z = joint.Pose.R[:, 0], joint.Pose.R[:, 2]
            best = np.arccos(np.clip(np.sqrt(max(0., 1 - (z @ growth) ** 2)), -1, 1))
            worst.append(np.arccos(np.clip(x @ growth, -1, 1)) - best)
    tree.setConfiguration([0] * len(tree.Joints))
    turns = [max(link.path.theta1, link.path.theta2) for link in tree.Links[1:]]
    return seed, n, int(tree.detectCollisions()), float(max(turns)), float(max(worst))


def testNeutralIsValid(more):
    seeds = sorted(set(BROKEN_BEFORE) | set(range(200, 200 + more)))
    with Pool(8) as pool:
        for seed, n, collisions, turn, off in pool.imap(check, seeds):
            assert collisions == 0, f"seed {seed}: {collisions} collisions in neutral"
            assert turn < np.pi, f"seed {seed}: a link turns {np.degrees(turn):.0f} degrees"
            assert off < 1e-3, f"seed {seed}: a joint's path direction is {np.degrees(off):.1f} degrees off"
    print(f"testNeutralIsValid: {len(seeds)} trees")


def testPointXhatToward():
    """The closed form is the best of all angles about the joint's axis, from any
    start (exactly backward included), and keeps position and axis."""
    from spatialmath import SE3
    from KinematicTree import KinematicTree, TransverseRevolute, Plane
    np.random.seed(0)
    angles = np.linspace(0, 2 * np.pi, 3601)
    turns = np.stack([np.cos(angles), np.sin(angles), 0 * angles])
    for trial in range(300):
        joint = TransverseRevolute(r=1., Pose=SE3.Rand(), minAngle=-1, maxAngle=1)
        nhat = np.random.normal(size=3)
        nhat /= np.linalg.norm(nhat)
        if trial % 3 == 0:                          # xhat as far backward as it goes
            joint.pointXhatToward(-nhat)
        before = joint.Pose
        joint.pointXhatToward(nhat)
        best = (nhat @ before.R @ turns).max()      # (of angles 0.1 degrees apart)
        assert best - 1e-12 <= joint.Pose.R[:, 0] @ nhat <= best + 1e-6
        assert np.allclose(joint.Pose.t, before.t) and np.allclose(joint.Pose.R[:, 2], before.R[:, 2])
        assert np.isclose(np.linalg.det(joint.Pose.R), 1)
    before = joint.Pose
    joint.pointXhatToward(before.R[:, 2])           # along the axis: nothing to choose
    assert np.allclose(joint.Pose.A, before.A)
    # through addJoint, with xhat exactly backward (where a search has no gradient to follow)
    tree = KinematicTree(TransverseRevolute(r=1., Pose=SE3(), minAngle=-1, maxAngle=1))
    joint = TransverseRevolute(r=1., Pose=SE3(12, 0, 0) @ SE3.Rz(np.pi), minAngle=-1, maxAngle=1)
    tree.addJoint(0, joint, relative=False, fixedPosition=True, fixedOrientation=False, safe=False,
                  endPlane=Plane(np.array([5., 0, 0]), np.array([1., 0, 0])))
    xhat = tree.Joints[-1].Pose.R[:, 0]
    assert np.allclose(xhat, [1, 0, 0]), f"xhat {xhat}"
    print("testPointXhatToward: 300 joints, and addJoint from exactly backward")


def treePastLeaf(length, distance, end='revolute'):
    """All axes parallel, so every joint points sideways and stays within a plane of the growth
    direction: the root, a far branch at x = 40, a leaf at x = -distance pointing further that way, and
    a third branch, whose waypoints lead up the -x side of the cylinder, past the leaf's end."""
    from spatialmath import SE3
    from KinematicTree import EndTip, TransverseRevolute
    from makeKinematicTree import JointSpecificationTree, makeTubularKinematicTree

    def joint(x, length=2., turn=0.):
        limit = 2 * np.arctan(length / 2)
        return TransverseRevolute(r=1., Pose=SE3(x, 0, 0) * SE3.Rz(turn), minAngle=-limit, maxAngle=limit)
    spec = JointSpecificationTree(joint(0))
    spec.addJoint(0, joint(40), relative=False)
    leaf = joint(-distance, length, np.pi) if end == 'revolute' else EndTip(1., SE3(-distance, 0, 0) * SE3.Rz(np.pi), length, pathIndex=0)
    spec.addJoint(0, leaf, relative=False)
    spec.addJoint(0, joint(5), relative=False)
    return makeTubularKinematicTree(spec)


def testRoomForLeafEnds():
    """No collision with the round end of a leaf, where bounding only the joint gave one."""
    import makeKinematicTree as M
    roundEndBall, before, count = M.roundEndBall, 0, 0
    for length in (1.5, 2., 3., 4., 8.):
        for distance in (8, 10, 12, 15, 20):
            for end in ('revolute', 'tip'):
                tree = treePastLeaf(length, distance, end)
                assert tree.detectCollisions() == 0, (length, distance, end, tree.getCollidingPairs())
                count += 1
                try:
                    M.roundEndBall = lambda leaf: leaf.boundingBall()
                    before += treePastLeaf(length, distance, end).detectCollisions() > 0
                finally:
                    M.roundEndBall = roundEndBall
    assert before > 0, "the trees no longer test this: none collides without the larger ball"
    print(f"testRoomForLeafEnds: {count} trees without collisions, {before} of which collide without the larger ball")


if __name__ == '__main__':
    testPointXhatToward()
    testRoomForLeafEnds()
    testNeutralIsValid(int(sys.argv[1]) if len(sys.argv) > 1 else 25)
    print("All tests passed")
