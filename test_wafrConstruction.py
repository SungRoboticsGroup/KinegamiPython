"""
Tests of the WAFR tree construction (makeKinematicTree.makeTubularKinematicTree).

It guarantees a tree without collisions in its neutral configuration (every
joint state 0), whose links' turns are all under pi.  (It says nothing of other
configurations.)  Checked on random joint axes, among them the seeds that broke
it before 2026-12-25, when KinematicTree.addJoint could turn a joint's xhat
(its path direction) backward: 406 could not be built (a turn of 189 degrees),
230, 243, 249 and 418 collided.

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


if __name__ == '__main__':
    testNeutralIsValid(int(sys.argv[1]) if len(sys.argv) > 1 else 25)
    print("All tests passed")
