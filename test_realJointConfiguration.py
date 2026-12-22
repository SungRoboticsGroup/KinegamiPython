"""
Tests for the realJointsOnly forms of KinematicTree's configuration methods
(realJointIndices, configuration, setConfiguration, stateRanges,
randomConfiguration) on a tree with waypoints: each real joint gets its own
state, and the result matches setting the full per-joint configuration.

Run: python test_realJointConfiguration.py
"""
import copy

import numpy as np
from spatialmath import SE3

from KinematicTree import *
from makeKinematicTree import JointSpecificationTree, makeTubularKinematicTree

r = 1.0


def treeWithWaypoints():
    np.random.seed(2)
    bounds = (-5, 5)

    def pose():
        return SE3.Rand(xrange=bounds, yrange=bounds, zrange=bounds)

    spec = JointSpecificationTree(TransverseRevolute(r=r, Pose=pose(), minAngle=-np.pi / 2, maxAngle=np.pi / 2))
    spec.addJoint(0, Prismatic(r=r, neutralLength=3, minLength=1, maxLength=5, Pose=pose()))
    spec.addJoint(0, CoaxialRevolute(r=r, Pose=pose(), neutralLength=2, minAngle=-np.pi / 2, maxAngle=np.pi / 2))
    spec.addJoint(1, TransverseRevolute(r=r, Pose=pose(), minAngle=-np.pi / 2, maxAngle=np.pi / 2))
    tree = makeTubularKinematicTree(spec)
    assert any(isWaypoint(j) for j in tree.Joints), "the test needs waypoints between real joints"
    return tree


def testRealJointIndices():
    tree = treeWithWaypoints()
    real = tree.realJointIndices()
    assert list(real) == [i for i, j in enumerate(tree.Joints) if not isWaypoint(j)]
    assert real[-1] > len(real) - 1, "a waypoint should come before some real joint"


def testSetConfigurationRealJointsOnly():
    tree = treeWithWaypoints()
    real = tree.realJointIndices()
    ranges = tree.stateRanges(realJointsOnly=True)
    assert ranges.shape == (len(real), 2)
    states = ranges[:, 0] + 0.3 * (ranges[:, 1] - ranges[:, 0])     # a distinct state per joint

    byReal = copy.deepcopy(tree)
    byReal.setConfiguration(states, realJointsOnly=True)
    assert np.allclose(byReal.configuration(realJointsOnly=True), states)

    full = np.zeros(len(tree.Joints))
    full[real] = states
    byAll = copy.deepcopy(tree)
    byAll.setConfiguration(full)
    assert np.allclose(byAll.configuration(), byReal.configuration())
    for a, b in zip(byAll.Joints, byReal.Joints):
        assert np.allclose(a.Pose.A, b.Pose.A)


def testRandomConfigurationRealJointsOnly():
    tree = treeWithWaypoints()
    np.random.seed(0)
    config = tree.randomConfiguration(realJointsOnly=True)
    ranges = tree.stateRanges(realJointsOnly=True)
    assert len(config) == len(tree.realJointIndices())
    assert np.all((ranges[:, 0] <= config) & (config <= ranges[:, 1]))
    tree.setConfiguration(config, realJointsOnly=True)
    assert np.allclose(tree.configuration(realJointsOnly=True), config)


if __name__ == '__main__':
    for test in [testRealJointIndices, testSetConfigurationRealJointsOnly, testRandomConfigurationRealJointsOnly]:
        test()
        print(f"PASS {test.__name__}")
