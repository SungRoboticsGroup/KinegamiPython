"""robotCases: the axes, the PUMA's kinematics and inverse kinematics, and the tool fixed to its joint.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python test_robotCases.py"""
import copy, os, tempfile
import numpy as np
from numpy import pi

from dubinsGradientDescent import nodeName, optimizeTreeLength, toPathTree
from dubins_gd import OnAxis, PinnedToParent
from Joint import CoaxialRevolute, EndTip, Tip, TransverseRevolute
from KinematicTree import loadKinematicTree
from robotCases import *
from testCases import collisions, length


def onAxis(joint, direction, point):
    z = joint.Pose.R[:, 2]
    assert np.linalg.norm(np.cross(z, direction)) < 1e-9
    assert np.linalg.norm(np.cross(joint.Pose.t - point, direction)) < 1e-9


def testInverseKinematics():
    """Every solution reaches the pose, the angles it was made from are among them, and none repeats."""
    rng = np.random.default_rng(0)
    for _ in range(300):
        q = rng.uniform(-pi, pi, 6)
        X = pumaFK(q)
        S = pumaIK(X)
        assert len(S) in (4, 8)
        assert max(np.abs(pumaFK(s) - X).max() for s in S) < 1e-9
        apart = np.abs(pi - np.mod(pi - (S - q), 2 * pi)).max(axis=1)
        assert (apart < 1e-6).sum() == 1
        assert np.all(np.abs(S) <= pi)
    X = np.eye(4)
    X[0, 3] = 20.
    assert len(pumaIK(X)) == 0                                      # out of reach
    assert np.abs(pumaIK(pumaFK(np.zeros(6)))).max(axis=1).min() < 1e-9     # neutral: wrist singular


def testPumaChains():
    """Joints on their axes with the layout's types, no collisions in neutral, and the tool moves as the
    kinematics say."""
    directions, points = pumaAxes()
    rng = np.random.default_rng(1)
    for layout in ('CCCCCC', 'TTTTTT', REAL_LAYOUT, PARALLEL_LAYOUT, 'TCTCTC'):
        chain = pumaChain(layout)
        motors = motorIndices(chain)
        assert len(motors) == 6 and isinstance(chain.Joints[-1], EndTip)
        for i, k in enumerate(motors):
            assert isinstance(chain.Joints[k], TransverseRevolute if layout[i] == 'T' else CoaxialRevolute)
            assert np.allclose(chain.Joints[k].stateRange(), [-limitsOf(layout)[i], limitsOf(layout)[i]])
            onAxis(chain.Joints[k], directions[i], points[i])
        assert collisions(chain, [[0.] * len(chain.Joints)]) == [0]
        for _ in range(3):
            q = rng.uniform(-1, 1, 6) * limitsOf(layout)
            moved = copy.deepcopy(chain)
            moved.setConfiguration(configurationOf(chain, q))
            motion = moved.Joints[-1].Pose.A @ np.linalg.inv(chain.Joints[-1].Pose.A)
            assert np.abs(motion - pumaFK(q) @ np.linalg.inv(pumaFK(np.zeros(6)))).max() < 1e-9


def testHexapod():
    tree, spec = hexapodTree(), hexapodSpecification()
    real = [j for j in tree.Joints if not isinstance(j, Waypoint)]
    assert sum(isinstance(j, TransverseRevolute) for j in real) == 8
    assert sum(isinstance(j, CoaxialRevolute) for j in real) == 6
    assert sum(isinstance(j, EndTip) for j in real) == 6
    assert collisions(tree, [[0.] * len(tree.Joints)]) == [0]


def testToolIsFixed():
    """fixedToParent: the condition, saving and loading, and the tool's pose relative to the last joint and
    the link to it through a run, which moves that joint and is the run without the tool."""
    chain = pumaChain(PARALLEL_LAYOUT)
    last = len(chain.Joints) - 1
    assert isinstance(toPathTree(chain).nodes[nodeName(last)].condition, PinnedToParent)
    loose = copy.deepcopy(chain)
    loose.Joints[last].fixedToParent = False
    assert isinstance(toPathTree(loose).nodes[nodeName(last)].condition, OnAxis)
    assert "fixedToParent" not in repr(loose.Joints[last]) and "fixedToParent=True" in repr(chain.Joints[last])
    with tempfile.TemporaryDirectory() as folder:
        path = os.path.join(folder, 'arm.tree')
        chain.save(path, saveDir=False)
        assert loadKinematicTree(path).Joints[last].fixedToParent
    relative = lambda t: np.linalg.inv(t.Joints[last - 1].DistalDubinsFrame().A) @ t.Joints[last].Pose.A
    result, run = optimizeTreeLength(chain, collisionCheck='never')
    assert np.linalg.norm(result.Joints[last - 1].Pose.t - chain.Joints[last - 1].Pose.t) > 1
    without, _ = optimizeTreeLength(pumaChain(PARALLEL_LAYOUT, tool=False), collisionCheck='never')
    assert abs(length(result) - length(without) - TOOL_GAP) < 1e-3
    assert np.abs(relative(result) - relative(chain)).max() < 1e-7
    assert abs(result.Links[last].path.length - TOOL_GAP) < 1e-6
    directions, points = pumaAxes()
    for i, k in enumerate(motorIndices(result)):
        assert np.linalg.norm(np.cross(result.Joints[k].Pose.t - points[i], directions[i])) < 1e-4


if __name__ == '__main__':
    import runRecord
    runRecord.temporaryRecordRoot()             # run records, deleted at exit
    for name, test in list(globals().items()):
        if name.startswith('test') and callable(test):
            test()
            print(name, 'ok', flush=True)
