"""Two real designs for the length optimizer: a hexapod and a PUMA arm (r = 1).

hexapodTree()       the hexapod of examples/trees/algorithmHexapod.py, built with the WAFR
                    construction: its axes of motion (in units of r), the joints of the
                    3D-printed trees (PrintedTube.py's RDS3225 servos, their lengths over their
                    radius), "twist" joints coaxial.  14 joints, 6 feet, which may slide along
                    their axes.
pumaChain(layout)   an arm on the axes of motion of examples/pumaArm.py (Lee and Ziegler 1984;
                    1 unit = 100 mm), built with the generalized gimbal construction.  layout: a
                    letter per joint, T (transverse, +-90 deg) or C (coaxial, +-180 deg);
                    'CTTCTC' is the real arm's.  It ends in a hemisphere whose flat face is 2 r
                    in front of the last joint, fixed to that joint.

The PUMA's kinematics (pumaFK, pumaIK) are those of the axes alone, not of a design: a design
moves its joints along their axes, which does not change the motion they give.  Angles q are
measured from the example's neutral pose, in the order of the axes.  configurationOf(chain, q)
gives a design's joint states for them.
"""
import itertools
import numpy as np
from numpy import cos, sin, pi
from spatialmath import SE3

from Joint import CoaxialRevolute, EndTip, Revolute, TransverseRevolute, Waypoint
from KinematicChain import KinematicChain

# ---------------------------------------------------------------------------
# Hexapod
# ---------------------------------------------------------------------------

HEXAPOD_SPACING = 2.5           # algorithmHexapod.py's jointLength, in r


def printedJoints():
    """(transverse, coaxial, limit): the printed servo joints' lengths over their radius, and the
    180-degree version's largest angle."""
    from PrintedTube import CoaxialRDS3225 as C, TransverseRDS3225 as T
    return T.NEUTRAL_LENGTH / T.R, C.NEUTRAL_LENGTH / C.R, pi / 2


def hexapodSpecification():
    from makeKinematicTree import JointSpecificationTree
    d = HEXAPOD_SPACING
    transverseLength, coaxialLength, limit = printedJoints()

    def bend(pose):
        return TransverseRevolute(1., pose, minAngle=-limit, maxAngle=limit, neutralLength=transverseLength)

    def twist(pose):
        return CoaxialRevolute(1., pose, coaxialLength, -limit, limit)

    spec = JointSpecificationTree(Waypoint(1., SE3()))

    def leg(parent, pose, turn):
        inAxis = spec.addJoint(parent, twist(pose))
        orthogonal = spec.addJoint(inAxis, bend(SE3.Rz(turn) @ SE3.Trans([d, 0, d])))
        spec.addJoint(orthogonal, EndTip(1., SE3.Trans([d, 0, 0]), 1., pathIndex=0))

    spine1 = spec.addJoint(0, bend(SE3.Trans([0, d, d / 2]) @ SE3.Rz(pi / 2)))
    leg(spine1, SE3.Trans([d, d, 0]) @ SE3.Rx(-pi / 2), pi / 2)
    leg(spine1, SE3.Trans([d, -d, 0]) @ SE3.Rx(pi / 2), -pi / 2)
    leg(0, SE3.Trans([d, 0, d / 2]) @ SE3.Ry(pi / 2), 0)
    leg(0, SE3.Trans([-d, 0, d / 2]) @ SE3.Ry(-pi / 2), pi)
    spine2 = spec.addJoint(0, bend(SE3.Trans([0, -d, d / 2]) @ SE3.Rz(-pi / 2)))
    leg(spine2, SE3.Trans([d, -d, 0]) @ SE3.Rx(pi / 2), -pi / 2)
    leg(spine2, SE3.Trans([d, d, 0]) @ SE3.Rx(-pi / 2), pi / 2)
    return spec


def hexapodTree():
    from makeKinematicTree import makeTubularKinematicTree
    return makeTubularKinematicTree(hexapodSpecification())


# ---------------------------------------------------------------------------
# PUMA: kinematics of the axes
# ---------------------------------------------------------------------------

UNIT = 100.                     # mm per r
NEUTRAL = np.array([pi / 2, 0, pi / 2, 0, 0, 0])                    # DH theta of the neutral pose
ALPHA = np.array([-pi / 2, 0, pi / 2, -pi / 2, pi / 2, 0])
A2, D2, A3, D4, D6 = np.array([431.8, 149.09, -20.32, 433.07, 56.25]) / UNIT
DH_A = np.array([0, A2, A3, 0, 0, 0])
DH_D = np.array([0, D2, 0, D4, 0, D6])
LIMITS = dict(T=pi / 2, C=pi)
LAYOUTS = [''.join(k) for k in itertools.product('CT', repeat=6)]
REAL_LAYOUT = 'CTTCTC'          # the PUMA itself
PARALLEL_LAYOUT = 'CTCTTT'      # coaxial where an axis is parallel to the one before


def _dh(theta, alpha, a, d):
    ct, st, ca, sa = cos(theta), sin(theta), cos(alpha), sin(alpha)
    return np.array([[ct, -ca * st, sa * st, a * ct], [st, ca * ct, -sa * ct, a * st], [0, sa, ca, d], [0, 0, 0, 1]])


def _frames(q):
    """The 7 DH frames; joint i turns about z of frame i."""
    frames = [np.eye(4)]
    for theta, alpha, a, d in zip(NEUTRAL + np.asarray(q), ALPHA, DH_A, DH_D):
        frames.append(frames[-1] @ _dh(theta, alpha, a, d))
    return frames


def pumaFK(q):
    """The DH end effector's pose (4x4)."""
    return _frames(q)[-1]


def pumaAxes():
    """(directions, points) of the six axes in the neutral pose."""
    frames = _frames(np.zeros(6))[:6]
    return np.array([f[:3, 2] for f in frames]), np.array([f[:3, 3] for f in frames])


def pumaIK(X):
    """Every solution of pumaFK(q) = X in (-pi, pi]^6: up to 8 rows (shoulder x elbow x wrist).  At a
    wrist singularity (axes 4 and 6 in line), one of the infinitely many."""
    X = np.asarray(X)
    w = X[:3, 3] - D6 * X[:3, 2]                                    # the wrist's center
    across = w[0]**2 + w[1]**2 - D2**2
    if across < 0:
        return np.empty((0, 6))
    L3, phi = np.hypot(A3, D4), np.arctan2(-D4, A3)
    solutions = []
    for x1 in (np.sqrt(across), -np.sqrt(across)):
        t1 = np.arctan2(w[1], w[0]) - np.arctan2(D2, x1)
        y1 = -w[2]
        c = (x1**2 + y1**2 - A2**2 - L3**2) / (2 * A2 * L3)
        if abs(c) > 1:
            continue
        for bend in (np.arccos(c), -np.arccos(c)):
            t2 = np.arctan2(y1, x1) - np.arctan2(L3 * sin(bend), A2 + L3 * cos(bend))
            t3 = bend - phi
            T = _dh(t1, ALPHA[0], 0, 0) @ _dh(t2, ALPHA[1], A2, D2) @ _dh(t3, ALPHA[2], A3, 0)
            R = T[:3, :3].T @ X[:3, :3]                             # Rz(t4) Ry(t5) Rz(t6)
            t5 = np.arctan2(np.hypot(R[0, 2], R[1, 2]), R[2, 2])
            if sin(t5) < 1e-9:
                solutions.append([t1, t2, t3, 0, t5, np.arctan2(R[1, 0], R[1, 1])])
                continue
            for s in (1, -1):
                solutions.append([t1, t2, t3, np.arctan2(s * R[1, 2], s * R[0, 2]), s * t5,
                                  np.arctan2(s * R[2, 1], -s * R[2, 0])])
    q = np.array(solutions).reshape(-1, 6) - NEUTRAL
    return pi - np.mod(pi - q, 2 * pi)


def limitsOf(layout):
    return np.array([LIMITS[k] for k in layout])


def within(q, layout):
    """Which rows of q are within the layout's limits."""
    return np.all(np.abs(np.atleast_2d(q)) <= limitsOf(layout) + 1e-12, axis=1)


def nearestSolution(solutions, layout):
    """The solution within the layout's limits nearest to neutral (least sum of squares), or None."""
    q = solutions[within(solutions, layout)] if len(solutions) else solutions
    return q[np.argmin((q**2).sum(axis=1))] if len(q) else None


# ---------------------------------------------------------------------------
# PUMA: designs
# ---------------------------------------------------------------------------

def _axisFrame(z):
    x = np.eye(3)[0 if abs(z[0]) < .9 else 1]
    x = x - (x @ z) * z
    x /= np.linalg.norm(x)
    return np.column_stack([x, np.cross(z, x), z])


TOOL_GAP, TOOL_LENGTH = 2., 1.


def pumaChain(layout, tool=True):
    """The generalized gimbal construction on the PUMA's axes, joint types from layout."""
    import contextlib, io
    directions, points = pumaAxes()

    def joint(i):
        pose = SE3.Rt(_axisFrame(directions[i]), points[i])
        if layout[i] == 'T':
            return TransverseRevolute(1., pose, minAngle=-pi / 2, maxAngle=pi / 2)
        return CoaxialRevolute(1., pose, 2., -pi, pi)

    with contextlib.redirect_stdout(io.StringIO()):
        chain = KinematicChain(joint(0), gimbal=True)
        for i in range(1, 6):
            chain.appendGeneralizedGimbal(joint(i), addOutwardWaypoint=i < 5)
        if tool:
            front = chain.Joints[-1].DistalDubinsFrame() @ SE3.Trans(TOOL_GAP + TOOL_LENGTH / 2, 0, 0)
            chain.append(EndTip(1., front, TOOL_LENGTH, pathIndex=0, fixedToParent=True), relative=False,
                         fixedPosition=True, fixedOrientation=True, safe=False)
    return chain


def motorIndices(chain):
    return [i for i, joint in enumerate(chain.Joints) if isinstance(joint, Revolute)]


def configurationOf(chain, q):
    """The joint states of a PUMA design at the angles q: a construction may have reversed an axis."""
    directions, _ = pumaAxes()
    states = [0.] * len(chain.Joints)
    for i, k in enumerate(motorIndices(chain)):
        states[k] = float(np.sign(chain.Joints[k].Pose.R[:, 2] @ directions[i]) * q[i])
    return states
