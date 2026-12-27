"""How much of a workspace each of the PUMA's 64 joint layouts reaches, and configurations to test with.

    .venv/bin/python pumaWorkspace.py [--poses 20000] [--out DIR] [--layouts CCCCCC CTCTCC ...]

Workspace: a cube of side 10 r centered 5 r from the neutral end effector towards the shoulder;
positions and orientations uniform.  A layout covers a pose if one of its inverse kinematics
solutions (robotCases.pumaIK: all of them) is within the layout's joint limits.  Collisions are not
considered.  A solution's joints beyond +-90 deg must be coaxial, so one list of solutions decides
all 64 layouts, and coaxial joints never lose a pose.

Writes DIR/coverage.json: the poses, each layout's share, and its standard error.

--layouts: also DIR/configurations.json, the angles robotStudy.py tests these layouts with, for each
layout the solution within its limits nearest to neutral:
  sequences  3 of 100 poses that every one of these layouts reaches (so all get the same poses, though
             the angles can differ)
  heldOut    200 other poses, never optimized for: 100 reached by every one of these layouts, then
             100 drawn from the layout's own workspace
--own: the sequences are drawn from each layout's own workspace too.  The poses every layout reaches are
those of the narrowest one, which are easy for the others."""
import argparse, json, os
import numpy as np
from numpy import pi
from robotCases import LAYOUTS, limitsOf, nearestSolution, pumaFK, pumaIK, within

SIDE, INWARDS = 10., 5.


def cubeCenter():
    tool = pumaFK(np.zeros(6))[:3, 3]           # (the shoulder is the origin)
    return tool * (1 - INWARDS / np.linalg.norm(tool))


def samplePoses(n, seed):
    """n poses: uniform in the cube, orientations uniform in SO(3)."""
    from scipy.spatial.transform import Rotation
    rng = np.random.default_rng(seed)
    X = np.tile(np.eye(4), (n, 1, 1))
    X[:, :3, 3] = cubeCenter() + rng.uniform(-SIDE / 2, SIDE / 2, (n, 3))
    X[:, :3, :3] = Rotation.random(n, random_state=np.random.RandomState(seed + 1)).as_matrix()
    return X


def covered(solutions):
    """(poses, 64): whether each layout (in LAYOUTS' order) reaches each pose."""
    limits = np.array([limitsOf(l) for l in LAYOUTS])
    return np.array([(np.abs(S)[:, None, :] <= limits[None] + 1e-12).all(axis=2).any(axis=0) if len(S)
                     else np.zeros(len(LAYOUTS), bool) for S in solutions])


SEQUENCES, SEQUENCE, HELD_OUT = 3, 100, 100


def chooseConfigurations(layouts, seed=1000, poses=20000, ownSequences=False):
    X = samplePoses(poses, seed)
    solutions = [pumaIK(x) for x in X]
    reach = covered(solutions)[:, [LAYOUTS.index(l) for l in layouts]]
    common = np.flatnonzero(reach.all(axis=1))
    need = SEQUENCES * SEQUENCE + HELD_OUT
    if len(common) < need:
        raise ValueError(f'only {len(common)} of {poses} poses are reached by every layout')
    shared, rest = common[:need], np.setdiff1d(np.arange(poses), common[:need])
    result = {}
    for k, l in enumerate(layouts):
        own = rest[reach[rest, k]][:HELD_OUT]
        q = {i: nearestSolution(solutions[i], l) for i in np.flatnonzero(reach[:, k])}
        for i, x in q.items():
            assert np.abs(pumaFK(x) - X[i]).max() < 1e-6 and within(x, l).all()
        first = shared
        if ownSequences:                            # (disjoint from every held-out pose)
            first = np.setdiff1d(np.flatnonzero(reach[:, k]), [*shared[SEQUENCES * SEQUENCE:], *own])
        result[l] = dict(sequences=[[q[i].tolist() for i in first[s * SEQUENCE:(s + 1) * SEQUENCE]] for s in range(SEQUENCES)],
                         heldOut=[q[i].tolist() for i in [*shared[SEQUENCES * SEQUENCE:], *own]])
    return result


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--poses', type=int, default=20000)
    p.add_argument('--out', default='save/overnight/2026-12-27/robots')
    p.add_argument('--layouts', nargs='+', choices=LAYOUTS)
    p.add_argument('--own', action='store_true')
    args = p.parse_args()
    X = samplePoses(args.poses, 0)
    solutions = [pumaIK(x) for x in X]
    worst = max(np.abs(pumaFK(s) - x).max() for x, S in zip(X[:500], solutions) for s in S)
    C = covered(solutions)
    share = C.mean(axis=0)
    os.makedirs(args.out, exist_ok=True)
    with open(os.path.join(args.out, 'coverage.json'), 'w') as f:
        json.dump(dict(poses=args.poses, center=cubeCenter().tolist(), side=SIDE, coverage=dict(zip(LAYOUTS, share)),
                       standardError=dict(zip(LAYOUTS, np.sqrt(share * (1 - share) / args.poses)))), f, indent=1)
    print(f'{args.poses} poses, cube center {np.round(cubeCenter(), 2)}, IK error {worst:.1e}, '
          f'reached at all {np.mean([len(S) > 0 for S in solutions]):.3f}')
    for i in np.argsort(-share):
        print(LAYOUTS[i], f'{share[i]:.3f}')
    if args.layouts:
        with open(os.path.join(args.out, 'configurations.json'), 'w') as f:
            json.dump(chooseConfigurations(args.layouts, ownSequences=args.own), f)
        print('configurations for', ' '.join(args.layouts))
