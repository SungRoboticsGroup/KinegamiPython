"""
Compare ways of optimizing link length on random trees, each checked for validity:

    never         optimizeTreeLength(tree, collisionCheck='never'): length only
    two-stage     never first, then optimizeTreeLength(result, collisionCheck='always')
    always        optimizeTreeLength(tree, collisionCheck='always')
    binary        optimizeTreeLength(tree, collisionCheck='binary'): length only, then a
                  binary search of its states for a collision-free one, and the
                  collision-avoiding run from there
    adaptive      optimizeTreeLength(tree) (the default): forward along the descent,
                  checking whenever any point could have moved 2r since the last check,
                  stopping the length-only run at the first colliding check, then a binary
                  search back to the last check, for the first collision

(Before 2026-12-23: length only, two-stage, direct, search and periodic; the saved
trees were <label>_lengthOnly / _direct / _search / _periodic.tree.)

Usage:
    python compareCollisionAvoidance.py [tree labels ...] [--configs N] [--seed S] [--round-ends] [--out DIR]

Trees are test_dubinsGradientDescent.randomTree, labeled seed<seed>_<joints>joints
(default: the six below); configurations are each tree's current one plus N random ones
(default 3, seed 7).

For each result it prints the total link length, time (two-stage includes the
length-only stage; recording and the final KinematicTree check left out), iterations, and checks on the tree rebuilt as a KinematicTree:
- cond: the node condition error on the gap-free tree the optimizer returns,
- min clr: the smallest exact flat-ended clearance over the pairs KinematicTree checks, in
  every configuration (test_tubeClearance.smallestFlatClearances),
- KT collisions: KinematicTree.detectCollisions, summed over the configurations,
- feasible: how many recorded states satisfied the node conditions and every clearance,
and why the run stopped.

Writes to save/collisionAvoidance/compare/: <label>_configs.json and
<label>_{never,twoStage,always,binary,adaptive}.tree, for
    python viewConfigurations.py save/collisionAvoidance/compare/<label>_always.tree \\
        --configs save/collisionAvoidance/compare/<label>_configs.json
or inspectOverlaps.py with the same arguments.
"""
import os
# Small dense linear algebra is much slower with multithreaded BLAS on many-core
# machines (see NEWGD_HANDOFF.md); set before numpy is imported.
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

import argparse
import copy
import json
import time

import numpy as np

from dubinsGradientDescent import optimizeTreeLength
from test_dubinsGradientDescent import randomTree
from test_tubeClearance import randomConfigurations, smallestFlatClearances

TREES = {f"seed{seed}_{n}joints": (seed, n, branching)
         for seed, n, branching in [(0, 4, 0.0), (1, 5, 0.5), (3, 7, 0.7), (11, 6, 0.5), (5, 6, 0.3), (8, 7, 0.5)]}
OUT = os.path.join('save', 'collisionAvoidance', 'compare')
FLAT = True


def check(tree, run, configurations, seconds):
    r = run.result
    collisions = 0
    for configuration in configurations:
        moved = copy.deepcopy(tree)
        moved.setConfiguration(list(configuration))
        collisions += moved.detectCollisions()
    g = (np.array(r.inequality_min_history) if len(r.inequality_min_history)
         else np.zeros(len(r.path_length_history)))
    feasible = np.sum((np.array(r.constraint_error_history) < 1e-4) & ~(g < -1e-4))
    return (f"links {run.tree_after.edge_length():8.3f}  {seconds:6.1f} s  {r.n_iter:5d} it  "
            f"cond {run.tree_after.condition_error_norm():.0e}  "
            f"min clr {smallestFlatClearances(tree, configurations).min():+.1e}  KT collisions {collisions}  "
            f"feasible {feasible}/{len(r.path_length_history)}  {r.message}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('labels', nargs='*', default=list(TREES))
    parser.add_argument('--configs', type=int, default=3)
    parser.add_argument('--seed', type=int, default=7)
    parser.add_argument('--round-ends', action='store_true', help='collision-avoiding runs with flatEnds=False')
    parser.add_argument('--out', default=None)
    args = parser.parse_args()
    global OUT, FLAT
    OUT = args.out or OUT
    FLAT = not args.round_ends
    os.makedirs(OUT, exist_ok=True)

    for label in args.labels:
        seed, n, branching = TREES[label]
        tree = randomTree(seed, n, branching)
        configurations = randomConfigurations(tree, args.configs, seed=args.seed)
        print(label, flush=True)
        with open(os.path.join(OUT, f"{label}_configs.json"), 'w') as f:
            json.dump([list(map(float, c)) for c in configurations], f)

        def seconds(start, run):                    # recording and the final check left out
            return time.time() - start - run.recordingSeconds - run.verifySeconds

        start = time.time()
        short, run = optimizeTreeLength(tree, collisionCheck='never')
        lengthOnlySeconds = seconds(start, run)
        print('   never         ', check(short, run, configurations, lengthOnlySeconds), flush=True)
        short.save(os.path.join(OUT, f"{label}_never.tree"), saveDir=False)

        start = time.time()
        result, run = optimizeTreeLength(short, collisionCheck='always', configurations=configurations,
                                         flatEnds=FLAT)
        print('   two-stage     ', check(result, run, configurations, lengthOnlySeconds + seconds(start, run)),
              flush=True)
        result.save(os.path.join(OUT, f"{label}_twoStage.tree"), saveDir=False)

        start = time.time()
        result, run = optimizeTreeLength(tree, collisionCheck='always', configurations=configurations,
                                         flatEnds=FLAT)
        print('   always        ', check(result, run, configurations, seconds(start, run)), flush=True)
        result.save(os.path.join(OUT, f"{label}_always.tree"), saveDir=False)

        start = time.time()
        result, run = optimizeTreeLength(tree, collisionCheck='binary', configurations=configurations,
                                         flatEnds=FLAT)
        found = run.search
        where = ("none collision-free" if found.index is None else
                 f"state {found.index}/{found.states}, length {found.length:.2f}")
        print('   binary        ', check(result, run, configurations, seconds(start, run)),
              f"[{where}, {found.evaluations} evaluations]", flush=True)
        result.save(os.path.join(OUT, f"{label}_binary.tree"), saveDir=False)

        start = time.time()
        result, run = optimizeTreeLength(tree, collisionCheck='adaptive', configurations=configurations,
                                         flatEnds=FLAT)
        found = run.search
        where = ("none collision-free" if found.index is None else
                 f"state {found.index}/{found.states}, length {found.length:.2f}")
        print('   adaptive      ', check(result, run, configurations, seconds(start, run)),
              f"[{where}, {found.evaluations} evaluations, {len(found.checked)} checks, "
              f"{found.unguardedSteps} unguarded steps]", flush=True)
        result.save(os.path.join(OUT, f"{label}_adaptive.tree"), saveDir=False)


if __name__ == '__main__':
    main()
