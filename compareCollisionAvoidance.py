"""
Compare ways of optimizing link length on random trees, each checked for validity:

    length only   optimizeTreeLength(tree): no collision checking
    two-stage     length only first, then optimizeTreeLength(result, avoidCollisions=True)
    direct        optimizeTreeLength(tree, avoidCollisions=True)
    search        optimizeTreeLength(tree, avoidCollisions=True, start='search'): length only,
                  then a binary search of its states for a collision-free one, and the
                  collision-avoiding run from there
    periodic      the same with search='periodic': forward along the descent, checking
                  whenever any point could have moved 2r since the last check, then a
                  binary search back to it, for the first collision

Usage:
    python compareCollisionAvoidance.py [tree labels ...] [--configs N] [--seed S] [--flat-ends] [--out DIR]

Trees are test_dubinsGradientDescent.randomTree, labeled seed<seed>_<joints>joints
(default: the six below); configurations are each tree's current one plus N random ones
(default 3, seed 7).

For each result it prints the total link length, time (two-stage includes the
length-only stage), iterations, and checks on the tree rebuilt as a KinematicTree:
- cond: the node condition error on the gap-free tree the optimizer returns,
- min clr: the smallest exact clearance over every pair KinematicTree checks, in every
  configuration (test_tubeClearance.referenceClearances; round-ended tubes, so slightly
  conservative at flat ends),
- KT collisions: KinematicTree.detectCollisions, summed over the configurations,
- feasible: how many recorded states satisfied the node conditions and every clearance,
and why the run stopped.

Writes to save/collisionAvoidance/compare/: <label>_configs.json and
<label>_{lengthOnly,twoStage,direct,search,periodic}.tree, for
    python viewConfigurations.py save/collisionAvoidance/compare/<label>_direct.tree \\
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
from test_tubeClearance import randomConfigurations, referenceClearances
from tubeClearance import buildTreeClearance

TREES = {f"seed{seed}_{n}joints": (seed, n, branching)
         for seed, n, branching in [(0, 4, 0.0), (1, 5, 0.5), (3, 7, 0.7), (11, 6, 0.5), (5, 6, 0.3), (8, 7, 0.5)]}
OUT = os.path.join('save', 'collisionAvoidance', 'compare')
FLAT = False


def check(tree, run, configurations, seconds):
    r = run.result
    reference = referenceClearances(tree, configurations, buildTreeClearance(tree, configurations)[2])
    collisions = 0
    for configuration in configurations:
        moved = copy.deepcopy(tree)
        moved.setConfiguration(list(configuration))
        collisions += moved.detectCollisions()
    g = (np.array(r.inequality_min_history) if len(r.inequality_min_history)
         else np.zeros(len(r.path_length_history)))
    feasible = np.sum((np.array(r.constraint_error_history) < 1e-4) & ~(g < -1e-4))
    finite = reference[np.isfinite(reference)]
    return (f"links {run.tree_after.edge_length():8.3f}  {seconds:6.1f} s  {r.n_iter:5d} it  "
            f"cond {run.tree_after.condition_error_norm():.0e}  "
            f"min clr {finite.min() if finite.size else np.inf:+.1e}  KT collisions {collisions}  "
            f"feasible {feasible}/{len(r.path_length_history)}  {r.message}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('labels', nargs='*', default=list(TREES))
    parser.add_argument('--configs', type=int, default=3)
    parser.add_argument('--seed', type=int, default=7)
    parser.add_argument('--flat-ends', action='store_true', help='collision-avoiding runs with flatEnds=True')
    parser.add_argument('--out', default=None)
    args = parser.parse_args()
    global OUT, FLAT
    OUT = args.out or OUT
    FLAT = args.flat_ends
    os.makedirs(OUT, exist_ok=True)

    for label in args.labels:
        seed, n, branching = TREES[label]
        tree = randomTree(seed, n, branching)
        configurations = randomConfigurations(tree, args.configs, seed=args.seed)
        print(label, flush=True)
        with open(os.path.join(OUT, f"{label}_configs.json"), 'w') as f:
            json.dump([list(map(float, c)) for c in configurations], f)

        start = time.time()
        short, run = optimizeTreeLength(tree)
        lengthOnlySeconds = (time.time() - start - run.recordingSeconds)
        print('   length only   ', check(short, run, configurations, lengthOnlySeconds), flush=True)
        short.save(os.path.join(OUT, f"{label}_lengthOnly.tree"), saveDir=False)

        start = time.time()
        result, run = optimizeTreeLength(short, avoidCollisions=True, configurations=configurations,
                                         flatEnds=FLAT)
        print('   two-stage     ', check(result, run, configurations, lengthOnlySeconds + (time.time() - start - run.recordingSeconds)),
              flush=True)
        result.save(os.path.join(OUT, f"{label}_twoStage.tree"), saveDir=False)

        start = time.time()
        result, run = optimizeTreeLength(tree, avoidCollisions=True, configurations=configurations,
                                         flatEnds=FLAT)
        print('   direct        ', check(result, run, configurations, (time.time() - start - run.recordingSeconds)), flush=True)
        result.save(os.path.join(OUT, f"{label}_direct.tree"), saveDir=False)

        start = time.time()
        result, run = optimizeTreeLength(tree, avoidCollisions=True, configurations=configurations,
                                         start='search', flatEnds=FLAT)
        found = run.search
        where = ("none collision-free" if found.index is None else
                 f"state {found.index}/{found.states}, length {found.length:.2f}")
        print('   search        ', check(result, run, configurations, (time.time() - start - run.recordingSeconds)),
              f"[{where}, {found.evaluations} evaluations]", flush=True)
        result.save(os.path.join(OUT, f"{label}_search.tree"), saveDir=False)

        start = time.time()
        result, run = optimizeTreeLength(tree, avoidCollisions=True, configurations=configurations,
                                         start='search', search='periodic', flatEnds=FLAT)
        found = run.search
        where = ("none collision-free" if found.index is None else
                 f"state {found.index}/{found.states}, length {found.length:.2f}")
        print('   periodic      ', check(result, run, configurations, (time.time() - start - run.recordingSeconds)),
              f"[{where}, {found.evaluations} evaluations, {len(found.checked)} checks, "
              f"{found.unguardedSteps} unguarded steps]", flush=True)
        result.save(os.path.join(OUT, f"{label}_periodic.tree"), saveDir=False)


if __name__ == '__main__':
    main()
