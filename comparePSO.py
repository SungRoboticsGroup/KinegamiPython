"""
The particle-swarm optimizer (optimizationFunctions.optimizeTree) on the trees and
configurations of compareCollisionAvoidance.py, checked the same way as the
gradient-descent results, for comparison with them.

Usage:
    python comparePSO.py [tree labels ...] [--out DIR] [--no-parallel]

Trees: test_dubinsGradientDescent.randomTree, labels seed<s>_<n>joints as in
compareCollisionAvoidance.py (default its six); configurations: current + 3 random
(seed 7).  PSO runs at its defaults (plain link lengths, power=1; DFS outward;
waypoint sampling 'box'; straight-through guesses; parent locking; it also considers
reversing joints' z axes), with one traversal pass per joint (repeatTraversal='n', as
parameterSweep.py) and np.random seeded with the tree's seed.

For each result: total link length (as the gradient-descent results report it: the sum
of the links' path lengths) and its sum of squares, wall and CPU time, the smallest
exact round-ended clearance over every pair KinematicTree checks
(test_tubeClearance.referenceClearances) and KinematicTree.detectCollisions per
configuration.  Appends to DIR/results.jsonl (rerunning skips finished trees) and
saves DIR/<label>_pso.tree with DIR/<label>_configs.json for the viewers.  PSO's own
logs go to DIR/<label>/.  On 4-joint chains a PSO run took ~15 min wall on ~12 cores.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

import argparse
import copy
import json
import time
import traceback

import numpy as np

OUT = os.path.join('save', 'overnight', 'pso')
TREES = {'seed0_4joints': (0, 4, 0.0), 'seed1_5joints': (1, 5, 0.5), 'seed3_7joints': (3, 7, 0.7),
         'seed11_6joints': (11, 6, 0.5), 'seed5_6joints': (5, 6, 0.3), 'seed8_7joints': (8, 7, 0.5)}


def linkLengths(tree):
    lengths = np.array([link.path.length for link in tree.Links[1:] if link is not None])
    return float(lengths.sum()), float((lengths ** 2).sum())


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('labels', nargs='*', default=list(TREES))
    parser.add_argument('--out', default=OUT)
    parser.add_argument('--no-parallel', action='store_true')
    args = parser.parse_args()

    from optimizationFunctions import optimizeTree
    from test_dubinsGradientDescent import randomTree
    from test_tubeClearance import randomConfigurations, referenceClearances
    from tubeClearance import buildTreeClearance

    os.makedirs(args.out, exist_ok=True)
    path = os.path.join(args.out, 'results.jsonl')
    done = set()
    if os.path.exists(path):
        with open(path) as f:
            done = {json.loads(line)['label'] for line in f if line.strip()}
    for label in args.labels:
        if label in done:
            continue
        seed, n, branching = TREES[label]
        record = dict(label=label)
        try:
            tree = randomTree(seed, n, branching)
            configurations = randomConfigurations(tree, 3, seed=7)
            with open(os.path.join(args.out, f"{label}_configs.json"), 'w') as f:
                json.dump([list(map(float, c)) for c in configurations], f)
            record['initialLinks'], _ = linkLengths(tree)
            np.random.seed(seed)
            start, cpu = time.time(), time.process_time()
            result = optimizeTree(copy.deepcopy(tree), configurations=configurations,
                                  directory=os.path.join(args.out, label), parallelize=not args.no_parallel,
                                  repeatTraversal='n', save_checkpoints=False, verbose=False)
            record['seconds'], record['cpuSeconds'] = time.time() - start, time.process_time() - cpu
            record['links'], record['sumSquares'] = linkLengths(result)
            result.save(os.path.join(args.out, f"{label}_pso.tree"), saveDir=False)
            reference = referenceClearances(result, configurations, buildTreeClearance(result, configurations)[2])
            finite = reference[np.isfinite(reference)]
            record['minClearance'] = float(finite.min()) if finite.size else None
            collisions = []
            for configuration in configurations:
                moved = copy.deepcopy(result)
                moved.setConfiguration(list(configuration))
                collisions.append(int(moved.detectCollisions()))
            record['collisions'] = collisions
        except Exception:
            record['error'] = traceback.format_exc()
        with open(path, 'a') as f:
            f.write(json.dumps(record) + '\n')
        print(label, 'ERROR' if 'error' in record else
              f"links {record['links']:.3f} (sum of squares {record['sumSquares']:.1f}), {record['seconds']:.0f} s, "
              f"collisions {record['collisions']}, min clearance {record['minClearance']:+.1e}", flush=True)


if __name__ == '__main__':
    main()
