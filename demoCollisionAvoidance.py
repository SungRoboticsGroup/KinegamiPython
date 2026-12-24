"""
Collision-avoiding link-length optimization (dubinsGradientDescent.optimizeTreeLength
with its default collisionCheck='adaptive', which follows the length-only descent to its
first collision and optimizes with collision avoidance from there) on one of test_tubeClearance's random trees, next to the length-only optimization,
with checks of the results and figures.

Usage:
    python demoCollisionAvoidance.py [tree label] [--configs N] [--seed S]

Tree labels are those of test_tubeClearance.trees() (default seed1_5joints); the
configurations are the tree's current one plus N random ones (default 3, seed 7).

Checks, on each result rebuilt as a KinematicTree:
- the node conditions on the gap-free tree the optimizer returns (condition_error_norm),
- the smallest exact flat-ended clearance over the pairs KinematicTree checks, in every
  configuration (test_tubeClearance.smallestFlatClearances),
- KinematicTree.detectCollisions in every configuration,
- during the run: how many recorded states were feasible, and why it stopped.

Writes to save/collisionAvoidance/<label>/:
- history.png: length, smallest clearance and stationarity over the run,
- configurations.png: centerlines of both results in every configuration, with
  overlapping pairs joined in red at their closest points,
- lengthOnly.tree, avoiding.tree and configs.json, for the interactive viewer:
      python viewConfigurations.py save/collisionAvoidance/<label>/avoiding.tree \\
          --configs save/collisionAvoidance/<label>/configs.json
"""
import os
# Small dense linear algebra is 50-400x slower with multithreaded BLAS on this
# machine (22 threads for 100x100 matrices); set before numpy is imported.
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

import argparse
import copy
import json
import time

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from KinematicTree import isWaypoint
from dubinsGradientDescent import optimizeTreeLength
from tubeClearance import buildTreeClearance
from test_tubeClearance import trees, randomConfigurations, smallestFlatClearances

OVERLAP = -1e-3     # clearances below OVERLAP * r count as overlapping in the checks and figures


def configured(tree, configuration):
    moved = copy.deepcopy(tree)
    moved.setConfiguration(list(configuration))
    return moved


def check(label, tree, run, configurations, seconds):
    r = run.result
    clearances = buildTreeClearance(tree, configurations, flatEnds=True)[0].evaluate().clearance
    collisions = [configured(tree, c).detectCollisions() for c in configurations]
    states = len(r.path_length_history)
    feasible = np.sum(np.array(r.constraint_error_history) < 1e-4)
    if len(r.inequality_min_history):
        feasible = np.sum((np.array(r.constraint_error_history) < 1e-4)
                          & ~(np.array(r.inequality_min_history) < -1e-4))
    print(f"{label}:")
    print(f"  length {tree.totalLength():.3f} (links {run.tree_after.edge_length():.3f}), "
          f"{seconds:.1f} s, {r.n_iter} iterations; {r.message}")
    print(f"  node condition error on the returned tree: {run.tree_after.condition_error_norm():.1e}")
    print(f"  feasible recorded states: {feasible} of {states}")
    mins = smallestFlatClearances(tree, configurations)
    print(f"  smallest exact clearance per configuration: {np.array2string(mins, precision=4)}")
    print(f"  pairs overlapping (sampled clearance < {OVERLAP * tree.r:g}): "
          f"{[int(np.sum(row < OVERLAP * tree.r)) for row in clearances]}")
    print(f"  KinematicTree.detectCollisions per configuration: {collisions}")


def drawTree(ax, tree, color):
    for objs in (tree.Joints, tree.Links):
        for obj in objs:
            if obj is not None and obj.length() > 1e-6:
                p = obj.interpolate(density=8)
                ax.plot(p[:, 0], p[:, 1], p[:, 2], color=color, linewidth=1.5)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('label', nargs='?', default='seed1_5joints')
    parser.add_argument('--configs', type=int, default=3)
    parser.add_argument('--seed', type=int, default=7)
    args = parser.parse_args()

    tree = trees()[args.label]
    configurations = randomConfigurations(tree, args.configs, seed=args.seed)
    out = os.path.join('save', 'collisionAvoidance', args.label)
    os.makedirs(out, exist_ok=True)

    print(f"{args.label}: {len(tree.Joints)} joints, initial length {tree.totalLength():.3f}, "
          f"{len(configurations)} configurations\n")
    results = {}
    for name, kwargs in [('lengthOnly', dict(collisionCheck='never')),
                         ('avoiding', dict(collisionCheck='adaptive', configurations=configurations))]:
        t = time.time()
        result, run = optimizeTreeLength(tree, **kwargs)
        results[name] = (result, run)
        check(name, result, run, configurations, (time.time() - t - run.recordingSeconds - run.verifySeconds))
        result.save(os.path.join(out, name + '.tree'), saveDir=False)
    with open(os.path.join(out, 'configs.json'), 'w') as f:
        json.dump([list(map(float, c)) for c in configurations], f)

    # --- history ---
    fig, axes = plt.subplots(1, 3, figsize=(15, 4))
    for name, (_, run) in results.items():
        r = run.result
        axes[0].plot(r.cumulative_iter_history, r.path_length_history, label=name)
        axes[2].semilogy(r.cumulative_iter_history[:len(r.grad_norm_history)], r.grad_norm_history, label=name)
    r = results['avoiding'][1].result
    axes[1].plot(r.cumulative_iter_history, r.inequality_min_history, color='C1')
    axes[1].axhline(-1e-4, color='gray', linestyle=':', label='inequality_tol')
    axes[1].set_yscale('symlog', linthresh=1e-4)
    axes[2].axhline(3e-3, color='gray', linestyle=':', label='ProjectedGradient tol, length only')
    axes[2].axhline(5e-3, color='C1', linestyle=':', label='ProjectedGradient tol, avoiding')
    axes[0].set(xlabel='iterations', ylabel='total link length', title='Length')
    axes[1].set(xlabel='iterations', ylabel='smallest clearance (r = %g)' % tree.r,
                title='Smallest clearance (avoiding run)')
    axes[2].set(xlabel='iterations', ylabel='||projected gradient||', title='Stationarity')
    for ax in axes:
        ax.legend(fontsize=8)
    fig.suptitle(f"{args.label}: length-only vs collision-avoiding optimization")
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'history.png'), dpi=120)

    # --- configurations ---
    fig = plt.figure(figsize=(4 * len(configurations), 8))
    for row, (name, (result, _)) in enumerate(results.items()):
        clearance, _, _ = buildTreeClearance(result, configurations, flatEnds=True)
        ev = clearance.evaluate()
        for c, configuration in enumerate(configurations):
            ax = fig.add_subplot(2, len(configurations), row * len(configurations) + c + 1, projection='3d')
            drawTree(ax, configured(result, configuration), 'C0' if row == 0 else 'C1')
            over = np.nonzero(ev.clearance[c] < OVERLAP * tree.r)[0]
            for p in over:
                a, b = ev.pointsA[c, p], ev.pointsB[c, p]
                ax.plot(*zip(a, b), color='red', linewidth=3)
                ax.scatter(*np.array([a, b]).T, color='red', s=12)
            ax.set_box_aspect((1, 1, 1))
            lims = np.array([ax.get_xlim(), ax.get_ylim(), ax.get_zlim()])
            mid, half = lims.mean(axis=1), (lims[:, 1] - lims[:, 0]).max() / 2
            ax.set(xlim=(mid[0] - half, mid[0] + half), ylim=(mid[1] - half, mid[1] + half),
                   zlim=(mid[2] - half, mid[2] + half))
            ax.set_title(f"{name}, config {c}" + (" (initial)" if c == 0 else "")
                         + f"\n{len(over)} overlapping pairs (red)", fontsize=9)
            ax.tick_params(labelsize=6)
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'configurations.png'), dpi=120)
    print(f"\nFigures and trees in {out}/")


if __name__ == '__main__':
    main()
