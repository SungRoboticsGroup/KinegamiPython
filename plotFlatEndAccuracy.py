"""
How accurate, continuous and fast the flat-ended clearance (TreeClearance(flatEnds=True))
is.  Four panels:

1. its error against the exact measure (test_tubeClearance.exactFlatMeasure: Kinegami's
   own arcs and straights with flat end discs) on every pair within r (round) of the
   given trees, with the error budget's sampling terms (chord + parallel) as the limit;
2. the same for the round clearance where flat ends change the value: how conservative
   round caps are;
3. continuity: a center line's end moved through another tube's end disc, the case in
   which a distance without the depth to the end disc would jump by r;
4. evaluation time, flat against round, at the optimizer's cutoff (2r).

Usage:
    python plotFlatEndAccuracy.py TREE.tree [TREE.tree ...] [--configs JSON] [--out PNG]

Each tree's configurations: --configs, or <seedN_Mjoints>_configs.json next to it (as
benchmarkCollisionAvoidance.py saves them).  Links with a turn
below LinkCSC's EPSILON are rebuilt with it: LinkCSC drops such turns, which shifts the
windows (KNOWN_ISSUES.md).
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

import argparse
import copy
import json
import time
import warnings

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from KinematicTree import loadKinematicTree
from LinkCSC import LinkCSC
from dubinsGradientDescent import EXACT_LINK_EPSILON, clearanceErrorBudget
from flatEndDistance import Piece, Tubes, distance
from test_tubeClearance import exactFlatMeasure
from tubeClearance import buildTreeClearance, checkedPairs


def load(path, configs):
    tree = loadKinematicTree(path)
    for i, link in enumerate(tree.Links):
        if any(EXACT_LINK_EPSILON < turn <= link.EPSILON for turn in (link.path.theta1, link.path.theta2)):
            tree.Links[i] = LinkCSC(link.r, link.StartDubinsPose, link.EndDubinsPose, link.maxAnglePerElbow, link.path,
                                    EPSILON=EXACT_LINK_EPSILON)
    if configs is None:
        base = '_'.join(os.path.basename(path).split('_')[:2])
        configs = os.path.join(os.path.dirname(path), base + '_configs.json')
    with open(configs) as f:
        return tree, json.load(f)


def measure(tree, configurations):
    """(flat, round, exact) in radii over pairs within r, and the median evaluation times."""
    r = tree.r
    out, seconds = [], []
    results = []
    for flatEnds in (False, True):
        clearance, _, pairs = buildTreeClearance(tree, configurations, spacing=r / 20, flatEnds=flatEnds)
        results.append(clearance.evaluate().clearance)
        times = []
        for _ in range(5):
            start = time.perf_counter()
            clearance.evaluate(cutoff=2 * r)
            times.append(time.perf_counter() - start)
        seconds.append(np.median(times))
    rnd, flat = results
    for c, configuration in enumerate(configurations):
        moved = copy.deepcopy(tree)
        moved.setConfiguration(list(configuration))
        for p, cand in enumerate(checkedPairs(moved, pairs)):
            if cand is not None and np.isfinite(rnd[c, p]) and rnd[c, p] <= r:
                out.append((flat[c, p] / r, rnd[c, p] / r, exactFlatMeasure(cand[2], cand[3], cand[4]) / r))
    return np.array(out), seconds


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('trees', nargs='+')
    parser.add_argument('--configs')
    parser.add_argument('--out', default=os.path.join('save', 'flatEnds', 'accuracy.png'))
    args = parser.parse_args()
    warnings.simplefilter('ignore')
    values, seconds = [], []
    for path in args.trees:
        v, s = measure(*load(path, args.configs))
        values.append(v)
        seconds.append(s)
        print(f"{os.path.basename(path)}: {len(v)} pairs, flat - exact {np.min(v[:, 0] - v[:, 2]):+.1e} .. "
              f"{np.max(v[:, 0] - v[:, 2]):+.1e} r, evaluate {s[0] * 1e3:.0f} ms round, {s[1] * 1e3:.0f} ms flat", flush=True)
    flat, rnd, exact = np.concatenate(values).T
    seconds = np.array(seconds) * 1e3
    budget = clearanceErrorBudget(1.0, 1 / 20, 1e-4, 0.0, 6e-4)
    limit = budget['chord'] + budget['parallel']

    fig, axes = plt.subplots(2, 2, figsize=(12, 8.5))
    ax = axes[0][0]
    ax.scatter(exact, flat - exact, s=6, color='C0', linewidths=0)
    ax.axhline(limit, color='C3', linestyle='--', linewidth=1, label=f'budget, chord + parallel ({limit:.1e} r)')
    ax.set(xlabel='exact flat-ended clearance (r)', ylabel='flatEnds - exact (r)',
           title=f'Error of flatEnds: {len(flat)} pairs, {np.min(flat - exact):+.1e} .. {np.max(flat - exact):+.1e} r')
    ax.legend(fontsize=8)
    ax = axes[0][1]
    changed = flat > rnd + 1e-6
    ax.scatter(exact[changed], rnd[changed], s=6, color='C1', linewidths=0, label=f'round ends ({changed.sum()} pairs changed)')
    ax.scatter(exact[changed], flat[changed], s=6, color='C0', linewidths=0, label='flatEnds')
    ax.axhline(0, color='0.6', linewidth=0.8)
    ax.axvline(0, color='0.6', linewidth=0.8)
    ax.set(xlabel='exact flat-ended clearance (r)', ylabel='measured clearance (r)',
           title='Pairs whose clearance a round cap sets')
    ax.legend(fontsize=8)
    ax = axes[1][0]
    tube = Tubes([[Piece(np.zeros(3), np.array([0., 1, 0]), np.array([1., 0, 0]), 0.0, 4.0)]], [1.0])
    x = np.linspace(-1.5, 2, 701)
    for offset, color in ((0.0, 'C0'), (0.6, 'C2'), (1.3, 'C4')):
        X = np.stack([x, np.full_like(x, offset), np.zeros_like(x)], axis=1)
        ax.plot(x, distance(tube, np.zeros(len(x), dtype=int), X, False), color=color, label=f'{offset} r off the axis')
    ax.axvline(0, color='0.6', linewidth=0.8)
    ax.set(xlabel='position along the axis (r); the end disc is at 0, the solid to the right',
           ylabel='signed distance to the solid (r)', title='A point passing through an end disc: no jump')
    ax.legend(fontsize=8)
    ax = axes[1][1]
    ax.scatter(seconds[:, 0], seconds[:, 1], s=18, color='C0')
    top = seconds.max() * 1.05
    ax.plot([0, top], [0, top], color='0.6', linewidth=0.8, label='equal')
    ax.plot([0, top / 2], [0, top], color='0.6', linewidth=0.8, linestyle='--', label='2x')
    ax.set(xlabel='round ends (ms)', ylabel='flat ends (ms)', xlim=(0, None), ylim=(0, None),
           title=f'One evaluation: median {np.median(seconds[:, 1] / seconds[:, 0]):.1f}x the round one')
    ax.legend(fontsize=8)
    fig.tight_layout()
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    fig.savefig(args.out, dpi=120)
    print(f"{len(flat)} pairs; wrote {args.out}")


if __name__ == '__main__':
    main()
