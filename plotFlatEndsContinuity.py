"""
Continuity of the flat-ended clearance (TreeClearance(flatEnds=True)) along random lines
in the optimizer's variables, next to the round one, for pairs where flat ends change
the value; with --true-distance also TreeClearance(trueDistance=True), for the pairs it
changes, closest to contact first.  Expected: no jumps (kinks where the closest feature changes are fine).

Usage:
    python plotFlatEndsContinuity.py [tree label] [--pairs 6] [--seed 0] [--true-distance] [--out PNG]

Tree labels are test_tubeClearance.trees()'s (default seed1_5joints_shortened, with
many contacts); the line is q0 + t d for t in [-0.05, 0.05], d a random unit direction
over the variables not on a bound (moving those below their bound gives geometry the
optimizer never reaches).
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

import argparse

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from test_tubeClearance import trees, randomConfigurations, SPACING
from tubeClearance import buildTreeClearance


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('label', nargs='?', default='seed1_5joints_shortened')
    parser.add_argument('--pairs', type=int, default=6)
    parser.add_argument('--seed', type=int, default=0)
    parser.add_argument('--out', default=os.path.join('save', 'flatEnds', 'continuity.png'))
    parser.add_argument('--true-distance', action='store_true')
    args = parser.parse_args()

    tree = trees()[args.label]
    configs = randomConfigurations(tree, 2, seed=len(tree.Joints))
    flat, model, _ = buildTreeClearance(tree, configs, spacing=SPACING, flatEnds=True)
    rnd, _, _ = buildTreeClearance(tree, configs, spacing=SPACING)
    q0 = model.get_q().copy()
    f0, r0 = flat.evaluate(q0), rnd.evaluate(q0)
    changed = np.argwhere(np.isfinite(f0.clearance) & (f0.clearance > r0.clearance + 1e-6))
    order = np.argsort(f0.clearance[tuple(changed.T)])           # the closest first
    chosen = changed[order[:args.pairs]]
    true = None
    if args.true_distance:
        true, _, _ = buildTreeClearance(tree, configs, spacing=SPACING, flatEnds=True, trueDistance=True)
        t0 = true.evaluate(q0)
        changed = np.argwhere(np.isfinite(t0.clearance) & (t0.clearance > f0.clearance + 1e-3))
        chosen = changed[np.argsort(np.abs(t0.clearance[tuple(changed.T)]))[:args.pairs]]

    rng = np.random.default_rng(args.seed)
    free = (q0 > model.q_min + 1e-9) & (q0 < model.q_max - 1e-9)
    d = rng.standard_normal(model.n_total) * free
    d /= np.linalg.norm(d)
    ts = np.linspace(-0.05, 0.05, 101 if args.true_distance else 201)
    F, R, D = [], [], []
    for t in ts:
        q = np.clip(q0 + t * d, model.q_min, model.q_max)
        F.append(flat.evaluate(q).clearance[tuple(chosen.T)])
        R.append(rnd.evaluate(q).clearance[tuple(chosen.T)])
        if true is not None:
            D.append(true.evaluate(q).clearance[tuple(chosen.T)])
    F, R = np.array(F), np.array(R)
    D = np.array(D)
    jumps = np.abs(np.diff(F if true is None else D, axis=0)).max(axis=0)

    cols = 3
    rows = int(np.ceil(len(chosen) / cols))
    fig, axes = plt.subplots(rows, cols, figsize=(5 * cols, 3.2 * rows), squeeze=False)
    for i, (c, p) in enumerate(chosen):
        ax = axes[i // cols][i % cols]
        ax.plot(ts, F[:, i], label='flat ends', color='C0')
        ax.plot(ts, R[:, i], label='round ends', color='C1', linestyle='--')
        if true is not None:
            ax.plot(ts, D[:, i], label='true distance', color='C2')
            ax.axhline(0, color='0.6', linewidth=0.6)
        ax.set_title(f"config {c}: {flat.pairLabels[p]}\nlargest step between samples {jumps[i]:.1e}", fontsize=8)
        ax.set_xlabel('t (q = q0 + t d)', fontsize=8)
        ax.set_ylabel('clearance (r = %g)' % tree.r, fontsize=8)
        ax.tick_params(labelsize=7)
        ax.legend(fontsize=7)
    for j in range(len(chosen), rows * cols):
        axes[j // cols][j % cols].axis('off')
    fig.suptitle(f"{args.label}: clearance along a random line in q (step {ts[1] - ts[0]:.1e})")
    fig.tight_layout()
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    fig.savefig(args.out, dpi=110)
    print(f"largest step between consecutive samples per pair: {np.array2string(jumps, precision=2)}; "
          f"round: {np.array2string(np.abs(np.diff(R, axis=0)).max(axis=0), precision=2)}")
    print(f"Wrote {args.out}")


if __name__ == '__main__':
    main()
