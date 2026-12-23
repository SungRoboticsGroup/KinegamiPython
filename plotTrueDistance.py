"""
The true distance between two flat-ended tubes (TreeClearance(trueDistance=True)) against
the one-sided measure max(d1, d2) (flatEnds alone), as one tube moves past or through the
other's end.

Usage:
    python plotTrueDistance.py [--out save/flatEnds/trueDistance.png]

Two straight tubes of radius r = 1 and length 3, A fixed with its end at the origin.
Expected: the true distance is 0 exactly where the solids start to touch, continuous, and
the value the optimizer sees (blended back to max(d1, d2) in deep overlaps) keeps falling
as the overlap deepens.  The sketch above each plot is a section of one position.
"""
import argparse
import os

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from flatEndDistance import Piece, Tubes, minimizeOverCenterLines, minimizeOverSurfaces
from tubeClearance import TreeClearance

LENGTH = 3.0
X, Y = np.array([1.0, 0, 0]), np.array([0, 1.0, 0])


def values(starts, directions):
    """max(d1, d2), the true distance, and their blend, of tube A (from -3 to 0
    along x) and tubes from `starts` along `directions`."""
    N = len(starts)
    normal = [np.cross([0, 0, 1.0], d) for d in directions]
    tubes = Tubes([[Piece(-LENGTH * X, Y, X, 0.0, LENGTH)]] * N
                  + [[Piece(s, n, d, 0.0, LENGTH)] for s, n, d in zip(starts, normal, directions)], np.ones(2 * N))
    a, b = np.arange(N), np.arange(N) + N
    m = np.maximum(*(minimizeOverCenterLines(tubes, x, y, np.zeros(N), np.full(N, LENGTH), 0.05)[0] - 1 for x, y in ((a, b), (b, a))))
    D = np.maximum(m, minimizeOverSurfaces(tubes, a, b).value)
    return m, D, m + TreeClearance.trueShare(m, 1.0)[0] * (D - m)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--out', default=os.path.join('save', 'flatEnds', 'trueDistance.png'))
    args = parser.parse_args()
    tilt = np.radians(40)
    tilted = np.array([np.cos(tilt), np.sin(tilt), 0])
    # title, x label, positions, start of B, direction of B, position sketched
    sweeps = [
        ('end to end', 'gap along the axis', np.linspace(-2.5, 1, 176), lambda x: x * X, X, 0.3),
        ('end to end, offset by 1.2 r', 'gap along the axis', np.linspace(-2.5, 1, 176), lambda x: x * X + 1.2 * Y, X, 0.3),
        ('ends 0.1 r apart, sliding past', 'offset across the axis', np.linspace(0, 3, 151), lambda x: 0.1 * X + x * Y, X, 1.0),
        ('ends overlapping by 0.1 r, sliding past', 'offset across the axis', np.linspace(0, 3, 151), lambda x: -0.1 * X + x * Y, X, 1.0),
        ('end to end at 40 degrees', 'gap along the axis', np.linspace(-2, 2, 201), lambda x: x * X, tilted, 1.0),
        ('end against a side', 'gap along the axis', np.linspace(-2, 3, 251), lambda x: x * X - 1.5 * Y, Y, 2.0),
    ]
    fig, axes = plt.subplots(4, 3, figsize=(15, 11), height_ratios=[1, 2.4, 1, 2.4])
    for i, (title, label, xs, start, direction, shown) in enumerate(sweeps):
        sketch, ax = axes[2 * (i // 3)][i % 3], axes[2 * (i // 3) + 1][i % 3]
        starts = [start(x) for x in xs]
        m, D, V = values(starts, [direction] * len(xs))
        ax.axhline(0, color='0.6', linewidth=0.8)
        ax.plot(xs, m, color='C0', label='max(d1, d2): flatEnds')
        ax.plot(xs, D, color='0.45', linestyle=':', linewidth=2, label='true distance, minus depth')
        ax.plot(xs, V, color='C2', label='trueDistance (blended)')
        ax.axvline(shown, color='0.85', zorder=0)
        ax.set(xlabel=label + ' (r)', ylabel='clearance (r)')
        ax.grid(alpha=0.25)
        for p, d, color in ((-LENGTH * X, X, '0.6'), (start(shown), direction, 'C2')):
            n = np.array([-d[1], d[0], 0])
            corners = np.array([p + n, p + LENGTH * d + n, p + LENGTH * d - n, p - n])
            sketch.fill(corners[:, 0], corners[:, 1], color=color, alpha=0.5)
        sketch.set_aspect('equal')
        sketch.axis('off')
        sketch.set_title(title, fontsize=10)
        print(f"{title}: largest step between positions {np.abs(np.diff(V)).max():.3f} (positions {xs[1] - xs[0]:.3f} apart)")
    axes[1][0].legend(fontsize=8)
    fig.tight_layout()
    os.makedirs(os.path.dirname(args.out) or '.', exist_ok=True)
    fig.savefig(args.out, dpi=110)
    print(f"Wrote {args.out}")


if __name__ == '__main__':
    main()
