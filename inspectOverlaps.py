"""
Inspect the pairs of a tree's parts whose round-ended clearance (tubeClearance) is
negative, next to KinematicTree's own verdict on each pair, to tell real collisions
from overlaps of the round-ended model only.

Usage:
    python inspectOverlaps.py <tree file> --configs <configs json> [--threshold T] [--flat-ends] [--show]

For every configuration and every pair KinematicTree checks (collisionCandidates, with
its path window) whose clearance is below T * r (default -1e-3), prints:
- the sampled clearance (tubeClearance, the optimizer's constraint) and the exact one
  (test_tubeClearance.referenceClearances), both treating tubes as round-ended,
- KinematicTree.collision's verdict on the pair (flat ends, the same window).
--flat-ends selects pairs by the flat-ended sampled clearance instead
(TreeClearance(flatEnds=True), KinematicTree's own measure), leaving out overlaps of
round end caps only; the exact clearance printed is still the round-ended one.
Then draws each such pair, saved to <tree file without extension>_overlaps.png:
- left: the whole tree in that configuration, the pair's two parts in color,
- right: close-up of the two parts as solid tubes (surfaces, flat end discs outlined
  in black), only the stretch the checker keeps for a windowed part, with the
  closest center-line points joined in red.
--show opens the figure in an interactive window as well (rotate with the mouse).
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

import argparse
import copy
import json

import numpy as np
import matplotlib.pyplot as plt

from KinematicTree import loadKinematicTree
from tubeClearance import buildTreeClearance, checkedPairs
from test_tubeClearance import referenceClearances

CLOSEUP_RADII = 5      # close-up shows center-line samples within this many r of the closest points


def tubeSurface(points, r, spokes=24):
    """A tube of radius r around a center line (points, evenly spaced): rings
    normal to the tangent, frames carried along by parallel transport."""
    t = np.gradient(points, axis=0)
    t /= np.maximum(np.linalg.norm(t, axis=1, keepdims=True), 1e-12)
    n = np.cross(t[0], [1.0, 0, 0] if abs(t[0][0]) < 0.9 else [0, 1.0, 0])
    n /= np.linalg.norm(n)
    ns = []
    for i in range(len(points)):
        n = n - (n @ t[i]) * t[i]
        n /= np.linalg.norm(n)
        ns.append(n)
    ns = np.array(ns)
    bs = np.cross(t, ns)
    a = np.linspace(0, 2 * np.pi, spokes + 1)
    ring = np.cos(a)[None, :, None] * ns[:, None, :] + np.sin(a)[None, :, None] * bs[:, None, :]
    return points[:, None, :] + r * ring       # (samples, spokes + 1, 3)


def endRings(points, r, spokes=48):
    out = []
    for p, q in ((points[0], points[1]), (points[-1], points[-2])):
        t = (p - q) / np.linalg.norm(p - q)
        n = np.cross(t, [1.0, 0, 0] if abs(t[0]) < 0.9 else [0, 1.0, 0])
        n /= np.linalg.norm(n)
        b = np.cross(t, n)
        a = np.linspace(0, 2 * np.pi, spokes + 1)
        out.append(p + r * (np.cos(a)[:, None] * n + np.sin(a)[:, None] * b))
    return out


def equalAxes(ax, points):
    mid = (points.max(axis=0) + points.min(axis=0)) / 2
    half = (points.max(axis=0) - points.min(axis=0)).max() / 2 + 1e-9
    ax.set(xlim=(mid[0] - half, mid[0] + half), ylim=(mid[1] - half, mid[1] + half),
           zlim=(mid[2] - half, mid[2] + half))
    ax.set_box_aspect((1, 1, 1))


def centerline(tube, keep=None, density=40):
    points = tube.interpolate(density=density)
    if keep is not None:
        arc = np.linspace(0, tube.length(), len(points))
        points = points[(arc >= keep[0]) & (arc <= keep[1])]
    return points


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('tree')
    parser.add_argument('--configs', required=True)
    parser.add_argument('--threshold', type=float, default=-1e-3)
    parser.add_argument('--flat-ends', action='store_true')
    parser.add_argument('--show', action='store_true')
    args = parser.parse_args()

    tree = loadKinematicTree(args.tree)
    with open(args.configs) as f:
        configurations = json.load(f)
    clearance, _, pairs = buildTreeClearance(tree, configurations, flatEnds=args.flat_ends)
    ends = 'flat ends' if args.flat_ends else 'round ends'
    sampled = clearance.evaluate()
    exact = referenceClearances(tree, configurations, pairs)

    found = []
    for c, configuration in enumerate(configurations):
        moved = copy.deepcopy(tree)
        moved.setConfiguration(list(configuration))
        candidates = checkedPairs(moved, pairs)
        for p in np.nonzero(sampled.clearance[c] < args.threshold * tree.r)[0]:
            _, _, tx, ty, keep = candidates[p]
            verdict = moved.collision(tx, ty, keepArc2=keep)
            found.append((c, p, moved, tx, ty, keep, verdict))
            print(f"config {c}  {clearance.pairLabels[p]}: sampled {sampled.clearance[c, p]:+.4f} ({ends}), "
                  f"exact {exact[c, p]:+.4f} (round ends); KinematicTree.collision: "
                  f"{'COLLISION' if verdict is not None else 'no collision'}"
                  + (f"; window keeps arc {keep[0]:.2f}-{keep[1]:.2f} of the second part "
                     f"(length {ty.length():.2f})" if keep is not None else ""))
    if not found:
        print(f"No pair below {args.threshold} r.")
        return

    fig = plt.figure(figsize=(13, 6 * len(found)))
    for row, (c, p, moved, tx, ty, keep, verdict) in enumerate(found):
        a, b = sampled.pointsA[c, p], sampled.pointsB[c, p]
        ax = fig.add_subplot(len(found), 2, 2 * row + 1, projection='3d')
        everything = []
        for objs in (moved.Joints, moved.Links):
            for obj in objs:
                if obj is not None and obj.length() > 1e-6:
                    pts = obj.interpolate(density=8)
                    everything.append(pts)
                    ax.plot(*pts.T, color='0.6', linewidth=1)
        for tube, color in ((tx, 'C0'), (ty, 'C1')):
            ax.plot(*tube.interpolate(density=8).T, color=color, linewidth=3)
        ax.plot(*zip(a, b), color='red', linewidth=2)
        equalAxes(ax, np.vstack(everything))
        ax.set_title(f"config {c}: whole tree", fontsize=9)

        ax = fig.add_subplot(len(found), 2, 2 * row + 2, projection='3d')
        shown = []
        for tube, color, kp in ((tx, 'C0', None), (ty, 'C1', keep)):
            pts = centerline(tube, kp)
            near = np.linalg.norm(pts - (a + b) / 2, axis=1) <= CLOSEUP_RADII * tree.r
            surf = tubeSurface(pts, tube.r)
            ax.plot_surface(surf[near, :, 0], surf[near, :, 1], surf[near, :, 2], color=color,
                            alpha=0.35, linewidth=0, shade=True)
            ax.plot(*pts[near].T, color=color, linewidth=1.5, linestyle='--')
            for ringPoints, end in zip(endRings(pts, tube.r), (pts[0], pts[-1])):
                if np.linalg.norm(end - (a + b) / 2) <= CLOSEUP_RADII * tree.r:
                    ax.plot(*ringPoints.T, color='black', linewidth=1.5)
            shown.append(surf[near].reshape(-1, 3))
        ax.plot(*zip(a, b), color='red', linewidth=3)
        ax.scatter(*np.array([a, b]).T, color='red', s=20)
        equalAxes(ax, np.vstack(shown))
        label = clearance.pairLabels[p]
        ax.set_title(f"config {c}: {label}\nsampled clearance ({ends}) {sampled.clearance[c, p]:+.4f}, "
                     f"exact round-ended {exact[c, p]:+.4f}; "
                     f"KinematicTree.collision: {'COLLISION' if verdict is not None else 'none'}\n"
                     f"blue = first, orange = second" + (" (windowed stretch only)" if keep is not None else "")
                     + "; black rings = flat ends", fontsize=9)
    fig.tight_layout()
    out = os.path.splitext(args.tree)[0] + ('_flatOverlaps.png' if args.flat_ends else '_overlaps.png')
    fig.savefig(out, dpi=110)
    print(f"Saved {out}")
    if args.show:
        plt.show()


if __name__ == '__main__':
    main()
