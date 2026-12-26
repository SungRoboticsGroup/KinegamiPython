"""
The round outward ends of a tree (the root's proximal end, a leaf's distal end:
KinematicTree.isOutward), and what they change for one design.

    .venv/bin/python plotOutwardEnds.py BEFORE.tree AFTER.tree [--out FILE.png]

Left: a cut through a two-joint tree along its axis, where another tube's center line may
go (everywhere a joint half's distance is over r; dashed: with flat outward ends).
Middle: BEFORE around its root, in the plane of the root's axis and the nearest
stretch of the link that comes closest to the root's end.  Right: both whole designs.
"""
import argparse

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from spatialmath import SE3

from KinematicTree import JointHalf, KinematicTree, TransverseRevolute, isWaypoint, loadKinematicTree


def cut(ax):
    r = 1.0
    tree = KinematicTree(TransverseRevolute(r=r, Pose=SE3(), minAngle=-2, maxAngle=2))
    tree.addJoint(0, TransverseRevolute(r=r, Pose=SE3(9, 0, 0), minAngle=-2, maxAngle=2), relative=False, safe=False,
                  fixedPosition=True, fixedOrientation=True)
    x, y = np.meshgrid(np.linspace(-5, 14, 760), np.linspace(-4, 4, 320))
    P = np.stack([x.ravel(), y.ravel(), 0 * x.ravel()], axis=1)
    halves = [(i, w) for i in (0, 1) for w in ('proximal', 'distal')]

    def distance(outward):
        return np.min([JointHalf(tree.Joints[i], w, outward and tree.isOutward(i, w)).sdf(P) for i, w in halves], axis=0).reshape(x.shape)
    new, old = distance(True), distance(False)
    ax.contourf(x, y, new, levels=[-9, 0, r], colors=['C0', '#cfe0ee'])
    ax.contourf(x, y, np.where(new < 0, old, np.nan), levels=[0, 9], colors=['C1'])
    ax.contour(x, y, old, levels=[r], colors='0.3', linestyles='--', linewidths=1)
    ax.text(4.5, 0, 'inside the tree:\nflat ends', ha='center', va='center', fontsize=8)
    ax.set(aspect='equal', title='Blue: joints; orange: hemispheres added outward\npale: no other center line may enter (dashed: flat ends)',
           xlabel='r')


def nearRoot(ax, path):
    tree = loadKinematicTree(path)
    half = JointHalf(tree.Joints[0], 'proximal')
    base, out = half.endpoints()[0], -half.direction()
    lines = [np.asarray(link.interpolate(200)) for link in tree.Links[1:]]
    beyond = [np.where((p - base) @ out > 0.2, np.linalg.norm(p - base, axis=1), np.inf) for p in lines]
    k = int(np.argmin([d.min() for d in beyond]))
    i = int(np.argmin(beyond[k]))
    t = lines[k][min(i + 1, len(lines[k]) - 1)] - lines[k][max(i - 1, 0)]
    t -= (t @ out) * out
    t /= np.linalg.norm(t)
    near = lines[k][np.linalg.norm(lines[k] - base, axis=1) < 5]
    x, y = np.meshgrid(np.linspace(-4, 4, 320), np.linspace(-4, 4, 320))
    P = base + x.reshape(-1, 1) * t + y.reshape(-1, 1) * out
    link = tree.Links[k + 1].sdf(P).reshape(x.shape)
    root = JointHalf(tree.Joints[0], 'proximal').sdf(P).reshape(x.shape)
    ball = np.linalg.norm(P - base, axis=1).reshape(x.shape) - tree.r
    ax.contourf(x, y, np.where(root > 0, ball, np.nan), levels=[-9, 0], colors=['C1'], alpha=.9)
    ax.contourf(x, y, root, levels=[-9, 0], colors=['C0'])
    ax.contourf(x, y, link, levels=[-9, 0], colors=['0.55'], alpha=.75)
    ax.plot((near - base) @ t, (near - base) @ out, 'k-', lw=1)
    ax.set(aspect='equal', xlim=(-4, 4), ylim=(-4, 4), xlabel='r',
           title=f'Before: link {k + 1} (gray) lies across\nthe root\'s end (blue), in its hemisphere (orange)')


def design(ax, path, title):
    tree = loadKinematicTree(path)
    for link in tree.Links[1:]:
        ax.plot(*np.asarray(link.interpolate(60)).T, color='0.45', lw=2)
    for joint in tree.Joints:
        if not isWaypoint(joint):
            ax.plot(*np.array([joint.ProximalFrame().t, joint.DistalFrame().t]).T, color='C3', lw=4, solid_capstyle='butt')
    ax.scatter(*tree.Joints[0].Pose.t, color='C0', s=30, label='root')
    ax.set_aspect('equal')
    ax.tick_params(labelsize=6)
    ax.set_title(f'{title}: links {sum(link.path.length for link in tree.Links[1:]):.1f} r')


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('before')
    p.add_argument('after')
    p.add_argument('--out', default='save/outwardEnds.png')
    args = p.parse_args()
    fig = plt.figure(figsize=(15, 9))
    cut(fig.add_subplot(2, 2, 1))
    nearRoot(fig.add_subplot(2, 2, 2), args.before)
    design(fig.add_subplot(2, 2, 3, projection='3d'), args.before, 'Before')
    design(fig.add_subplot(2, 2, 4, projection='3d'), args.after, 'After')
    fig.tight_layout()
    fig.savefig(args.out, dpi=120)
    print(f'Wrote {args.out}')


if __name__ == '__main__':
    main()
