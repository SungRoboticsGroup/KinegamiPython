"""The PUMA's joint layout chosen progressively along the chain, for length alone.

    .venv/bin/python progressiveLayouts.py [--step 0.5] [--angles 24] [--out DIR]

For given poses, a joint's type affects only the links before and after it.  So with each joint's
slide along its axis and its turn about it on a grid, dynamic programming along the chain finds the
shortest total link length, keeping for each layout so far the shortest way to each state of the last joint.
All 64 layouts come out of one pass.  It ignores collisions, and the grid makes its lengths upper
bounds on the best without collisions, up to CSC paths the link solver misses (which it checks
against PathCSC.shortestCSC on random pairs).

A transverse joint's path crosses its axis at right angles (state: slide, turn); a coaxial joint's
runs along it, either way (state: slide, direction).  Both are 2 r long.

Writes DIR/progressive.json: per layout its length (without the tool's 2 r) and the joints' centers and
directions."""
import argparse, json, os, time
import numpy as np
from robotCases import LAYOUTS, _axisFrame, pumaAxes

HALF = 1.                       # half of a joint's length


def cscLengths(p1, d1, p2, d2, warmUp=8, newton=9, tolerance=1e-6):
    """Lengths of CSC paths (r = 1) between arrays of points and unit directions; inf where none was
    found.  With u the straight part's direction, an arc of angle a from d to u is the corner of two
    segments tan(a/2) long, so p2 - p1 = t1 d1 + (t1 + s + t2) u + t2 d2, t = tan(a/2): Newton's
    method for u, from three starts."""
    delta = p2 - p1
    best = np.full(delta.shape[:-1], np.inf)
    dot = lambda a, b: np.einsum('...i,...i->...', a, b)

    def tangents(u):
        c1, c2 = np.clip(dot(u, d1), -1, 1), np.clip(dot(u, d2), -1, 1)
        return np.sqrt((1 - c1) / np.maximum(1 + c1, 1e-9)), np.sqrt((1 - c2) / np.maximum(1 + c2, 1e-9)), c1, c2
    unit = lambda v: v / np.maximum(np.linalg.norm(v, axis=-1, keepdims=True), 1e-12)

    def residual(u):
        t1, t2, *_ = tangents(u)
        return unit(delta - t1[..., None] * d1 - t2[..., None] * d2) - u
    for start in (delta, d1 + d2 + .1 * delta, d1 - d2 + .1 * delta):
        u = unit(start)
        for _ in range(warmUp):
            u = unit(u + .5 * residual(u))
        for _ in range(newton):                             # on the sphere, derivatives by differences
            a = unit(np.cross(u, np.eye(3)[np.argmin(np.abs(u), axis=-1)]))
            b, h, F = np.cross(u, a), 1e-6, residual(u)
            Ja, Jb = (residual(unit(u + h * a)) - F) / h, (residual(unit(u + h * b)) - F) / h
            m11, m12, m21, m22, f1, f2 = dot(Ja, a), dot(Jb, a), dot(Ja, b), dot(Jb, b), dot(F, a), dot(F, b)
            det = m11 * m22 - m12 * m21
            det = np.where(np.abs(det) < 1e-9, 1e-9, det)
            x, y = (m12 * f2 - m22 * f1) / det, (m21 * f1 - m11 * f2) / det
            shrink = np.minimum(1, .5 / np.maximum(np.hypot(x, y), 1e-12))
            u = unit(u + (shrink * x)[..., None] * a + (shrink * y)[..., None] * b)
        t1, t2, c1, c2 = tangents(u)
        s = dot(delta - t1[..., None] * d1 - t2[..., None] * d2, u) - t1 - t2
        error = np.linalg.norm(t1[..., None] * d1 + (t1 + s + t2)[..., None] * u + t2[..., None] * d2 - delta, axis=-1)
        ok = (error < tolerance) & (s >= 0) & (c1 > -.999) & (c2 > -.999)
        best = np.where(ok, np.minimum(best, np.arccos(c1) + np.arccos(c2) + s), best)
    return best


def states(direction, point, kind, slides, angles):
    """(centers, path directions) of a joint's grid states."""
    if kind == 'C':
        ways = np.array([direction, -direction])
    else:
        F = _axisFrame(direction)
        a = np.arange(angles) * 2 * np.pi / angles
        ways = np.outer(np.cos(a), F[:, 0]) + np.outer(np.sin(a), F[:, 1])
    centers = point + slides[:, None] * direction
    return np.repeat(centers, len(ways), axis=0), np.tile(ways, (len(slides), 1))


def solve(step=.5, reach=8., angles=24):
    """{layout: (length, centers, directions)}"""
    directions, points = pumaAxes()
    slides = np.arange(-reach, reach + step / 2, step)
    grid = [{k: states(directions[i], points[i], k, slides, angles) for k in 'CT'} for i in range(6)]
    front = {k: (np.zeros(len(grid[0][k][0])), []) for k in 'CT'}          # layout so far: (length per state, back pointers)
    for i in range(1, 6):
        between = {}
        for a in 'CT':
            for b in 'CT':
                (ca, da), (cb, db) = grid[i - 1][a], grid[i][b]
                rows = [cscLengths((ca[j:j + 50] + HALF * da[j:j + 50])[:, None], da[j:j + 50, None], (cb - HALF * db)[None], db[None])
                        for j in range(0, len(ca), 50)]
                between[a, b] = np.concatenate(rows)
        new = {}
        for layout, (length, back) in front.items():
            for b in 'CT':
                total = length[:, None] + between[layout[-1], b]
                k = np.argmin(total, axis=0)
                new[layout + b] = (total[k, np.arange(total.shape[1])], back + [k])
        front = new
    result = {}
    for layout, (length, back) in front.items():
        k = int(np.argmin(length))
        chosen = [k]
        for b in reversed(back):
            chosen.insert(0, int(b[chosen[0]]))
        result[layout] = (float(length[k]), [grid[i][layout[i]][0][c].tolist() for i, c in enumerate(chosen)],
                          [grid[i][layout[i]][1][c].tolist() for i, c in enumerate(chosen)])
    return result


def designFrom(layout, centers, directions):
    """The PUMA design with these joints, their shortest links, and the tool."""
    from numpy import pi
    from spatialmath import SE3
    from Joint import CoaxialRevolute, EndTip, TransverseRevolute
    from KinematicChain import KinematicChain
    from robotCases import TOOL_GAP, TOOL_LENGTH
    axes, _ = pumaAxes()
    chain = None
    for i, kind in enumerate(layout):
        d, z = np.array(directions[i]), axes[i]
        if kind == 'T':
            joint = TransverseRevolute(1., SE3.Rt(np.column_stack([d, np.cross(z, d), z]), centers[i]), minAngle=-pi / 2, maxAngle=pi / 2)
        else:                                       # (its path runs along its z axis, which may be the reversed one)
            joint = CoaxialRevolute(1., SE3.Rt(_axisFrame(d), centers[i]), 2., -pi, pi)
        if chain is None:
            chain = KinematicChain(joint)
        else:
            chain.append(joint, relative=False, fixedPosition=True, fixedOrientation=True, safe=False)
    front = chain.Joints[-1].DistalDubinsFrame() @ SE3.Trans(TOOL_GAP + TOOL_LENGTH / 2, 0, 0)
    chain.append(EndTip(1., front, TOOL_LENGTH, pathIndex=0, fixedToParent=True), relative=False, fixedPosition=True,
                 fixedOrientation=True, safe=False)
    return chain


def checkLengths(n=300):
    """Against shortestCSC: the largest difference where both found a path, and how often only it, or a
    shorter one, was found."""
    from PathCSC import shortestCSC
    rng = np.random.default_rng(0)
    p = rng.uniform(-6, 6, (n, 3))
    d = rng.normal(size=(2, n, 3))
    d /= np.linalg.norm(d, axis=-1, keepdims=True)
    mine = cscLengths(np.zeros((n, 3)), d[0], p, d[1])
    theirs = []
    for i in range(n):
        path = shortestCSC(1., np.zeros(3), d[0][i], p[i], d[1][i], turnAngleLimit=np.pi - .05)
        theirs.append(path.length if np.linalg.norm(path.error) < 1e-3 and max(path.theta1, path.theta2) < np.pi else np.inf)
    theirs = np.array(theirs)
    return dict(pairs=n, same=int((np.abs(mine - theirs) < 1e-3).sum() + (np.isinf(mine) & np.isinf(theirs)).sum()),
                missedOrLonger=int((mine > theirs + 1e-3).sum()), shorter=int((mine < theirs - 1e-3).sum()),
                worst=float(np.nanmax(np.where(np.isfinite(mine) & np.isfinite(theirs), mine - theirs, 0))))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--step', type=float, default=.5)
    p.add_argument('--angles', type=int, default=24)
    p.add_argument('--out', default='save/overnight/2026-12-27/robots')
    args = p.parse_args()
    print('links against shortestCSC:', checkLengths(), flush=True)
    began = time.time()
    R = solve(args.step, angles=args.angles)
    print(f'{time.time() - began:.0f} s')
    os.makedirs(args.out, exist_ok=True)
    with open(os.path.join(args.out, 'progressive.json'), 'w') as f:
        json.dump({l: dict(length=R[l][0], centers=R[l][1], directions=R[l][2]) for l in LAYOUTS}, f, indent=1)
    for l in sorted(R, key=lambda l: R[l][0]):
        print(l, f'{R[l][0]:.2f}')
