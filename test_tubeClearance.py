"""
Validation of tubeClearance.py.

- Geometry: on random trees in random configurations, every pair's clearance
  matches a reference computed independently from Kinegami's own geometry:
  the tree put into each configuration by setConfiguration, each link's
  center line built from its PathCSC (arcs and a straight), each joint half
  from JointHalf, with the same windows (collisionCandidates), and the
  distance between center lines found exactly (point-to-arc and
  point-to-segment distances, refined by 1-D minimization).  Agreement is
  limited by the polyline's chord error, spacing^2 / (8 r).
- Gradient: matches central finite differences in the optimizer's variables.
- Collision verdicts: every pair KinematicTree.collision reports as colliding
  has negative clearance; pairs with negative clearance that collision does
  not report are counted (they come from treating flat ends as round).
- Optimized trees: the body transforms of an optimized tree (joints moved
  along their axes) equal the original tree's, and clearances evaluated at
  the optimizer's final q match the reference on the rebuilt tree.

Run: python test_tubeClearance.py
"""
import copy
import sys
import os
import time

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.spatial import cKDTree

from KinematicTree import *
from LinkCSC import LinkCSC
from dubinsGradientDescent import clearanceErrorBudget, fromPathTree, optimizeTreeLength
from flatEndDistance import Piece, Tubes, distance, minimizeOverCenterLines, minimizeOverSurfaces
from tubeClearance import RiskySet, TreeClearance, buildTreeClearance, bodyTransforms, checkedPairs
from test_dubinsGradientDescent import randomTree

r = 1.0
SPACING = r / 20
GEOMETRY_TOL = 1.5 * SPACING ** 2 / (8 * r) + 1e-6   # chord error, plus Kinegami's own path error


# ---------------------------------------------------------------------------
# Independent reference: exact distances between Kinegami's center lines
# ---------------------------------------------------------------------------

class Segment:
    def __init__(self, a, b):
        self.a, self.b = np.asarray(a, float), np.asarray(b, float)
        self.length = float(np.linalg.norm(self.b - self.a))

    def at(self, s):                       # s: arc length from the start
        t = 0.0 if self.length == 0 else np.clip(s / self.length, 0, 1)
        return self.a + np.multiply.outer(t, self.b - self.a)

    def clipped(self, lo, hi):
        return Segment(self.at(lo), self.at(hi))

    def distance(self, X):
        d = self.b - self.a
        L2 = d @ d
        t = np.zeros(len(X)) if L2 == 0 else np.clip((X - self.a) @ d / L2, 0, 1)
        return np.linalg.norm(X - (self.a + np.outer(t, d)), axis=1)


class Arc:
    """Points c + R (cos a e1 + sin a e2) for a from a0 to a1 (in path order)."""
    def __init__(self, c, e1, e2, R, a0, a1):
        self.c, self.e1, self.e2, self.R = np.asarray(c, float), np.asarray(e1, float), np.asarray(e2, float), R
        self.e2 = self.e2 / np.linalg.norm(self.e2)
        self.e1 = self.e1 / np.linalg.norm(self.e1)
        self.n = np.cross(self.e1, self.e2)
        self.a0, self.a1 = a0, a1
        self.length = R * abs(a1 - a0)

    def angle(self, s):
        return self.a0 + np.sign(self.a1 - self.a0) * np.asarray(s) / self.R

    def at(self, s):
        a = self.angle(s)
        return self.c + self.R * (np.multiply.outer(np.cos(a), self.e1) + np.multiply.outer(np.sin(a), self.e2))

    def clipped(self, lo, hi):
        return Arc(self.c, self.e1, self.e2, self.R, float(self.angle(lo)), float(self.angle(hi)))

    def distance(self, X):
        u = X - self.c
        x1, x2, h = u @ self.e1, u @ self.e2, u @ self.n
        rho, phi = np.hypot(x1, x2), np.arctan2(x2, x1)
        lo, hi = min(self.a0, self.a1), max(self.a0, self.a1)
        inside = (phi >= lo) & (phi <= hi)
        d = np.sqrt((rho - self.R) ** 2 + h ** 2)
        ends = np.minimum(np.linalg.norm(X - self.at(0.0), axis=1),
                          np.linalg.norm(X - self.at(self.length), axis=1))
        return np.where(inside, d, ends)


def centerLine(tube):
    """Kinegami's center line of a collision object, as primitives in path order."""
    if isinstance(tube, LinkCSC):
        p = tube.path
        prims = []
        # A turn of (nearly) zero angle is a point; skip it, since PathCSC's circle
        # direction for it comes from a near-zero cross product and need not be a
        # unit vector (so the circle would not pass through the path).
        if p.theta1 > 1e-9:
            prims.append(Arc(p.circleCenter1, -p.w1, p.startDir, p.r, 0.0, p.theta1))
        if p.tMag > 0:
            prims.append(Segment(p.turn1end, p.turn1end + p.tMag * p.tUnit))
        if p.theta2 > 1e-9:
            prims.append(Arc(p.circleCenter2, -p.w2, -p.endDir, p.r, p.theta2, 0.0))
        return prims
    if isinstance(tube, JointHalf):
        return [Segment(*tube.endpoints())]
    pts = [np.asarray(tube.proximalPosition()), np.asarray(tube.Pose.t), np.asarray(tube.distalPosition())]   # a whole joint
    return [Segment(a, b) for a, b in zip(pts[:-1], pts[1:])]


def clip(prims, lo, hi):
    out, s = [], 0.0
    for prim in prims:
        a, b = max(lo, s), min(hi, s + prim.length)
        if b > a:
            out.append(prim.clipped(a - s, b - s))
        s += prim.length
    return out


def curveDistance(primsX, primsY):
    """min over points x of X of the distance from x to Y, exactly (dense
    samples, then bounded 1-D minimization around the best ones)."""
    if not primsX or not primsY:
        return np.inf

    def distTo(X):
        return np.min([prim.distance(np.atleast_2d(X)) for prim in primsY], axis=0)

    best = np.inf
    for prim in primsX:
        n = max(3, int(np.ceil(prim.length / (SPACING / 10))) + 1)
        s = np.linspace(0, prim.length, n)
        d = distTo(prim.at(s))
        for i in np.argsort(d)[:3]:
            a, b = s[max(0, i - 1)], s[min(n - 1, i + 1)]
            if b > a:
                res = minimize_scalar(lambda t: distTo(prim.at(t))[0], bounds=(a, b), method='bounded',
                                      options={'xatol': 1e-12})
                best = min(best, res.fun, d[i])
            else:
                best = min(best, d[i])
    return best


def referenceClearances(tree, configurations, pairs):
    """(C, P) reference clearances of buildTreeClearance's pairs, with the
    windows KinematicTree.collisionCandidates computes in each configuration
    (inf where it leaves a pair out, or where an object has no length, as
    KinematicTree.collision skips those)."""
    out = np.full((len(configurations), len(pairs)), np.inf)
    for c, configuration in enumerate(configurations):
        moved = copy.deepcopy(tree)
        moved.setConfiguration(list(configuration))
        for p, cand in enumerate(checkedPairs(moved, pairs)):
            if cand is None:
                continue
            _, _, tx, ty, keep = cand
            if tx.length() < 1e-5 or ty.length() < 1e-5:
                continue
            primsY = centerLine(ty)
            if keep is not None:
                primsY = clip(primsY, *keep)
            out[c, p] = curveDistance(centerLine(tx), primsY) - tx.r - ty.r
    return out


def roundEnds(tube):
    """Which ends of a part (start, end) are round: a joint half's outward one."""
    return tube.roundEnds if isinstance(tube, JointHalf) else (False, False)


def hemisphere(center, outward, radius, spacing):
    """Points on the half of a sphere on the side of `outward` (a unit vector)."""
    u = np.cross(outward, np.eye(3)[np.argmin(np.abs(outward))])
    u /= np.linalg.norm(u)
    v = np.cross(outward, u)
    n = max(4, int(np.ceil(np.pi / 2 * radius / spacing)))
    a = np.repeat(np.linspace(0, np.pi / 2, n + 1), 4 * n)
    b = np.tile(np.arange(4 * n) * np.pi / (2 * n), n + 1)
    return center + radius * (np.cos(a)[:, None] * outward + np.sin(a)[:, None] * (np.cos(b)[:, None] * u + np.sin(b)[:, None] * v))


def tubeSurfaceSamples(tube, spacing, spokes=96, discRings=12):
    """Points on a tube's surface: rings around its center line
    every `spacing` (frames carried by parallel transport) and its two end
    discs, filled (concentric rings and the center), or hemispheres where round."""
    line = tube.interpolate(density=1 / spacing)
    if len(line) < 2:
        return line
    # second order at the ends too: first-order differences there tilt the end
    # discs by half a sample angle (up to 6e-3 r at r/80)
    t = np.gradient(line, axis=0, edge_order=2 if len(line) > 2 else 1)
    t /= np.maximum(np.linalg.norm(t, axis=1, keepdims=True), 1e-300)
    n = np.cross(t[0], [1.0, 0, 0] if abs(t[0][0]) < 0.9 else [0, 1.0, 0])
    n /= np.linalg.norm(n)
    normals = []
    for i in range(len(line)):
        n = n - (n @ t[i]) * t[i]
        n /= np.linalg.norm(n)
        normals.append(n)
    normals = np.array(normals)
    binormals = np.cross(t, normals)
    a = np.linspace(0, 2 * np.pi, spokes, endpoint=False)
    ring = np.cos(a)[None, :, None] * normals[:, None, :] + np.sin(a)[None, :, None] * binormals[:, None, :]
    points = [(line[:, None, :] + tube.r * ring).reshape(-1, 3)]
    for i in (0, -1):
        if roundEnds(tube)[i]:
            points.append(hemisphere(line[i], t[i] if i else -t[i], tube.r, spacing))
            continue
        for rho in np.linspace(0, 1, discRings + 1)[:-1]:
            points.append(line[i] + tube.r * rho * ring[i])
    return np.vstack(points)


def flatReferenceClearance(tubeX, tubeY, keep=None, spacing=None, exact=False):
    """The clearance of two parts as KinematicTree.collision measures it, with
    its own sdfs (exact outside each part, flat-ended), from dense center-line
    samples: for a pair without a window max(d1, d2), d1 the smallest of
    tubeY's sdf at tubeX's center line less tubeX's radius (tubeX round,
    tubeY flat), d2 the other way round; for a windowed pair d2 alone over the
    kept stretch of tubeY's center line (the cut part stays round).  Each
    one-sided value is a lower bound on the true distance between the
    flat-ended solids.  (KinematicTree.collision then also lets two parts
    whose closest points are both within r of an end touch, unless their end
    discs cross: not modelled here.)
    exact (no window): the true distance between the flat-ended solids
    instead, from one part's sdf over the other's surface samples (sides and
    filled end discs)."""
    spacing = tubeX.r / 20 if spacing is None else spacing

    def centerLineOf(tube, keepArc=None):
        line = tube.interpolate(density=4 / spacing)
        if keepArc is None:
            return line
        arc = np.linspace(0, tube.length(), len(line))
        return line[(arc >= keepArc[0]) & (arc <= keepArc[1])]
    if keep is not None:
        kept = centerLineOf(tubeY, keep)
        return float(np.min(tubeX.sdf(kept))) - tubeY.r if len(kept) else np.inf
    if exact:
        return float(min(np.min(tubeY.sdf(tubeSurfaceSamples(tubeX, spacing))),
                         np.min(tubeX.sdf(tubeSurfaceSamples(tubeY, spacing)))))
    d1 = float(np.min(tubeY.sdf(centerLineOf(tubeX)))) - tubeX.r
    d2 = float(np.min(tubeX.sdf(centerLineOf(tubeY)))) - tubeY.r
    return max(d1, d2)


def randomConfigurations(tree, count, seed):
    rng = np.random.default_rng(seed)
    configs = [[j.state for j in tree.Joints]]
    for _ in range(count):
        configs.append([0.0 if isWaypoint(j) else rng.uniform(*j.stateRange()) for j in tree.Joints])
    return configs


TREES = {}


def trees():
    """Random trees, plus two of them optimized for length alone, which
    collide a lot (so overlapping pairs are well covered)."""
    if not TREES:
        for seed, n, branching in [(0, 4, 0.0), (1, 5, 0.5), (3, 7, 0.7), (11, 6, 0.5)]:
            TREES[f"seed{seed}_{n}joints"] = randomTree(seed, n, branching)
        for label in ["seed1_5joints", "seed11_6joints"]:
            TREES[label + "_shortened"] = optimizeTreeLength(TREES[label], collisionCheck='never')[0]
    return TREES


# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------

def testGeometry():
    worst, count, negative = 0.0, 0, 0
    for label, tree in trees().items():
        configs = randomConfigurations(tree, 3, seed=len(tree.Joints))
        clearance, model, pairs = buildTreeClearance(tree, configs, spacing=SPACING)
        result = clearance.evaluate()
        reference = referenceClearances(tree, configs, pairs)
        measured = np.isfinite(reference)
        # the same pairs measured (the path window as KinematicTree applies it)
        mismatch = np.argwhere(measured != np.isfinite(result.clearance))
        assert not len(mismatch), (f"{label}: {len(mismatch)} pairs measured by only one side, e.g. config "
                                   f"{mismatch[0][0]} {clearance.pairLabels[mismatch[0][1]]}: "
                                   f"{result.clearance[tuple(mismatch[0])]} vs {reference[tuple(mismatch[0])]}")
        err = np.abs(result.clearance - reference)[measured]
        if err.size:
            c, p = np.argwhere(measured)[np.argmax(err)]
            assert err.max() < GEOMETRY_TOL, \
                f"{label}: config {c}, {clearance.pairLabels[p]}: {result.clearance[c, p]:.6f} vs reference {reference[c, p]:.6f}"
            worst = max(worst, err.max())
        count += measured.sum()
        negative += (reference[measured] < 0).sum()
    return f"{count} pair clearances ({negative} overlapping), max error {worst:.1e} (tolerance {GEOMETRY_TOL:.1e})"


def testGradient():
    worst, count = 0.0, 0
    rng = np.random.default_rng(5)
    for label in ["seed0_4joints", "seed1_5joints"]:
        tree = trees()[label]
        configs = randomConfigurations(tree, 1, seed=1)
        clearance, model, _ = buildTreeClearance(tree, configs, spacing=SPACING)
        q0 = model.get_q() + 1e-3 * rng.standard_normal(model.n_total)   # off the exact tree too
        base = clearance.evaluate(q0)
        eps = 1e-6
        fd = np.zeros_like(base.gradient)
        for col in range(model.n_total):
            dq = np.zeros(model.n_total)
            dq[col] = eps
            fd[:, :, col] = (clearance.evaluate(q0 + dq).clearance - clearance.evaluate(q0 - dq).clearance) / (2 * eps)
        ok = np.isfinite(base.clearance)
        err = np.abs(fd - base.gradient)[ok]
        scale = 1 + np.abs(base.gradient)[ok]
        rel = err / scale
        c, p, col = np.argwhere(np.broadcast_to(ok[:, :, None], fd.shape))[np.argmax(rel)]
        assert rel.max() < 1e-5, (f"{label}: config {c}, {clearance.pairLabels[p]}, column {col}: "
                                  f"gradient {base.gradient[c, p, col]:.6e} vs finite difference {fd[c, p, col]:.6e}")
        worst = max(worst, rel.max())
        count += ok.sum()
    return f"{count} pair clearances x all columns, max error {worst:.1e}"


def testCollisionVerdicts():
    agree = roundOnly = 0
    for label, tree in trees().items():
        configs = randomConfigurations(tree, 3, seed=len(tree.Joints))
        clearance, model, pairs = buildTreeClearance(tree, configs, spacing=SPACING)
        result = clearance.evaluate()
        contact = -tree.CONTACT_TOLERANCE * tree.r
        for c, configuration in enumerate(configs):
            moved = copy.deepcopy(tree)
            moved.setConfiguration(list(configuration))
            for p, cand in enumerate(checkedPairs(moved, pairs)):
                if cand is None:
                    continue
                _, _, tx, ty, keep = cand
                kinegami = moved.collision(tx, ty, keepArc2=keep) is not None
                mine = result.clearance[c, p] < contact
                if kinegami:
                    assert result.clearance[c, p] < contact + GEOMETRY_TOL, \
                        f"{label}: config {c}, {clearance.pairLabels[p]} collides but clearance is {result.clearance[c, p]:.2e}"
                if kinegami == mine:
                    agree += 1
                elif mine:
                    roundOnly += 1
    return f"{agree} verdicts agree; {roundOnly} overlaps only with round ends (collision says no)"


def testOptimizedTree():
    tree = trees()["seed1_5joints"]
    configs = randomConfigurations(tree, 2, seed=7)
    optimized, run = optimizeTreeLength(tree, collisionCheck='never')
    G0, G1 = bodyTransforms(tree, configs), bodyTransforms(optimized, configs)
    gError = max(np.max(np.abs(G0[c][b] - G1[c][b])) for c in range(len(configs)) for b in G0[c])
    assert gError < 1e-6, f"body transforms changed by {gError:.2e} when the joints moved along their axes"

    # Built on the initial tree, evaluated at the optimum (links 241 -> 21 long,
    # so the path windows have moved): every pair as KinematicTree checks the
    # optimized tree, and as a TreeClearance built on the optimized tree.
    clearance, model, pairs = buildTreeClearance(tree, configs, spacing=SPACING)
    assert len(run.result.q_final) == model.n_total
    result = clearance.evaluate(run.result.q_final)
    reference = referenceClearances(optimized, configs, pairs)
    measured = np.isfinite(reference)        # pairs the window leaves out, links that shrank to nothing
    assert np.array_equal(measured, np.isfinite(result.clearance)), "measured pairs differ"
    err = np.abs(result.clearance - reference)[measured]
    # the split model's sections meet only to the final pass's tolerance (1e-5)
    assert err.max() < GEOMETRY_TOL + 1e-4, f"max error {err.max():.2e}"
    fresh, _, freshPairs = buildTreeClearance(optimized, configs, spacing=SPACING)
    assert freshPairs == pairs
    freshResult = fresh.evaluate()
    assert np.array_equal(np.isfinite(freshResult.clearance), measured)
    freshErr = np.abs(result.clearance - freshResult.clearance)[measured].max()
    assert freshErr < 2 * GEOMETRY_TOL + 1e-4, f"differs from a fresh build by {freshErr:.2e}"
    windowed = sum(np.isfinite(lo).sum() for lo in clearance.windows(model)[:1])
    overlapping = (reference[measured] < 0).sum()
    return (f"body transforms unchanged to {gError:.1e}; {measured.sum()} clearances at the optimum "
            f"({overlapping} overlapping, {windowed} windowed) match the reference to {err.max():.1e} "
            f"and a fresh build to {freshErr:.1e}")


def testSamplePoints():
    """TreeClearance.samplePoints lie on KinematicTree's center lines, in
    every configuration: each object's points are within 1e-3 of its own
    tube's center line sampled every 1e-3 (KinematicTree's interpolate).
    (The objects are the collision structure's, in its order:
    buildTreeClearance makes one per object.)"""
    worst, count = 0.0, 0
    for label in ["seed0_4joints", "seed1_5joints_shortened"]:
        tree = trees()[label]
        configs = randomConfigurations(tree, 2, seed=len(tree.Joints))
        clearance, model, _ = buildTreeClearance(tree, configs, spacing=SPACING)
        points = clearance.samplePoints(byObject=True)
        for c, configuration in enumerate(configs):
            moved = copy.deepcopy(tree)
            moved.setConfiguration(list(configuration))
            s = moved.buildCollisionMatrices()
            for k in range(len(s.objects)):
                tube = moved.collisionObjectTube(s, k)
                if tube.length() <= 1e-6:
                    continue
                dense = tube.interpolate(density=1000)
                err = cKDTree(dense).query(points[c][k])[0].max()
                assert err < 1e-3, f"{label}, config {c}, {s.label(k)}: a sample point is {err:.2e} off its center line"
                worst, count = max(worst, err), count + len(points[c][k])
    return f"{count} sample points on their own center lines to {worst:.1e}"


def testFlatReference():
    """flatReferenceClearance (KinematicTree.collision's own measure: the
    reference for flat end caps) on every pair within 0.5 r (round), in every
    configuration: never below the round clearance (flat-ended parts lie
    inside their capsules), never above the true flat-ended distance, and
    its verdict agrees with KinematicTree.collision's, apart from pairs
    within the sampling error (2e-3 r) of contact and pairs KinematicTree
    lets touch at their ends (closest points within r of an end of each)."""
    agree = borderline = attached = roundOnly = count = 0
    for label, tree in trees().items():
        configs = randomConfigurations(tree, 3, seed=len(tree.Joints))
        clearance, model, pairs = buildTreeClearance(tree, configs, spacing=SPACING)
        roundRef = referenceClearances(tree, configs, pairs)
        contact = -tree.CONTACT_TOLERANCE * tree.r
        for c, configuration in enumerate(configs):
            moved = copy.deepcopy(tree)
            moved.setConfiguration(list(configuration))
            for p, cand in enumerate(checkedPairs(moved, pairs)):
                if cand is None or not np.isfinite(roundRef[c, p]) or roundRef[c, p] > 0.5 * tree.r:
                    continue
                _, _, tx, ty, keep = cand
                flat = flatReferenceClearance(tx, ty, keep)
                count += 1
                where = f"{label}: config {c}, {clearance.pairLabels[p]}"
                assert flat >= roundRef[c, p] - 2e-3 * tree.r, f"{where}: flat {flat:.2e} below round {roundRef[c, p]:.2e}"
                if keep is None and flat > 0:
                    exact = flatReferenceClearance(tx, ty, exact=True)
                    assert flat <= exact + 2e-3 * tree.r, f"{where}: {flat:.2e} above the true distance {exact:.2e}"
                kinegami = moved.collision(tx, ty, keepArc2=keep) is not None
                mine = flat < contact
                if abs(flat - contact) < 2e-3 * tree.r:
                    borderline += 1
                elif mine and not kinegami:
                    attached += 1          # (checked below: both closest points near an end)
                else:
                    assert kinegami == mine, (f"{where}: flat {flat:.2e}, round {roundRef[c, p]:.2e}, "
                                              f"KinematicTree {'collides' if kinegami else 'clear'}")
                    agree += 1
                roundOnly += (roundRef[c, p] < contact) and not mine
    return (f"{count} pairs within 0.5 r: {agree} verdicts agree with KinematicTree, {attached} overlap but "
            f"KinematicTree lets them touch at their ends, {borderline} within 2e-3 r of contact not judged; "
            f"{roundOnly} overlap with round ends only")


def flatDistance(prims, radius, X, rounded=(False, False)):
    """The distance from points X to a flat-ended tube around prims, written
    independently of flatEndDistance: exact outside; inside, minus the depth
    to the sides and the two end discs.  rounded: which of its ends (start,
    end) have a ball instead."""
    X = np.atleast_2d(X)
    prims = [p for p in prims if p.length > 1e-12]
    side, disc, ends = np.full(len(X), np.inf), np.full(len(X), np.inf), np.full(len(X), np.inf)
    for k, p in enumerate(prims):
        if isinstance(p, Segment):
            t = (p.b - p.a) / p.length
            along = (X - p.a) @ t
            within = (along >= 0) & (along <= p.length)
            tangents = t, t
        else:
            u = X - p.c
            phi = np.arctan2(u @ p.e2, u @ p.e1)
            within = (phi >= min(p.a0, p.a1)) & (phi <= max(p.a0, p.a1))
            tangents = [np.sign(p.a1 - p.a0) * (np.cos(a) * p.e2 - np.sin(a) * p.e1) for a in (p.a0, p.a1)]
        side = np.where(within, np.minimum(side, p.distance(X) - radius), side)
        for e, (s, n) in enumerate(zip((0.0, p.length), tangents)):
            rel = X - p.at(s)
            axial = rel @ n
            rho = np.linalg.norm(rel - np.outer(axial, n), axis=1)
            d = np.hypot(axial, np.maximum(rho - radius, 0))
            disc = np.minimum(disc, d)
            if (k, e) in ((0, 0), (len(prims) - 1, 1)):
                if rounded[e]:                          # the ball beyond the end's plane; no surface there
                    beyond = axial >= 0 if e else axial <= 0
                    side = np.where(beyond, np.minimum(side, np.linalg.norm(rel, axis=1) - radius), side)
                else:
                    ends = np.minimum(ends, d)
    return np.where(side < 0, np.maximum(side, -ends), np.minimum(side, disc))


def isCapsule(tube):
    """Whether KinematicTree measures this part as a capsule (whole joints)."""
    return not isinstance(tube, (LinkCSC, JointHalf))


def exactFlatMeasure(tubeX, tubeY, keep=None):
    """KinematicTree.collision's measure (max(d1, d2), or d2 alone for a
    windowed pair) with exact flat-ended distances to Kinegami's own arcs and
    straights: dense samples of each center line, the best refined by bounded
    1-D minimization."""
    def oneSided(primsRound, radiusRound, primsFlat, radiusFlat, tube):
        solid = ((lambda prims, radius, X: np.min([p.distance(np.atleast_2d(X)) for p in prims], axis=0) - radius) if isCapsule(tube)
                 else lambda prims, radius, X: flatDistance(prims, radius, X, roundEnds(tube)))
        best = np.inf
        for p in primsRound:
            if p.length <= 1e-12:
                continue
            n = max(5, int(np.ceil(p.length / (radiusRound / 100))) + 1)
            s = np.linspace(0, p.length, n)
            d = solid(primsFlat, radiusFlat, p.at(s))
            best = min(best, d.min())
            for i in np.argsort(d)[:3]:
                best = min(best, minimize_scalar(lambda x: solid(primsFlat, radiusFlat, p.at(x))[0],
                                                 bounds=(s[max(0, i - 1)], s[min(n - 1, i + 1)]), method='bounded',
                                                 options={'xatol': 1e-11}).fun)
        return best - radiusRound
    X, Y = centerLine(tubeX), centerLine(tubeY)
    if keep is not None:
        return oneSided(clip(Y, *keep), tubeY.r, X, tubeX.r, tubeX)
    return max(oneSided(X, tubeX.r, Y, tubeY.r, tubeY), oneSided(Y, tubeY.r, X, tubeX.r, tubeX))


def smallestFlatClearances(tree, configurations):
    """Per configuration, the smallest clearance over KinematicTree's pairs by
    its own measure with exact flat-ended distances (exactFlatMeasure): the
    check of a collision-avoiding result (inf without pairs).  Only the pairs
    TreeClearance puts within 2e-3 r of the smallest are measured, more than
    its error budget (4.7e-4 r)."""
    clearance, _, pairs = buildTreeClearance(tree, configurations, spacing=tree.r / 20, flatEnds=True)
    sampled = clearance.evaluate().clearance
    out = np.full(len(configurations), np.inf)
    for c, configuration in enumerate(configurations):
        moved = copy.deepcopy(tree)
        moved.setConfiguration(list(configuration))
        candidates = checkedPairs(moved, pairs)
        # (KinematicTree leaves out a pair whose window leaves only a sliver of
        # a link, which TreeClearance measures)
        d = np.where([k is None for k in candidates], np.inf, sampled[c])
        near = np.nonzero(np.isfinite(d) & (d <= d.min() + 2e-3 * tree.r))[0]
        if len(near):
            out[c] = min(exactFlatMeasure(*candidates[p][2:5]) for p in near)
    return out


def sideSurface(prims, radius, spacing, spokes=180):
    """Points on a tube's side, both rims of each primitive included."""
    angles = np.arange(spokes) * 2 * np.pi / spokes
    out = []
    for p in prims:
        if p.length <= 1e-12:
            continue
        s = np.linspace(0, p.length, max(2, int(np.ceil(p.length / spacing)) + 1))
        if isinstance(p, Segment):
            t = (p.b - p.a) / p.length
            u = np.cross(t, np.eye(3)[np.argmin(np.abs(t))])
            u = np.broadcast_to(u / np.linalg.norm(u), (len(s), 3))
            v = np.cross(t, u)
        else:
            u = (p.at(s) - p.c) / p.R
            v = np.broadcast_to(np.cross(p.e1, p.e2), u.shape)
        ring = np.cos(angles)[None, :, None] * u[:, None] + np.sin(angles)[None, :, None] * v[:, None]
        out.append((p.at(s)[:, None] + radius * ring).reshape(-1, 3))
    return np.concatenate(out)


def surfaceDistance(X, rX, Y, rY, spacing=0.02, roundX=(False, False), roundY=(False, False)):
    """The smallest signed distance from the side surface of either flat-ended
    tube, or the center of an end disc, to the other, by dense samples and flatDistance: independent of
    flatEndDistance, and never below the true minimum.  roundX, roundY: which of their ends are
    round (their balls' own distances are not included: see trueMeasure)."""
    def centers(prims, rounded):
        kept = [p for p in prims if p.length > 1e-12]
        return np.array([c for c, is_ in zip((kept[0].at(0.0), kept[-1].at(kept[-1].length)), rounded) if not is_]).reshape(-1, 3)
    return min(flatDistance(Y, rY, np.concatenate([sideSurface(X, rX, spacing * rX), centers(X, roundX)]), roundY).min(),
               flatDistance(X, rX, np.concatenate([sideSurface(Y, rY, spacing * rY), centers(Y, roundY)]), roundX).min())


def trueMeasure(tubeX, tubeY, keep=None):
    """The distance between two parts as TreeClearance(trueDistance=True)
    defines it, on their exact center lines: (m, D), m from exactFlatMeasure,
    D by surfaceDistance (a cut end is round, as is an outward one; pairs with a capsule: m)."""
    m = exactFlatMeasure(tubeX, tubeY, keep)
    if isCapsule(tubeX) or isCapsule(tubeY):
        return m, m
    X, Y = centerLine(tubeX), centerLine(tubeY)
    roundX, roundY = roundEnds(tubeX), roundEnds(tubeY)
    ownY = roundY
    if keep is not None:
        length = sum(p.length for p in Y)
        Y = clip(Y, *keep)
        cut = keep[0] > 1e-9, keep[1] < length - 1e-9
        ownY = tuple(b and not a for a, b in zip(cut, roundY))
        roundY = tuple(a or b for a, b in zip(cut, roundY))

    def balls(prims, radius, rounded, other, radiusOther, roundOther):
        kept = [p for p in prims if p.length > 1e-12]
        return [flatDistance(other, radiusOther, point, roundOther)[0] - radius
                for is_, point in zip(rounded, (kept[0].at(0.0), kept[-1].at(kept[-1].length))) if is_]
    # (a cut end is round only as seen from the other part: its own solid goes on there)
    return m, max(m, min([surfaceDistance(X, tubeX.r, Y, tubeY.r, roundX=roundX, roundY=ownY)]
                         + balls(Y, tubeY.r, roundY, X, tubeX.r, roundX) + balls(X, tubeX.r, roundX, Y, tubeY.r, roundY)))


def smallestTrueClearances(tree, configurations):
    """Per configuration, the smallest true distance over KinematicTree's
    pairs (trueMeasure; dense samples, so up to about 1e-4 r too large when
    apart): the check of a result with trueDistance=True, as
    smallestFlatClearances."""
    clearance, _, pairs = buildTreeClearance(tree, configurations, spacing=tree.r / 20, flatEnds=True, trueDistance=True)
    sampled = clearance.evaluate().clearance
    out = np.full(len(configurations), np.inf)
    for c, configuration in enumerate(configurations):
        moved = copy.deepcopy(tree)
        moved.setConfiguration(list(configuration))
        candidates = checkedPairs(moved, pairs)
        # (KinematicTree leaves out a pair whose window leaves only a sliver of
        # a link, which TreeClearance measures)
        d = np.where([k is None for k in candidates], np.inf, sampled[c])
        near = np.nonzero(np.isfinite(d) & (d <= d.min() + 2e-3 * tree.r))[0]
        if len(near):
            out[c] = min(trueMeasure(*candidates[p][2:5])[1] for p in near)
    return out


def exactKinegamiMeasure(tubeX, tubeY, spacing=None):
    """KinematicTree.collision's measure for a pair without a window,
    max(d1, d2), with exact flat-ended distances instead of its sdfs (its
    link sdf is a lower bound outside a bend): d1 the distance from tubeX's
    center line to tubeY's surface samples (sides and filled end discs) less
    tubeX's radius, d2 the other way round.  For separated parts only (a
    center line inside the other part is not detected)."""
    spacing = tubeX.r / 80 if spacing is None else spacing
    d1 = cKDTree(tubeSurfaceSamples(tubeY, spacing)).query(tubeX.interpolate(density=1 / spacing))[0].min() - tubeX.r
    d2 = cKDTree(tubeSurfaceSamples(tubeX, spacing)).query(tubeY.interpolate(density=1 / spacing))[0].min() - tubeY.r
    return max(d1, d2)


def testFlatDistance():
    """flatEndDistance against flatDistance (the independent formula) on random
    tubes of arcs and straights: distances and minima over center lines to
    rounding, normals against finite differences, and continuity (moving a
    point changes its distance by at most the motion, also through end discs)."""
    rng = np.random.default_rng(3)

    def randomTube():
        R = np.linalg.qr(rng.standard_normal((3, 3)))[0]
        x, t, n, prims = rng.uniform(-3, 3, 3), R[0], R[1], []
        for kind in rng.choice(['asa', 'as', 'sa', 's', 'a', 'aa']):
            if kind == 's':
                prims.append(Segment(x, x + rng.uniform(0.05, 5) * t))
                x = prims[-1].b
            else:
                turn, roll = rng.uniform(0.05, np.pi), rng.uniform(0, 2 * np.pi)
                toCenter = np.cos(roll) * n + np.sin(roll) * np.cross(t, n)
                prims.append(Arc(x + toCenter, -toCenter, t, 1.0, 0.0, turn))
                x = prims[-1].at(prims[-1].length)
                t, n = np.sin(turn) * toCenter + np.cos(turn) * t, np.cos(turn) * toCenter - np.sin(turn) * t
        return prims

    def pieces(prims):
        return [Piece(p.a, np.zeros(3), (p.b - p.a) / p.length, 0.0, p.length) if isinstance(p, Segment)
                else Piece(p.c, p.e1, p.e2, p.R, p.length) for p in prims]
    N = 60
    rounds, flats = [randomTube() for _ in range(N)], [randomTube() for _ in range(N)]
    tubes = Tubes([pieces(p) for p in rounds + flats], np.ones(2 * N))
    row = np.repeat(np.arange(N), 200)
    X = rng.uniform(-5, 5, (len(row), 3))
    got = distance(tubes, row, X)
    want = np.concatenate([flatDistance(rounds[i], 1.0, X[row == i]) for i in range(N)])
    pointErr = np.abs(got.distance - want).max()
    assert pointErr < 1e-6, pointErr                    # (coincident discs: ties within 1e-7)
    h = 1e-6
    fd = np.stack([(distance(tubes, row, X + h * e, False) - distance(tubes, row, X - h * e, False)) / (2 * h)
                   for e in np.eye(3)], axis=1)
    off = np.abs(fd - got.normal).max(axis=1) > 1e-4
    assert off.mean() < 1e-3, f"{off.sum()} normals differ"  # (points within h of a crease)
    step = 1e-3 * rng.standard_normal(X.shape)
    change = np.abs(distance(tubes, row, X + step, False) - got.distance)
    assert np.all(change <= np.linalg.norm(step, axis=1) + 1e-6)

    tx, ty = np.arange(N), np.arange(N) + N
    value, _ = minimizeOverCenterLines(tubes, tx, ty, np.zeros(N), tubes.S[tx, -1], SPACING)
    dense = np.array([min(flatDistance(flats[i], 1.0, p.at(np.linspace(0, p.length, 4000))).min() for p in rounds[i])
                      for i in range(N)])
    # never above the dense samples' minimum, and below it by their spacing's error only
    assert np.all(value <= dense + 1e-9), (value - dense).max()
    apart = dense > 0.05
    assert np.all((dense - value)[apart] < 1e-4), (dense - value)[apart].max()
    return f"{len(X)} points to {pointErr:.1e}, {N} minima over center lines ({apart.sum()} apart)"


def testFlatEnds():
    """TreeClearance(flatEnds=True), on every pair within r (round), in every
    configuration of the test trees: never below the round clearance; equal
    to KinematicTree.collision's measure with exact flat-ended distances
    (exactFlatMeasure), never above it by more than the error budget's
    sampling terms (flat values are exact; where the round clearance is used,
    its chords are not); at most the surface-sampled measure
    (exactKinegamiMeasure, an independent upper bound) likewise; and its
    verdict agrees with KinematicTree.collision's except where KinematicTree's
    link sdf (a lower bound outside bends) or its end-to-end exemption decides
    (counted)."""
    budget = clearanceErrorBudget(r, SPACING, 1e-4, 0.0, 6e-4)
    allowed = budget['chord'] + budget['parallel']
    worst, worstBelow, count, sampled, agree, disagree = 0.0, 0.0, 0, 0, 0, []
    for label, tree in trees().items():
        configs = randomConfigurations(tree, 3, seed=len(tree.Joints))
        flat, model, pairs = buildTreeClearance(tree, configs, spacing=SPACING, flatEnds=True)
        rnd, _, _ = buildTreeClearance(tree, configs, spacing=SPACING)
        f, r_ = flat.evaluate(), rnd.evaluate()
        assert np.array_equal(np.isfinite(f.clearance), np.isfinite(r_.clearance))
        measured = np.isfinite(f.clearance)
        assert np.all(f.clearance[measured] >= r_.clearance[measured] - 1e-12), f"{label}: flat below round"
        contact = -tree.CONTACT_TOLERANCE * tree.r
        for c, configuration in enumerate(configs):
            moved = copy.deepcopy(tree)
            moved.setConfiguration(list(configuration))
            for p, cand in enumerate(checkedPairs(moved, pairs)):
                if cand is None or not measured[c, p] or r_.clearance[c, p] > tree.r:
                    continue
                _, _, tx, ty, keep = cand
                where = f"{label}: config {c}, {flat.pairLabels[p]}: {f.clearance[c, p]:.6f} (round {r_.clearance[c, p]:.6f})"
                exact = exactFlatMeasure(tx, ty, keep)
                over = f.clearance[c, p] - exact
                assert -allowed * tree.r < over < allowed * tree.r, f"{where} vs exact {exact:.6f}"
                worst, worstBelow, count = max(worst, over), min(worstBelow, over), count + 1
                if r_.clearance[c, p] > 0.5 * tree.r:
                    continue
                if keep is None and f.clearance[c, p] > 0.01 * tree.r:
                    surface = exactKinegamiMeasure(tx, ty)
                    assert -2e-3 * tree.r < f.clearance[c, p] - surface < allowed * tree.r, f"{where} vs surface samples {surface:.6f}"
                    sampled += 1
                kinegami = moved.collision(tx, ty, keepArc2=keep) is not None
                if abs(f.clearance[c, p] - contact) > 2e-3 * tree.r:
                    if kinegami == (f.clearance[c, p] < contact):
                        agree += 1
                    else:
                        disagree.append(f"{label} config {c} {flat.pairLabels[p]}: {f.clearance[c, p]:+.3f}, "
                                        f"KinematicTree {'collides' if kinegami else 'clear'}")
    assert len(disagree) <= 2, disagree
    return (f"{count} pairs match the exact measure within {worstBelow:+.1e} .. {worst:+.1e} (allowed {allowed:.1e}; {sampled} also "
            f"checked against surface samples); {agree} verdicts agree with KinematicTree, {len(disagree)} differ "
            f"({'; '.join(disagree)})")


def treeWithEnds(seed, nJoints):
    """A random tree with a tip or a gripper added to every leaf, each centered
    1.2 to 2.6 r from a random link's center line, so that they come near or
    into contact."""
    tree = randomTree(seed, nJoints, 0.5)
    rng = np.random.default_rng(seed)
    np.random.seed(seed)                                # SE3.Rand
    for k, leaf in enumerate([i for i, children in enumerate(tree.Children) if not children]):
        links = [link for i, link in enumerate(tree.Links) if i and i != leaf and link.path.length > 1]
        line = links[rng.integers(len(links))].interpolate(density=10)
        away = rng.standard_normal(3)
        center = line[rng.integers(len(line))] + rng.uniform(1.2, 2.6) * r * away / np.linalg.norm(away)
        pose = SE3(center) * SE3.Rand()
        tree.addJoint(leaf, EndTip(r, pose, 1.5) if (k + seed) % 2 else
                      ParallelJawGripper(r, pose, 1.0, (3, 2, 0.5), (0.5, 1, 1), 1.5), relative=False, safe=False,
                      fixedPosition=True, fixedOrientation=True)
    return tree


def testWholeJoints():
    """Tips and end effectors: capsules both in KinematicTree and in the
    clearance.  On random trees with a tip or a gripper on every leaf near
    another part: the clearances match exactFlatMeasure, and no pair KinematicTree reports is measured clear."""
    counts, worst, stricter = {}, 0.0, 0
    colliding = 0
    for seed, n in [(0, 3), (1, 4), (2, 4), (4, 3), (5, 4), (6, 3)]:
        tree = treeWithEnds(seed, n)
        configs = randomConfigurations(tree, 3, seed=seed)
        flat, _, pairs = buildTreeClearance(tree, configs, spacing=SPACING, flatEnds=True)
        f = flat.evaluate().clearance
        for c, configuration in enumerate(configs):
            moved = copy.deepcopy(tree)
            moved.setConfiguration(list(configuration))
            for p, cand in enumerate(checkedPairs(moved, pairs)):
                if cand is None or not f[c, p] <= r or not (isCapsule(cand[2]) or isCapsule(cand[3])):
                    continue
                where = f"seed{seed} config {c} {flat.pairLabels[p]}"
                exact = exactFlatMeasure(*cand[2:5])
                assert abs(f[c, p] - exact) < GEOMETRY_TOL, f"{where}: {f[c, p]:.6f} vs {exact:.6f}"
                worst = max(worst, abs(f[c, p] - exact))
                for tube in cand[2:4]:
                    if isCapsule(tube):
                        counts[type(tube).__name__] = counts.get(type(tube).__name__, 0) + 1
                kinegami = moved.collision(*cand[2:4], keepArc2=cand[4]) is not None
                assert not kinegami or f[c, p] < GEOMETRY_TOL, f"{where}: KinematicTree collides, clearance {f[c, p]:.6f}"
                colliding += kinegami
                stricter += (not kinegami) and f[c, p] < -2e-3
    assert len(counts) == 2 and min(counts.values()) >= 5 and colliding >= 5, (counts, colliding)
    return f"{counts} pairs match to {worst:.1e}, {colliding} collide by KinematicTree; {stricter} overlap only by the clearance (end-to-end exemption)"


def testFlatEndsGradient():
    """flatEnds gradients against finite differences on the pairs flat ends
    change, at every column (one-sided at variables on a bound: the shortened
    trees have zero-length straights and arcs, and below their bound the
    geometry is one the optimizer never reaches)."""
    worst, checked = 0.0, 0
    for label in ["seed0_4joints", "seed1_5joints_shortened"]:
        tree = trees()[label]
        configs = randomConfigurations(tree, 2, seed=len(tree.Joints))
        flat, model, _ = buildTreeClearance(tree, configs, spacing=SPACING, flatEnds=True)
        rnd, _, _ = buildTreeClearance(tree, configs, spacing=SPACING)
        q0 = model.get_q().copy()
        base, baseRound = flat.evaluate(q0), rnd.evaluate(q0)
        changed = np.argwhere(np.isfinite(base.clearance) & (base.clearance > baseRound.clearance + 1e-9))
        lower, upper = q0 <= model.q_min + 1e-12, q0 >= model.q_max - 1e-12
        h = 1e-6
        for col in range(model.n_total):
            if lower[col] or upper[col]:
                sign = 1.0 if lower[col] else -1.0
                q = q0.copy()
                q[col] += sign * h
                fd = sign * (flat.evaluate(q).clearance - base.clearance) / h
                tol = 1e-3                              # first order
            else:
                qp, qm = q0.copy(), q0.copy()
                qp[col] += h
                qm[col] -= h
                fd = (flat.evaluate(qp).clearance - flat.evaluate(qm).clearance) / (2 * h)
                tol = 1e-4
            for c, p in changed:
                err = abs(fd[c, p] - base.gradient[c, p, col])
                assert err < tol, f"{label}: config {c}, {flat.pairLabels[p]}, column {col}: {fd[c, p]:.6g} vs {base.gradient[c, p, col]:.6g}"
                worst = max(worst, err)
        checked += len(changed)
    return f"{checked} changed pairs x all columns: max error {worst:.1e}"


def treesNearEnds():
    """Random three-joint trees whose third joint, and the link into it, pass near the
    outward ends: the root's and the first leaf's."""
    from KinematicTree import KinematicTree, TransverseRevolute, Prismatic
    out = []
    for seed in range(24):
        rng = np.random.default_rng(seed)
        np.random.seed(seed)                            # SE3.Rand

        def joint(pose):
            if rng.random() < 0.5:
                return TransverseRevolute(r=r, Pose=pose, minAngle=-np.pi / 2, maxAngle=np.pi / 2)
            return Prismatic(r=r, neutralLength=3, minLength=1, maxLength=5, Pose=pose)
        try:
            tree = KinematicTree(joint(SE3()), maxAnglePerElbow=np.pi / 10)
            tree.addJoint(0, joint(SE3(9, 3, 2) * SE3.Rand()), relative=False, safe=False, fixedPosition=True, fixedOrientation=True)
            node, end = (0, 'proximal') if seed % 2 else (1, 'distal')
            half = JointHalf(tree.Joints[node], end)
            center = half.endpoints()[0 if end == 'proximal' else 1]
            outward = half.direction() * (-1 if end == 'proximal' else 1)
            side = np.cross(outward, rng.standard_normal(3))
            side /= np.linalg.norm(side)
            tilt = rng.uniform(-1, 1)                   # from straight behind the end to beside it
            away = np.cos(tilt) * outward + np.sin(tilt) * side
            pose = SE3(center + rng.uniform(1.0, 2.6) * r * away) * SE3.Rand()
            tree.addJoint(0, joint(pose), relative=False, safe=False, fixedPosition=True, fixedOrientation=True)
        except ValueError:                              # a link that cannot be built
            continue
        out.append((seed, tree, (node, end)))
    return out


def testOutwardEnds():
    """The tree's outward ends (the root's proximal, a leaf's distal) are round, in KinematicTree
    and in the clearance; ends inside the tree are flat.  On random joints and links near outward
    ends: KinematicTree.collision and the clearance's sign agree (no exemption at a round end), the
    clearance matches exactFlatMeasure, the ball alone never overlaps where the clearance is
    positive, and gradients match finite differences."""
    counts, worst, worstGradient, gradients = dict(pairs=0, atEnd=0, collide=0, clear=0, onlyRound=0), 0.0, 0.0, 0
    for seed, tree, (node, end) in treesNearEnds():
        structure = tree.buildCollisionMatrices()
        for k, (kind, i, which) in enumerate(structure.objects):
            if kind == 'half':
                expected = (which == 'proximal' and i == 0, which == 'distal' and not tree.Children[i])
                assert tree.collisionObjectTube(structure, k).roundEnds == expected, (seed, i, which)
        configs = [[0.0] * len(tree.Joints)]
        flat, model, pairs = buildTreeClearance(tree, configs, spacing=SPACING, flatEnds=True)
        true, _, _ = buildTreeClearance(tree, configs, spacing=SPACING, flatEnds=True, trueDistance=True)
        q0 = model.get_q().copy()
        base, baseTrue = flat.evaluate(q0), true.evaluate(q0)
        moved = copy.deepcopy(tree)
        moved.setConfiguration(configs[0])
        ends = []
        for p, cand in enumerate(checkedPairs(moved, pairs)):
            if cand is None or not base.clearance[0, p] < r:
                continue
            _, _, tx, ty, keep = cand
            f, where = base.clearance[0, p], f"seed {seed}, {flat.pairLabels[p]}: {base.clearance[0, p]:.5f}"
            exact = exactFlatMeasure(tx, ty, keep)
            worst = max(worst, abs(f - exact))
            assert abs(f - exact) < 6e-4 * r, f"{where} vs exact {exact:.5f}"
            _, D = trueMeasure(tx, ty, keep)
            if D > 0.02 * r and f < TreeClearance.TRUE_REACH_RADII[0] * r:
                assert -1e-3 * r < baseTrue.clearance[0, p] - D < 6e-4 * r, f"{where}, true {baseTrue.clearance[0, p]:.5f} vs {D:.5f}"
            counts['pairs'] += 1
            # the pair's distance at the outward end's ball
            touching = [(tube, other) for tube, other in ((tx, ty), (ty, tx)) if isinstance(tube, JointHalf) and tube.joint is moved.Joints[node]
                        and tube.which == end and any(tube.roundEnds)]
            if not touching or keep is not None:
                continue
            (tube, other), = touching
            ball = flatDistance(centerLine(other), other.r, tube.endpoints()[0 if end == 'proximal' else 1], roundEnds(other))[0] - r
            if ball > r / 2:
                continue
            counts['atEnd'] += 1
            assert ball >= f - 6e-4 * r or f < 0, f"{where}: ball {ball:.5f}"
            collides = moved.collision(tx, ty, keepArc2=keep) is not None
            if ball < -2e-3 * r:
                assert collides and f < 0, f"{where}: the ball overlaps by {-ball:.4f}, KinematicTree {collides}"
                asFlat = [JointHalf(t.joint, t.which) if isinstance(t, JointHalf) else t for t in (tx, ty)]
                counts['onlyRound'] += moved.collision(*asFlat) is None
            elif f > 2e-3 * r:
                assert not collides, f"{where}: KinematicTree collides"
            counts['collide' if collides else 'clear'] += 1
            ends.append(p)
        h = 1e-6
        inside = np.nonzero((q0 > model.q_min + 1e-5) & (q0 < model.q_max - 1e-5))[0]
        for col in inside if ends else ():
            qp, qm = q0.copy(), q0.copy()
            qp[col] += h
            qm[col] -= h
            for clearance, at in ((flat, base), (true, baseTrue)):
                a, b = clearance.evaluate(qp).clearance[0, ends], clearance.evaluate(qm).clearance[0, ends]
                here = at.clearance[0, ends]
                shallow = (here > -0.1 * r) | (clearance is flat)
                got = at.gradient[0, ends, col]
                sides = np.array([(a - here) / h, (here - b) / h])       # at a kink either side's slope will do
                error = np.maximum(0, np.maximum(got - sides.max(axis=0), sides.min(axis=0) - got))[shallow]
                gradients += len(error)
                assert np.all(error < 1e-2), f"seed {seed}, column {col}: {error} {got}"
                worstGradient = max([worstGradient, *error])
    assert counts['collide'] >= 5 and counts['clear'] >= 3 and counts['onlyRound'] >= 3 and gradients > 100, (counts, gradients)
    return f"{counts}: to {worst:.1e} of the exact measure; {gradients} derivatives to {worstGradient:.1e}"


def testSurfaceDistance():
    """minimizeOverSurfaces against surfaceDistance (dense samples with the
    independent formula) on random pairs of flat-ended tubes of arcs and
    straights near each other: apart, to the sampling error; overlapping, the
    same verdict and a depth at least the sampled one.  And never below
    max(d1, d2), the one-sided measure."""
    rng = np.random.default_rng(5)

    def randomTube(x):
        R = np.linalg.qr(rng.standard_normal((3, 3)))[0]
        t, n, prims, pieces = R[0], R[1], [], []
        for kind in rng.choice(['asa', 'as', 'sa', 's', 'a']):
            if kind == 's':
                L = rng.uniform(0.05, 3)
                prims.append(Segment(x, x + L * t))
                pieces.append(Piece(x, n, t, 0.0, L))
                x = x + L * t
            else:
                turn, roll = rng.uniform(0.05, np.pi), rng.uniform(0, 2 * np.pi)
                m = np.cos(roll) * n + np.sin(roll) * np.cross(t, n)
                prims.append(Arc(x + m, -m, t, 1.0, 0.0, turn))
                pieces.append(Piece(x + m, -m, t, 1.0, turn))
                x, t = pieces[-1].frame(turn)
                n = np.cos(turn) * m - np.sin(turn) * prims[-1].e2
        return prims, pieces
    N = 220
    A = [randomTube(np.zeros(3)) for _ in range(N)]
    B = [randomTube(rng.uniform(-2.5, 2.5, 3)) for _ in range(N)]
    tubes = Tubes([t[1] for t in A + B], np.ones(2 * N))
    a, b = np.arange(N), np.arange(N) + N
    m = np.maximum(*(minimizeOverCenterLines(tubes, x, y, np.zeros(N), tubes.S[x, -1], SPACING)[0] - 1 for x, y in ((a, b), (b, a))))
    near = (m > -1) & (m < 0.5)
    a, b, m = a[near], b[near], m[near]
    D = minimizeOverSurfaces(tubes, a, b).value
    assert np.all(D >= m - 1e-9), (D - m).min()
    brute = np.array([surfaceDistance(A[i][0], 1.0, B[j - N][0], 1.0) for i, j in zip(a, b)])
    over = D - brute                                    # (the samples can only be too high)
    apart, overlapping = brute > 0.02, brute < -0.005
    assert np.all(over < np.maximum(1e-6, 0.03 * -brute)), over.max()   # (deep overlaps: a start can be missed)
    assert np.all(over[apart] > -3e-3), over[apart].min()
    assert np.all(D[overlapping] < 0) and np.all(D[apart] > 0)
    assert apart.sum() >= 10 and overlapping.sum() >= 10 and (D[apart] > m[apart] + 0.05).sum() >= 5
    return (f"{apart.sum()} pairs apart to {np.abs(over[apart]).max():.1e} ({(D[apart] > m[apart] + 1e-3).sum()} above max(d1, d2), "
            f"by up to {(D - m)[apart].max():.2f} r), {overlapping.sum()} overlapping, same verdicts")


def testTrueDistance():
    """TreeClearance(trueDistance=True), on every pair near contact in every
    configuration of the test trees: never below flatEnds; the brute-force
    trueMeasure (blended as documented), to its sampling error when apart and
    the same verdict when overlapping; and KinematicTree.collision's verdicts,
    the pairs its end-to-end exemption lets touch included.  Gradients against
    finite differences on the pairs it changes, at 13 to 25 columns
    spread over them (all, on small trees)."""
    counts = dict(pairs=0, changed=0, apart=0, exempt=0, agree=0)
    worst, worstDepth, worstGradient, gradients, kinks, deep, bad, disagree = 0.0, 0.0, 0.0, 0, 0, 0, [], []
    for label, tree in trees().items():
        configs = randomConfigurations(tree, 3, seed=len(tree.Joints))
        true, model, pairs = buildTreeClearance(tree, configs, spacing=SPACING, flatEnds=True, trueDistance=True)
        flat, _, _ = buildTreeClearance(tree, configs, spacing=SPACING, flatEnds=True)
        q0 = model.get_q().copy()
        base, m = true.evaluate(q0), flat.evaluate(q0).clearance
        d = base.clearance
        assert np.array_equal(np.isfinite(d), np.isfinite(m))
        measured = np.isfinite(d)
        assert np.all(d[measured] >= m[measured] - 1e-12), f"{label}: true below flat"
        for c, configuration in enumerate(configs):
            moved = copy.deepcopy(tree)
            moved.setConfiguration(list(configuration))
            for p, cand in enumerate(checkedPairs(moved, pairs)):
                if cand is None or not m[c, p] < TreeClearance.TRUE_REACH_RADII[0] * r:
                    continue
                where = f"{label}: config {c}, {true.pairLabels[p]}: {d[c, p]:.6f} (flat {m[c, p]:.6f})"
                changed = d[c, p] > m[c, p] + 1e-3 * r
                counts['pairs'] += 1
                counts['changed'] += changed
                if m[c, p] > TreeClearance.TRUE_DEPTH_RADII[0] * r:      # otherwise blended
                    brute = trueMeasure(*cand[2:5])[1]
                    over = d[c, p] - brute
                    if brute > 0.02 * r:
                        assert -1e-3 * r < over < 6e-4 * r, f"{where} vs brute force {brute:.6f}"
                        worst = max(worst, abs(over))
                        counts['apart'] += 1
                    else:
                        assert -0.03 * r < over < 6e-4 * r, f"{where} vs brute force {brute:.6f}"
                        worstDepth = max(worstDepth, abs(over))
                kinegami = moved.collision(cand[2], cand[3], keepArc2=cand[4]) is not None
                if abs(d[c, p]) > 2e-3 * r:
                    if kinegami == (d[c, p] < 0):
                        counts['agree'] += 1
                        counts['exempt'] += (not kinegami) and m[c, p] < -2e-3 * r
                    else:
                        disagree.append(f"{where}, KinematicTree {'collides' if kinegami else 'clear'}")
        rows = np.argwhere(measured & (d > m + 1e-6))
        if not len(rows):
            continue
        lower, upper = q0 <= model.q_min + 1e-12, q0 >= model.q_max - 1e-12
        at = tuple(rows.T)
        shallow = d[at] > -0.1 * r                      # deeper values are only accurate to about 1e-4 r (see the search)
        columns = np.nonzero(~lower & ~upper)[0]
        for col in columns[::1 + len(columns) // 25]:
            for h, tol, these in ((1e-5, 1e-2, shallow), (2e-3, 0.15, ~shallow)):
                if not these.any():
                    continue
                qp, qm = q0.copy(), q0.copy()
                qp[col] += h
                qm[col] -= h
                forward = (true.evaluate(qp).clearance[at] - d[at])[these] / h
                backward = (d[at] - true.evaluate(qm).clearance[at])[these] / h
                got = base.gradient[at][:, col][these]
                # at a kink (equally deep points) either side's slope, or one between
                err = np.maximum(0, np.maximum(got - np.maximum(forward, backward), np.minimum(forward, backward) - got))
                k = err.argmax()
                bad += [f"{label}: config {rows[these][j][0]}, {true.pairLabels[rows[these][j][1]]} ({d[at][these][j]:.3f}), column {col}: "
                        f"{got[j]:.4g} vs {forward[j]:.4g}, {backward[j]:.4g}" for j in np.nonzero(err > tol)[0]]
                if h == 1e-5:
                    gradients += len(got)
                    kinks += (np.abs(forward - backward) > 1e-2).sum()
                    worstGradient = max(worstGradient, err[k])
                else:
                    deep += len(got)
    assert not bad, f"{len(bad)} derivatives: {bad[:6]}"
    assert counts['changed'] >= 10 and gradients > 100, counts
    assert len(disagree) <= 2, disagree
    return (f"{counts['pairs']} pairs, {counts['changed']} above flatEnds; {counts['apart']} apart match brute force to {worst:.1e}, depths "
            f"to {worstDepth:.1e}; {counts['agree']} verdicts agree with KinematicTree ({counts['exempt']} exempt), {len(disagree)} differ "
            f"({'; '.join(disagree)}); {gradients} derivatives near contact to {worstGradient:.1e} ({kinks} at kinks), {deep} in deeper overlaps to 0.15")


def testCutoff():
    """With a cutoff, every pair within it is measured exactly as without one
    (clearance and gradient), and every pair left out is beyond it."""
    measured = total = 0
    for label, tree in trees().items():
        configs = randomConfigurations(tree, 3, seed=len(tree.Joints))
        clearance, model, _ = buildTreeClearance(tree, configs, spacing=SPACING)
        exact = clearance.evaluate()
        for cutoff in (0.0, 1.0 * r, 3.0 * r):
            cut = clearance.evaluate(cutoff=cutoff)
            # within the cutoff (less half a sample spacing, see TreeClearance.evaluate): all measured
            within = exact.clearance < cutoff - SPACING / 2
            assert np.all(np.isfinite(cut.clearance[within])), f"{label}: a pair within {cutoff} was left out"
            kept = np.isfinite(cut.clearance)
            assert np.array_equal(cut.clearance[kept], exact.clearance[kept])
            assert np.array_equal(cut.gradient[kept], exact.gradient[kept])
            assert np.all(exact.clearance[~kept] > cutoff - SPACING / 2), f"{label}: left out a pair within {cutoff}"
            measured += kept.sum()
            total += np.isfinite(exact.clearance).sum()
    return f"{measured} of {total} pair clearances measured over cutoffs 0, r, 3r; all identical to exact"


def testRiskySet():
    """evaluate(risky=...) along the states of a length-only descent (which
    goes through collisions), with jumps back as an optimizer's rejected
    steps make: every pair in the set is measured exactly as without it, no
    pair outside overlaps, pairs enter and leave, and a set restored from a
    copy continues as the original."""
    measured = full = entered = left = 0
    for seed, branching in ((0, 0.0), (1, 0.5), (3, 0.3)):
        tree = randomTree(seed, 5, branching)
        configs = randomConfigurations(tree, 3, seed=7)
        _, run = optimizeTreeLength(tree, collisionCheck='never', configurations=configs, record=False)
        clearance, model, _ = buildTreeClearance(tree, configs, spacing=SPACING, flatEnds=True)
        states = run.result.q_history
        order = np.linspace(0, len(states) - 1, 30).astype(int)
        order = [k for i, k in enumerate(order) for k in ((k, order[max(0, i - 2)], k) if i % 5 == 4 else (k,))]
        risky = RiskySet(tree.r, (len(configs), len(clearance.pairs)))
        overlaps = 0
        for i, k in enumerate(order):
            before = risky.getState()
            some = clearance.evaluate(states[k], cutoff=2 * tree.r, risky=risky)
            every = clearance.evaluate(states[k], cutoff=2 * tree.r)
            inside = risky.members
            assert np.array_equal(some.clearance[inside], every.clearance[inside])
            assert np.array_equal(some.gradient[inside], every.gradient[inside])
            assert np.all(np.isinf(some.clearance[~inside]))
            assert not np.any(every.clearance[~inside] < 0), f"seed{seed}: an overlap outside the set"
            overlaps += int((every.clearance < 0).sum())
            measured += np.isfinite(some.clearance).sum()
            full += np.isfinite(every.clearance).sum()
            entered += (inside & ~before).sum()
            left += (before & ~inside).sum()
            if i == len(order) // 2:
                copied = RiskySet(tree.r, before.shape)
                copied.setState(before)
                clearance.evaluate(states[k], risky=copied)
                assert np.array_equal(copied.members, inside)
                members = risky.getState()              # evaluating a state again changes nothing
                clearance.evaluate(states[k], cutoff=2 * tree.r, risky=risky)
                assert np.array_equal(risky.members, members)
        assert overlaps > 0 or seed == 3, f"seed{seed}: the descent no longer collides; pick another tree"
    assert left > 0
    return f"{measured} of {full} clearances within 2r measured, identical; {entered} entered, {left} left"


def testContactSpots():
    """evaluate(spots=...): a bar between the arms of a U touches both, at the
    same point of the bar, and both are found; and on random trees, bent so
    that they collide, the lowest spot is the pair's clearance (never above
    evaluate's without spots, and within its sampling error of it), the others
    are not below it, are as far apart as SPOT_APART_RADII says, are distances
    between points of the two parts, and have the gradients that finite
    differences give."""
    from types import SimpleNamespace
    from tubeClearance import _Prepared, contactSamples

    def prepared(points):
        return _Prepared(SimpleNamespace(points=np.asarray(points, dtype=float), distinct=None, monotonic=None))
    u = np.linspace(-6, 6, 241)
    bar = prepared(np.stack([u, 0 * u, 0 * u], axis=1))
    a = np.linspace(-np.pi / 2, np.pi / 2, 127)
    # arms at y = -2.1 and 2.2 across the bar at x = 0, joined far above it
    arm = np.linspace(-6, 6, 241)
    U = prepared(np.concatenate([np.stack([0 * arm, 0 * arm - 2.1, arm], axis=1),
                                 np.stack([0 * a, .05 + 2.15 * np.sin(a), 6 + 2.15 * np.cos(a)], axis=1),
                                 np.stack([0 * arm, 0 * arm + 2.2, arm[::-1]], axis=1)]))
    for X, Y, flip in ((bar, U, False), (U, bar, True)):
        for stride in (1, 4):
            pairs = contactSamples(X, Y, 2.5, stride)
            where = sorted(round(float(U.points[i if flip else j][1]), 6) for i, j in pairs)
            assert where == [-2.1, 2.2], (flip, stride, where)

    several = lower = 0
    worst = 0.0
    rng = np.random.default_rng(3)
    for label, tree in trees().items():
        configs = randomConfigurations(tree, 3, seed=len(tree.Joints))
        for flat in (False, True):
            clearance, model, _ = buildTreeClearance(tree, configs, spacing=SPACING, flatEnds=flat)
            q0 = model.get_q() + 1e-3 * rng.standard_normal(model.n_total)
            reach = 3.0 * r
            result, one = clearance.evaluate(q0, cutoff=reach, spots=reach), clearance.evaluate(q0, cutoff=reach)
            assert one.spots is None
            both = np.isfinite(result.clearance)
            assert np.array_equal(both, np.isfinite(one.clearance))
            gain = one.clearance[both] - result.clearance[both]
            assert gain.min(initial=0) > -1e-9 and gain.max(initial=0) < GEOMETRY_TOL, (label, gain.min(), gain.max())
            lower += int((gain > 1e-9).sum())
            spots = result.spots
            at = spots.configuration, spots.pair
            assert np.all(spots.clearance >= result.clearance[at] - 1e-9), label
            assert np.all(spots.clearance <= reach)
            radii = np.array([sum(clearance.objects[k].radius for k in clearance.pairs[p]) for p in spots.pair])
            assert np.allclose(np.linalg.norm(spots.pointsA - spots.pointsB, axis=1) - radii, spots.clearance)
            apart = np.maximum(np.linalg.norm(spots.pointsA - result.pointsA[at], axis=1),
                               np.linalg.norm(spots.pointsB - result.pointsB[at], axis=1))
            assert np.all(apart > clearance.SPOT_APART_RADII * r)
            several += len(spots.pair)
            if flat or not len(spots.pair):
                continue
            eps = 1e-6
            for col in rng.choice(model.n_total, 6, replace=False):
                values = []
                for sign in (1, -1):
                    q = q0.copy()
                    q[col] += sign * eps
                    moved = clearance.evaluate(q, cutoff=reach + .1, spots=reach + .1)
                    value = np.full(len(spots.pair), np.nan)
                    for k, (c, p) in enumerate(zip(*at)):        # the same spot, by its points
                        mine = np.nonzero((moved.spots.configuration == c) & (moved.spots.pair == p))[0]
                        gap = (np.linalg.norm(moved.spots.pointsA[mine] - spots.pointsA[k], axis=1)
                               + np.linalg.norm(moved.spots.pointsB[mine] - spots.pointsB[k], axis=1))
                        if len(mine) and gap.min() < 1e-3:
                            value[k] = moved.spots.clearance[mine[np.argmin(gap)]]
                    values.append(value)
                fd = (values[0] - values[1]) / (2 * eps)
                seen = np.isfinite(fd)
                assert seen.mean() > .9, (label, seen.mean())
                error = np.abs(fd - spots.gradient[:, col])[seen] / (1 + np.abs(fd[seen]))
                worst = max(worst, error.max())
                assert error.max() < 1e-4, (label, col, error.max())
    assert several > 0
    return f"{several} other spots, {lower} pairs lower than their closest samples gave, max gradient error {worst:.1e}"


if __name__ == '__main__':
    import runRecord
    runRecord.temporaryRecordRoot()             # run records, deleted at exit
    tests = [testGeometry, testGradient, testCollisionVerdicts, testOptimizedTree, testSamplePoints, testFlatReference, testFlatDistance, testFlatEnds, testWholeJoints, testFlatEndsGradient, testOutwardEnds, testSurfaceDistance, testTrueDistance, testCutoff, testRiskySet, testContactSpots]
    failed = 0
    for test in tests:
        start = time.time()
        try:
            out = test()
            print(f"PASS {test.__name__} ({time.time() - start:.1f} s)" + (f"  {out}" if out else ""))
        except Exception as e:
            failed += 1
            import traceback
            traceback.print_exc()
            print(f"FAIL {test.__name__}: {type(e).__name__}: {e}")
    print(f"{len(tests) - failed}/{len(tests)} passed")
    sys.exit(1 if failed else 0)
