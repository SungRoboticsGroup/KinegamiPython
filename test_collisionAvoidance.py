"""
Tests for collision-avoiding link-length optimization
(dubinsGradientDescent.optimizeTreeLength(..., avoidCollisions=True)).

Each result is checked on the tree rebuilt as a KinematicTree, not on the
optimizer's own numbers: KinematicTree.detectCollisions in every configuration
(run.collisions), the exact clearance of every pair it checks
(test_tubeClearance.referenceClearances), and the node conditions on the
returned PathTree.

Run: python test_collisionAvoidance.py  (about 1-2 minutes)
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

import sys
import time
import warnings

import numpy as np

from dubinsGradientDescent import (DEFAULT_FEASIBLE_WITHIN, DEFAULT_MARGIN_RADII, clearanceInequality,
                                   optimizeTreeLength, searchCollisionFree, toPathTree)
from dubins_gd import optimize_tree
from test_dubinsGradientDescent import randomTree
from test_tubeClearance import randomConfigurations, referenceClearances
from tubeClearance import buildTreeClearance


def checkValid(label, tree, run, configurations):
    """The result is collision-free (KinematicTree and the exact clearance)
    and satisfies the node conditions."""
    assert run.result.converged, f"{label}: {run.result.message}"
    assert run.collisions == [0] * len(configurations), f"{label}: collisions {run.collisions}"
    reference = referenceClearances(tree, configurations, buildTreeClearance(tree, configurations)[2])
    smallest = reference[np.isfinite(reference)].min()
    # the default margin (1e-3 r) less the optimizer's tolerance (1e-4) and the
    # sampling error (2 x 3e-4 r at the default spacing)
    assert smallest > -tree.CONTACT_TOLERANCE * tree.r, f"{label}: exact clearance {smallest:.2e}"
    condition = run.tree_after.condition_error_norm()
    assert condition < 1e-4, f"{label}: node condition error {condition:.2e}"
    return smallest


def testDirect():
    """A 4-joint tree whose length-only optimum collides: the collision-avoiding
    run ends collision-free, about as short."""
    tree = randomTree(0, 4, 0.0)
    configurations = randomConfigurations(tree, 3, seed=7)
    short, lengthRun = optimizeTreeLength(tree, checkCollisions=True, configurations=configurations)
    assert sum(lengthRun.collisions) > 0, "the length-only optimum no longer collides; pick another tree"
    with warnings.catch_warnings():
        warnings.simplefilter('error', RuntimeWarning)      # the collision warning must not fire
        result, run = optimizeTreeLength(tree, avoidCollisions=True, configurations=configurations)
    smallest = checkValid("seed0 direct", result, run, configurations)
    initial, lengthOnly, avoiding = (tree.totalLength(), short.totalLength(), result.totalLength())
    assert avoiding < initial and avoiding < 1.05 * lengthOnly, (initial, lengthOnly, avoiding)
    return (f"length {initial:.2f} -> {avoiding:.2f} (length only {lengthOnly:.2f}, collisions "
            f"{lengthRun.collisions}); smallest exact clearance {smallest:.1e}")


def testTwoStage():
    """From the length-only result (which overlaps itself by up to 0.39 r),
    the collision-avoiding run separates the tubes."""
    tree = randomTree(1, 5, 0.5)
    configurations = randomConfigurations(tree, 3, seed=7)
    short, _ = optimizeTreeLength(tree)
    result, run = optimizeTreeLength(short, avoidCollisions=True, configurations=configurations)
    smallest = checkValid("seed1 two-stage", result, run, configurations)
    return f"length {short.totalLength():.2f} -> {result.totalLength():.2f}; smallest exact clearance {smallest:.1e}"


def testSearchFindsBoundary():
    """searchCollisionFree on a length-only run whose result collides: the
    binary search returns a collision-free state followed by a colliding one,
    in about log2(states) evaluations; the linear search returns the last
    collision-free state, at or after it."""
    tree = randomTree(0, 4, 0.0)
    configurations = randomConfigurations(tree, 3, seed=7)
    inequality, _ = clearanceInequality(tree, configurations, DEFAULT_MARGIN_RADII * tree.r)
    lengthRun = optimize_tree(toPathTree(tree), max_iter_before_final_pass=50000)
    binary = searchCollisionFree(lengthRun, inequality, search='binary')
    linear = searchCollisionFree(lengthRun, inequality, search='linear')
    r = lengthRun.result

    class Q:                                        # evaluates the inequality at a recorded state
        n_total = len(r.q_final)

        def __init__(self, k):
            self.k = k

        def get_q(self):
            return r.q_history[self.k]

    def free(k):
        return not np.any(inequality(Q(k))[0] < -1e-4)
    assert binary.index is not None and linear.index is not None
    assert free(binary.index) and free(linear.index)
    later = [k for k in range(binary.index + 1, len(r.q_history)) if r.constraint_error_history[k] < 1e-4]
    assert not free(later[0]), "the binary search's state is not followed by a colliding one"
    assert not free(len(r.q_history) - 1)
    assert binary.index <= linear.index
    assert binary.evaluations <= np.ceil(np.log2(binary.states)) + 3
    return (f"{binary.states} states: binary {binary.index} ({binary.evaluations} evaluations), "
            f"linear {linear.index} ({linear.evaluations})")


def testSearchStart():
    """start='search': collision-free, and the run started from the state the
    search found."""
    tree = randomTree(0, 4, 0.0)
    configurations = randomConfigurations(tree, 3, seed=7)
    result, run = optimizeTreeLength(tree, avoidCollisions=True, configurations=configurations, start='search')
    smallest = checkValid("seed0 search", result, run, configurations)
    assert run.search.index is not None
    assert run.result.path_length_history[0] < 1.01 * run.search.length     # began there
    return (f"from state {run.search.index}/{run.search.states} (length {run.search.length:.2f}) to "
            f"{run.tree_after.edge_length():.2f}; smallest exact clearance {smallest:.1e}")


def testUnrepairableStartGivesUp():
    """From a length-only result with tubes through each other (clearance
    -1.5 r), no state becomes feasible: the run gives up (after
    DEFAULT_FEASIBLE_WITHIN outer steps, or earlier by the divergence guard),
    reports it, returns a tree that satisfies the node conditions (the
    initial one), and warns that it collides."""
    tree = randomTree(8, 7, 0.5)
    configurations = randomConfigurations(tree, 3, seed=7)
    short, _ = optimizeTreeLength(tree)
    start = time.time()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        result, run = optimizeTreeLength(short, avoidCollisions=True, configurations=configurations)
    seconds = time.time() - start
    r = run.result
    assert not r.converged
    gaveUp = (f"no feasible state in the first {DEFAULT_FEASIBLE_WITHIN}" in r.message
              or "before reaching a feasible state" in r.message)
    assert gaveUp and "final state infeasible" in r.message, r.message
    assert len(r.alpha_history) <= DEFAULT_FEASIBLE_WITHIN - 1
    condition = run.tree_after.condition_error_norm()
    assert condition < 1e-4, f"node condition error {condition:.2e} on the returned tree"
    assert sum(run.collisions) > 0
    assert any("collides" in str(w.message) for w in caught), "no collision warning"
    return (f"gave up after {len(r.alpha_history) + 1} steps in {seconds:.0f} s ({r.message.split(';')[0]}); "
            f"node condition error {condition:.0e}; collisions {run.collisions}")


if __name__ == '__main__':
    tests = [testDirect, testTwoStage, testSearchFindsBoundary, testSearchStart, testUnrepairableStartGivesUp]
    failed = 0
    for test in tests:
        start = time.time()
        try:
            out = test()
            note = f"  {out}" if out is not None else ""
            print(f"PASS {test.__name__} ({time.time() - start:.1f} s){note}")
        except Exception as e:
            failed += 1
            print(f"FAIL {test.__name__}: {type(e).__name__}: {e}")
    print(f"{len(tests) - failed}/{len(tests)} passed")
    sys.exit(1 if failed else 0)
