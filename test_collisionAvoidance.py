"""
Tests for collision-avoiding link-length optimization
(dubinsGradientDescent.optimizeTreeLength, whose collisionCheck defaults to
'adaptive').

Each result is checked on the tree rebuilt as a KinematicTree, not on the
optimizer's own numbers: KinematicTree.detectCollisions in every configuration
(run.collisions), the exact flat-ended clearance of the closest pairs it checks
(test_tubeClearance.smallestFlatClearances), and the node conditions on the
returned PathTree.

Run: python test_collisionAvoidance.py  (about 1-2 minutes; --slow adds a 4-minute test)
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

import sys
import time
import warnings

import numpy as np

from dubinsGradientDescent import (DEFAULT_AVOID_STOPPING, DEFAULT_FEASIBLE_WITHIN, DEFAULT_MARGIN_RADII, clearanceInequality,
                                   optimizeTreeLength, searchCollisionFree, stopAtFirstCollision, toPathTree)
from dubins_gd import DEFAULT_STOPPING, optimize_tree
from dubins_gd.stopping import Patience, ProjectedGradient
import runRecord
from test_dubinsGradientDescent import randomTree
from test_tubeClearance import randomConfigurations, smallestFlatClearances


def checkValid(label, tree, run, configurations):
    """The result is collision-free (KinematicTree and the exact clearance)
    and satisfies the node conditions."""
    assert run.result.converged, f"{label}: {run.result.message}"
    assert run.collisions == [0] * len(configurations), f"{label}: collisions {run.collisions}"
    smallest = smallestFlatClearances(tree, configurations).min()
    # the clearance error budget (dubinsGradientDescent.clearanceErrorBudget)
    # keeps the exact clearance within KinematicTree's contact tolerance
    assert smallest > -tree.CONTACT_TOLERANCE * tree.r, f"{label}: exact clearance {smallest:.2e}"
    assert run.clearanceBudget['ok'], f"{label}: clearance error budget {run.clearanceBudget}"
    condition = run.tree_after.condition_error_norm()
    assert condition < 1e-4, f"{label}: node condition error {condition:.2e}"
    return smallest


def testDirect():
    """A 4-joint tree whose length-only optimum collides: the collision-avoiding
    run ends collision-free, about as short."""
    tree = randomTree(0, 4, 0.0)
    configurations = randomConfigurations(tree, 3, seed=7)
    short, lengthRun = optimizeTreeLength(tree, collisionCheck='never', verifyFinal=True,
                                          configurations=configurations)
    assert sum(lengthRun.collisions) > 0, "the length-only optimum no longer collides; pick another tree"
    with warnings.catch_warnings():
        warnings.simplefilter('error', RuntimeWarning)      # the collision warning must not fire
        result, run = optimizeTreeLength(tree, collisionCheck='always', configurations=configurations)
    assert run.strategy == 'always' and run.verifySeconds > 0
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
    short, _ = optimizeTreeLength(tree, collisionCheck='never')
    result, run = optimizeTreeLength(short, collisionCheck='always', configurations=configurations)
    smallest = checkValid("seed1 two-stage", result, run, configurations)
    return f"length {short.totalLength():.2f} -> {result.totalLength():.2f}; smallest exact clearance {smallest:.1e}"


def testSearchFindsBoundary():
    """searchCollisionFree on a length-only run whose result collides: the
    binary search returns a collision-free state followed by a colliding one,
    in about log2(states) evaluations."""
    tree = randomTree(0, 4, 0.0)
    configurations = randomConfigurations(tree, 3, seed=7)
    inequality, _ = clearanceInequality(tree, configurations, DEFAULT_MARGIN_RADII * tree.r)
    lengthRun = optimize_tree(toPathTree(tree), max_iter_before_final_pass=50000)
    binary = searchCollisionFree(lengthRun, inequality, search='binary')
    r = lengthRun.result

    class Q:                                        # evaluates the inequality at a recorded state
        n_total = len(r.q_final)

        def __init__(self, k):
            self.k = k

        def get_q(self):
            return r.q_history[self.k]

    def free(k):
        return not np.any(inequality(Q(k))[0] < -1e-4)
    assert binary.index is not None and free(binary.index)
    later = [k for k in range(binary.index + 1, len(r.q_history)) if r.constraint_error_history[k] < 1e-4]
    assert not free(later[0]), "the binary search's state is not followed by a colliding one"
    assert not free(len(r.q_history) - 1)
    assert binary.evaluations <= np.ceil(np.log2(binary.states)) + 3
    return f"{binary.states} states: binary {binary.index} ({binary.evaluations} evaluations)"


def testPeriodicSearch():
    """search='periodic' with the measured 2r schedule, on a descent whose
    first state (the tree as given) collides and whose collisions clear up
    and come back: it passes over the colliding start, finds a
    collision-free state followed by a colliding one, and between its
    checks no point moved 2r or more (except across single steps that do so
    on their own, which are counted)."""
    tree = randomTree(5, 6, 0.3)
    configurations = randomConfigurations(tree, 3, seed=7)
    inequality, clearance = clearanceInequality(tree, configurations, DEFAULT_MARGIN_RADII * tree.r)
    lengthRun = optimize_tree(toPathTree(tree), max_iter_before_final_pass=50000)
    r = lengthRun.result
    periodic = searchCollisionFree(lengthRun, inequality, search='periodic', clearance=clearance)
    binary = searchCollisionFree(lengthRun, inequality, search='binary')

    class Q:
        n_total = len(r.q_final)

        def __init__(self, k):
            self.k = k

        def get_q(self):
            return r.q_history[self.k]

    def free(k):
        return not np.any(inequality(Q(k))[0] < -1e-4)
    assert not free(0) and binary.index is None, "the tree as given no longer collides; pick another"
    k = periodic.index
    assert k is not None and free(k)
    later = [j for j in range(k + 1, len(r.q_history)) if r.constraint_error_history[j] < 1e-4]
    assert later and not free(later[0])
    # the schedule: between consecutive checks, motion (summed per step) below 2r
    checks = periodic.checked
    for a, b in zip(checks[:-1], checks[1:]):
        steps = [np.linalg.norm(clearance.samplePoints(r.q_history[j + 1]) - clearance.samplePoints(r.q_history[j]),
                                axis=1).max() for j in range(a, b)]
        assert sum(steps) <= 2 * tree.r or len(steps) == 1 or max(steps) > 2 * tree.r, (a, b, sum(steps))
    assert periodic.evaluations < 40
    return (f"{periodic.states} states, start collides; state {k} found with {periodic.evaluations} "
            f"evaluations ({len(checks)} checks, {periodic.unguardedSteps} unguarded steps); binary: none")


def testStopAtCollision():
    """The periodic search's walk, run while the length-only run goes
    (stopAtFirstCollision), stops that run at its first collision and finds
    the same state, with the same checks, as the walk over the whole run
    afterwards, without checking any state twice; and a fresh walk over the
    stopped run (as when its stage is loaded from a record) agrees too.  On
    seed5, whose start collides."""
    tree = randomTree(5, 6, 0.3)
    configurations = randomConfigurations(tree, 3, seed=7)
    inequality, clearance = clearanceInequality(tree, configurations, DEFAULT_MARGIN_RADII * tree.r)
    full = optimize_tree(toPathTree(tree), max_iter_before_final_pass=50000)
    after = searchCollisionFree(full, inequality, search='periodic', clearance=clearance)
    rule, schedules = stopAtFirstCollision(inequality, 1e-4, clearance)
    short = optimize_tree(toPathTree(tree), max_iter_before_final_pass=50000, stopping=(rule,) + DEFAULT_STOPPING)
    assert len(schedules) == 1 and 'first collision' in short.result.message and not short.result.converged
    during = searchCollisionFree(short, inequality, search='periodic', clearance=clearance, schedule=schedules[0])
    fresh = searchCollisionFree(short, inequality, search='periodic', clearance=clearance)
    for other in (during, fresh):
        assert other.index == after.index and np.array_equal(other.q, after.q)
        assert other.checked == after.checked and other.evaluations == after.evaluations
        assert other.unguardedSteps == after.unguardedSteps
    n, m = len(full.result.q_history), len(short.result.q_history)
    assert m < n / 5, (m, n)
    for k in range(m - 1):                          # the same descent up to the stop
        if k < len(short.result.alpha_history):
            assert np.array_equal(short.result.q_history[k], full.result.q_history[k])
    return (f"state {after.index} found either way ({after.evaluations} evaluations); length-only stopped after "
            f"{m} of {n} states, {short.cpu_seconds:.1f} s of {full.cpu_seconds:.1f} s")


def testAdaptive():
    """collisionCheck='adaptive' (the default): collision-free, and the run
    started from the state the search found.  (On seed0 the descent first
    collides after its last scheduled check, so the length-only run goes to
    its end, decided by the check there; testStopAtCollision and
    test_runRecord.testKilledSearchResumes cover stopping part way.)"""
    tree = randomTree(0, 4, 0.0)
    configurations = randomConfigurations(tree, 3, seed=7)
    result, run = optimizeTreeLength(tree, configurations=configurations)
    smallest = checkValid("seed0 adaptive", result, run, configurations)
    assert run.collisionCheck == 'adaptive' and run.strategy == 'adaptive' and run.search.index is not None
    assert run.search.checked[-1] == run.search.states - 1 and run.search.index < run.search.states - 1
    assert run.result.path_length_history[0] < 1.01 * run.search.length     # began there
    return (f"from state {run.search.index}/{run.search.states} (length {run.search.length:.2f}) to "
            f"{run.tree_after.edge_length():.2f}; smallest exact clearance {smallest:.1e}")


def testCheckEveryN():
    """collisionCheck=N: checks every N-th state, stops the length-only run at
    its first collision too, and finds the same first collision as
    'adaptive' when N is no coarser than its checks (seed0: N=1)."""
    tree = randomTree(0, 4, 0.0)
    configurations = randomConfigurations(tree, 3, seed=7)
    result, run = optimizeTreeLength(tree, collisionCheck=1, configurations=configurations, record=False)
    smallest = checkValid("seed0 every1", result, run, configurations)
    assert run.strategy == 'every1' and 'first collision' in run.search.lengthRun.result.message
    _, adaptive = optimizeTreeLength(tree, configurations=configurations, record=False)
    assert run.search.index == adaptive.search.index, (run.search.index, adaptive.search.index)
    assert run.search.evaluations >= adaptive.search.evaluations
    return (f"state {run.search.index} ({run.search.evaluations} evaluations; adaptive "
            f"{adaptive.search.evaluations}); smallest exact clearance {smallest:.1e}")


def testCollisionCheckValues():
    """Values other than the six refuse, before any run."""
    tree = randomTree(0, 4, 0.0)
    for bad in ('tree', 'search', 'periodic', 0, -3, True, 2.5, None):
        try:
            optimizeTreeLength(tree, collisionCheck=bad, record=False)
        except ValueError:
            continue
        raise AssertionError(f"collisionCheck={bad!r} accepted")


def testAutoTwoStage():
    """collisionCheck='staged' where two-stage works: one length-only run, then the
    collision-avoiding run from its result, valid, and no fallback."""
    tree = randomTree(1, 5, 0.5)
    configurations = randomConfigurations(tree, 3, seed=7)
    result, run = optimizeTreeLength(tree, collisionCheck='staged', configurations=configurations)
    smallest = checkValid("seed1 staged", result, run, configurations)
    assert run.strategy == 'twoStage' and len(run.attempts) == 1, run.attempts
    return f"two-stage: links {run.tree_after.edge_length():.3f}; smallest exact clearance {smallest:.1e}"


def testAutoFallback():
    """(slow, about 4 min: run with --slow) collisionCheck='staged' where
    two-stage gives up (seed8: the length-only result has tubes through each
    other): it falls back to the adaptive search and returns a valid result from there."""
    tree = randomTree(8, 7, 0.5)
    configurations = randomConfigurations(tree, 3, seed=7)
    result, run = optimizeTreeLength(tree, collisionCheck='staged', configurations=configurations)
    smallest = checkValid("seed8 staged", result, run, configurations)
    assert [a[0] for a in run.attempts] == ['twoStage', 'adaptive'], run.attempts
    assert run.strategy == 'adaptive' and run.search.index is not None
    return (f"two-stage gave up ({run.attempts[0][1][:40]}...); from state {run.search.index}: links "
            f"{run.tree_after.edge_length():.3f}; smallest exact clearance {smallest:.1e}")


def testAvoidStopping():
    """avoidStopping changes the collision-avoiding run's rules alone: the
    length-only run is the same, the collision-avoiding one a prefix of the
    default's, and FeasibleWithin is kept."""
    tree = randomTree(11, 4, 0.0)
    configurations = randomConfigurations(tree, 1, seed=7)
    _, run = optimizeTreeLength(tree, configurations=configurations)
    result, loose = optimizeTreeLength(tree, configurations=configurations,
                                       avoidStopping=(Patience(rtol=1e-6), ProjectedGradient(1e-2)))
    checkValid("looser tolerance", result, loose, configurations)
    assert np.array_equal(run.search.lengthRun.result.q_final, loose.search.lengthRun.result.q_final)
    n = len(loose.result.alpha_history) + 1             # recorded states before the final pass
    assert n < len(run.result.alpha_history) + 1
    assert np.array_equal(loose.result.q_history[:n], run.result.q_history[:n])
    assert loose.result.grad_norm_history[n - 1] <= 1e-2 < min(loose.result.grad_norm_history[:n - 1])
    tolerance = {}                                      # by default: 5e-3, and the length-only run's 3e-3; both recorded
    for name, stage in runRecord.loadRun(run.record).stages.items():
        tolerance[name] = [r['tol'] for r in stage.info['kwargs']['stopping'] if r['rule'] == 'ProjectedGradient']
    assert tolerance == {'lengthOnly': [3e-3], run.strategy: [5e-3]}, tolerance
    assert runRecord.loadRun(run.record).arguments['avoidStopping'] == DEFAULT_AVOID_STOPPING
    stage = runRecord.loadRun(loose.record).stages[loose.strategy]
    assert [r['rule'] for r in stage.info['kwargs']['stopping']] == ['Patience', 'ProjectedGradient', 'FeasibleWithin']
    again, rerun = runRecord.resumeRun(loose.record)
    assert np.array_equal(rerun.result.q_final, loose.result.q_final)
    return f"{n} steps instead of {len(run.result.alpha_history) + 1}"


def testUnrepairableStartGivesUp():
    """From a length-only result with tubes through each other (clearance
    -1.5 r), no state becomes feasible: the run gives up (after
    DEFAULT_FEASIBLE_WITHIN outer steps, or earlier by the divergence guard),
    reports it, returns a tree that satisfies the node conditions (the
    initial one), and warns that it collides."""
    tree = randomTree(8, 7, 0.5)
    configurations = randomConfigurations(tree, 3, seed=7)
    short, _ = optimizeTreeLength(tree, collisionCheck='never')
    start = time.time()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        result, run = optimizeTreeLength(short, collisionCheck='always', configurations=configurations)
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
    runRecord.temporaryRecordRoot()             # run records, deleted at exit
    tests = [testDirect, testTwoStage, testSearchFindsBoundary, testPeriodicSearch, testStopAtCollision, testAdaptive,
             testCheckEveryN, testCollisionCheckValues, testAutoTwoStage, testAvoidStopping, testUnrepairableStartGivesUp]
    if '--slow' in sys.argv:
        tests.append(testAutoFallback)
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
