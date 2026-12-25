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
import dubinsGradientDescent
from dubinsGradientDescent import countCollisions, fromPathTree
from tubeClearance import TreeClearance
from dubins_gd import DEFAULT_STOPPING, optimize_tree, path_optimizer
from dubins_gd.stopping import Patience, ProjectedGradient
from KinematicTree import loadKinematicTree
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
    tree = randomTree(52, 5, 0.3)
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
    assert periodic.evaluations < 60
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
    two-stage gives up (seed8 as built before 2026-12-25: the length-only
    result has tubes through each other): it falls back to the adaptive search and returns a valid result from there."""
    tree = loadKinematicTree(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'testCases', 'twoStageFails8.txt'))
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


def valid(tree, start, run, configurations):
    """What keepValid promises, checked apart from the optimizer's own report."""
    assert countCollisions(tree, configurations) == [0] * len(configurations)
    assert run.collisions == [0] * len(configurations)
    assert run.tree_after.condition_error_norm() < 1e-4
    assert tree.totalLength() <= start.totalLength() * (1 + 2e-6), (tree.totalLength(), start.totalLength())
    assert abs(tree.totalLength() - sum(j.neutralLength for j in tree.Joints)
               - run.tree_after.edge_length()) < 1e-6           # the tree returned is the run's


def testKeepValidFaultyRepair():
    """The guarantee does not rest on NewGD's inner loop working: with steps
    of it replaced by large random ones, a valid start still gives a valid
    result no longer than it, and every state of the run stays valid."""
    tree = randomTree(7, 4, 0.0)
    configurations = randomConfigurations(tree, 1, seed=7)
    assert countCollisions(tree, configurations) == [0] * len(configurations)
    step, out = path_optimizer._bounded_gn_step, []
    try:
        for seed in range(3):
            rng = np.random.default_rng(seed)

            def faulty(J, e, q, q_min, q_max, *args):
                q_new = step(J, e, q, q_min, q_max, *args)
                return np.clip(q_new + rng.normal(0, 1, len(q)), q_min, q_max) if rng.random() < 0.3 else q_new
            path_optimizer._bounded_gn_step = faulty
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                result, run = optimizeTreeLength(tree, collisionCheck='always', configurations=configurations,
                                                 record=False, max_iter_before_final_pass=400)
            path_optimizer._bounded_gn_step = step
            valid(result, tree, run, configurations)
            n = len(run.result.alpha_history) + 1
            assert max(run.result.constraint_error_history[:n]) < 1e-4
            assert np.nanmin(run.result.inequality_min_history[:n]) >= -1e-4
            out.append(f"{run.result.n_rejected} rejected of {n}, length {result.totalLength():.2f}")
    finally:
        path_optimizer._bounded_gn_step = step
    assert not out[0].startswith('0 ')
    return f"start {tree.totalLength():.2f}; " + '; '.join(out)


def testKeepValidFallback():
    """When the final check fails, the result is an earlier state of the run
    that passes it, or the tree as given (the check is replaced by one that
    also refuses every tree shorter than some length)."""
    tree = randomTree(7, 4, 0.0)
    configurations = randomConfigurations(tree, 1, seed=7)
    result, run = optimizeTreeLength(tree, collisionCheck='always', configurations=configurations, record=False)
    assert run.fallback is None and run.fallbackSeconds < 1
    count, out = dubinsGradientDescent.countCollisions, []
    lengths = np.array(run.result.path_length_history)
    modules = sum(j.neutralLength for j in tree.Joints)
    try:
        for share in (0.3, 0.0):                        # refuse all but the longest 30% of the way down, all but the start
            shortest = modules + lengths[-1] + (1 - share) * (lengths[0] - lengths[-1]) - (1e-9 if share == 0 else 0)
            dubinsGradientDescent.countCollisions = lambda t, c: (
                count(t, c) if t.totalLength() >= shortest - 1e-9 else [1] * len(c))
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter('always')
                early, back = optimizeTreeLength(tree, collisionCheck='always', configurations=configurations, record=False)
            assert any('returned' in str(w.message) for w in caught)
            valid(early, tree, back, configurations)
            assert early.totalLength() >= shortest - 1e-6
            if share:
                k = back.fallback['state']
                assert back.fallback['source'] == 0 and lengths[k + 1] + modules < shortest + 1e-3   # the last that passes
            out.append(f"{back.fallback} length {early.totalLength():.2f}")
        calls = []                                      # refuse everything but the second tree checked, the start

        def onlyStart(t, c):
            calls.append(t)
            return count(t, c) if len(calls) == 2 else [1] * len(c)
        dubinsGradientDescent.countCollisions = onlyStart
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            same, back = optimizeTreeLength(tree, configurations=configurations, record=False)
        assert back.fallback['source'] == 'start'
        valid(same, tree, back, configurations)
        out.append(f"{back.fallback} length {same.totalLength():.2f}")
    finally:
        dubinsGradientDescent.countCollisions = count
    return f"start {tree.totalLength():.2f}, normally {result.totalLength():.2f}; " + '; '.join(out)


def testKeepValidExceptions():
    """An exception anywhere in the call still gives a valid result no longer
    than the start, with a warning; unusable arguments still raise."""
    tree = randomTree(7, 4, 0.0)
    configurations = randomConfigurations(tree, 1, seed=7)
    names = ('optimize_tree', 'fromPathTree', 'countCollisions', 'searchCollisionFree')
    real = {name: getattr(dubinsGradientDescent, name) for name in names}
    evaluate, out = TreeClearance.evaluate, []

    def failing(name, which):
        """The function, raising on the calls numbered in which (from 1)."""
        calls = [0]

        def f(*args, **kwargs):
            calls[0] += 1
            if calls[0] in which:
                raise np.linalg.LinAlgError(f"injected into {name}")
            return (evaluate if name == 'evaluate' else real[name])(*args, **kwargs)
        return f
    cases = [('evaluate', range(60, 10 ** 9), 'always'),        # NewGD's own rescue (and nothing to repair it with)
             ('optimize_tree', (1,), 'adaptive'),               # the length-only run
             ('optimize_tree', (2,), 'staged'),                 # the two-stage run
             ('searchCollisionFree', (1,), 'adaptive'),
             ('fromPathTree', (1,), 'adaptive'),                # rebuilding the result
             ('countCollisions', (1,), 'adaptive')]             # checking it
    try:
        for name, which, check in cases:
            if name == 'evaluate':
                TreeClearance.evaluate = failing(name, which)
            else:
                setattr(dubinsGradientDescent, name, failing(name, which))
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter('always')
                result, run = optimizeTreeLength(tree, collisionCheck=check, configurations=configurations, record=False)
            TreeClearance.evaluate = evaluate
            for n in names:
                setattr(dubinsGradientDescent, n, real[n])
            assert any('injected into ' + name in str(w.message) for w in caught), name
            valid(result, tree, run, configurations)
            out.append(f"{name} {result.totalLength():.2f}")
    finally:
        TreeClearance.evaluate = evaluate
        for n in names:
            setattr(dubinsGradientDescent, n, real[n])
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        for wrong, kind in ((dict(nonsense=1), TypeError), (dict(active_set='nonsense'), ValueError)):
            try:
                optimizeTreeLength(tree, configurations=configurations, record=False, **wrong)
            except kind:
                continue
            raise AssertionError(f"{wrong} did not raise {kind.__name__}")
    return f"start {tree.totalLength():.2f}; " + ', '.join(out)


def testNoPassThrough():
    """noPassThrough changes nothing where no step comes near its limit, and
    keeps every step under it where one would."""
    tree = randomTree(7, 4, 0.0)
    configurations = randomConfigurations(tree, 1, seed=7)
    limit = dubinsGradientDescent.PASS_THROUGH_RADII

    def largest(run):
        _, clearance = clearanceInequality(tree, configurations)
        pairs = np.array(clearance.pairs)
        states = [clearance.samplePoints(q, byObject=True) for q in run.result.q_history[:len(run.result.alpha_history) + 1]]
        return max(np.linalg.norm(b[i] - a[i], axis=1).max() + np.linalg.norm(b[j] - a[j], axis=1).max()
                   for A, B in zip(states, states[1:]) for a, b in zip(A, B) for i, j in pairs)
    kwargs = dict(collisionCheck='always', configurations=configurations, record=False)
    _, free = optimizeTreeLength(tree, **kwargs)
    _, same = optimizeTreeLength(tree, noPassThrough=True, **kwargs)
    assert np.array_equal(free.result.q_final, same.result.q_final)
    moved = largest(free)
    try:
        dubinsGradientDescent.PASS_THROUGH_RADII = moved / 2
        result, run = optimizeTreeLength(tree, noPassThrough=True, **kwargs)
        assert largest(run) < moved / 2 and run.result.n_rejected > 0
        valid(result, tree, run, configurations)
    finally:
        dubinsGradientDescent.PASS_THROUGH_RADII = limit
    for wrong in (dict(collisionCheck='staged'), dict(collisionCheck='always', keepValid=False)):
        try:
            optimizeTreeLength(tree, noPassThrough=True, configurations=configurations, record=False, **wrong)
        except ValueError:
            continue
        raise AssertionError(f"noPassThrough was accepted with {wrong}")
    return (f"largest motion {moved:.2f} r ({limit} r allowed); limited to half: {run.result.n_rejected} steps refused, "
            f"length {result.totalLength():.2f} instead of {fromPathTree(tree, free.tree_after).totalLength():.2f}")


def testUnrepairableStartGivesUp():
    """From a length-only result with tubes through each other (clearance
    -1.5 r), no state becomes feasible: the run gives up (after
    DEFAULT_FEASIBLE_WITHIN outer steps, or earlier by the divergence guard),
    reports it, returns a tree that satisfies the node conditions (the
    initial one), and warns that it collides."""
    short = loadKinematicTree(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                           'testCases', 'invalid', 'lengthOnlyTangled8.txt'))
    configurations = randomConfigurations(short, 3, seed=7)        # (in neutral alone it can be repaired)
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
             testCheckEveryN, testCollisionCheckValues, testAutoTwoStage, testAvoidStopping, testUnrepairableStartGivesUp,
             testKeepValidFaultyRepair, testKeepValidFallback, testKeepValidExceptions, testNoPassThrough]
    if '--slow' in sys.argv:
        tests.append(testAutoFallback)
    named = [a for a in sys.argv[1:] if not a.startswith('-')]      # run only these
    tests = [t for t in tests if not named or t.__name__ in named]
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
