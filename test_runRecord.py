"""
Tests for run records (runRecord.py, optimizeTreeLength(record=...)): a
recorded call can be inspected state by state (the clearance the optimizer
saw, rebuilt from the record, matches what it recorded), rerunning a
finished record loads it, a run killed part way resumes from its last
checkpoint to exactly the result of the uninterrupted run, and a record of
another call is refused.  pruneRuns.py chooses and removes only old run
records.

Run: python test_runRecord.py  (about 1 minute)
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

import shutil
import sys
import tempfile
import time

import numpy as np

ROOT = tempfile.mkdtemp(prefix='kinegami_runs_')
os.environ['KINEGAMI_RUN_DIR'] = ROOT

from dubinsGradientDescent import DEFAULT_CUTOFF_RADII, optimizeTreeLength
from dubins_gd import recording
from runRecord import DEFAULT_CHECKPOINT_EVERY, loadRun, resumeRun
from test_dubinsGradientDescent import randomTree
from test_tubeClearance import randomConfigurations

_cache = {}


def recorded(checkpointEvery=None):
    """seed1, 5 joints, collisionCheck='staged' (length-only, then two-stage), recorded."""
    key = checkpointEvery
    if key not in _cache:
        tree = randomTree(1, 5, 0.5)
        configurations = randomConfigurations(tree, 3, seed=7)
        result, run = optimizeTreeLength(tree, collisionCheck='staged', configurations=configurations,
                                         checkpointEvery=checkpointEvery)
        _cache[key] = (tree, configurations, result, run)
    return _cache[key]


def testRecordContents():
    """The record holds every stage, its histories are the run's, and the
    state at any step rebuilds: its tree, and the clearance the optimizer
    evaluated there (the smallest g it recorded, exactly)."""
    tree, configurations, result, run = recorded()
    assert run.record is not None and run.record.startswith(ROOT)
    view = loadRun(run.record)
    assert set(view.stages) == {'lengthOnly', 'twoStage'} and view.done['strategy'] == 'twoStage'
    stage = view.stages['twoStage']
    r = run.result
    assert len(stage) == len(r.q_history) and stage.finished
    assert np.array_equal(stage.q(len(stage) - 1), r.q_final)
    margin = stage.clearanceOptions['margin']
    for k in (0, len(stage) // 2, len(stage) - 1):
        evaluation = stage.evaluate(k, cutoff=margin + stage.clearanceOptions['cutoff'])
        finite = evaluation.clearance[np.isfinite(evaluation.clearance)]
        g = finite.min() - margin if finite.size else np.nan
        assert g == stage.histories['inequality_min_history'][k], (k, g, stage.histories['inequality_min_history'][k])
    final = stage.tree(len(stage) - 1)
    lengths = [sum(l.path.length for l in t.Links if l is not None) for t in (final, result)]
    assert abs(lengths[0] - lengths[1]) < 1e-9, lengths
    assert run.recordingSeconds > 0 and run.recordingCpuSeconds > 0
    return (f"{view}; recording {run.recordingSeconds:.2f} s wall of the call; "
            f"g at the last state matches the record exactly")


def testRerunLoads():
    """Rerunning a finished record loads every stage instead of running it."""
    tree, configurations, result, run = recorded()
    start = time.time()
    again, rerun = resumeRun(run.record)
    seconds = time.time() - start
    assert np.array_equal(rerun.result.q_final, run.result.q_final)
    assert [s[1] for s in loadRun(run.record).done['stages']] == ['loaded', 'loaded']
    return f"loaded in {seconds:.1f} s"


def testKilledRunResumes():
    """A copy of the record with the two-stage run cut off part way (its file
    truncated mid-record, no run.pkl, no done.json), as a killed run leaves
    it: resuming continues from the last checkpoint and ends exactly as the
    uninterrupted run, with checkpoints at the default interval and every step."""
    out = []
    for every in (None, 1):
        tree, configurations, result, run = recorded(every)
        copy = run.record + '_killed'
        shutil.copytree(run.record, copy)
        os.remove(os.path.join(copy, 'done.json'))
        os.remove(os.path.join(copy, 'twoStage', 'run.pkl'))
        steps = os.path.join(copy, 'twoStage', 'steps.rec')
        with open(steps, 'r+b') as f:
            f.truncate(int(os.path.getsize(steps) * 0.6) + 5)
        _, resumed = resumeRun(copy)
        r, s = run.result, resumed.result
        assert np.array_equal(r.q_final, s.q_final) and r.message == s.message and r.n_iter == s.n_iter
        assert len(r.q_history) == len(s.q_history)
        stages = dict(loadRun(copy).done['stages'])
        assert stages['lengthOnly'] == 'loaded' and stages['twoStage'].startswith('resumed from step')
        assert s.resumed_from_step > 0
        view = loadRun(copy).stages['twoStage']
        assert np.array_equal(np.array(view.histories['q_history']), np.array(r.q_history))
        out.append(f"every {every or DEFAULT_CHECKPOINT_EVERY}: {stages['twoStage']} of {len(r.alpha_history)}")
    return "; ".join(out) + "; identical results"


def testKilledSearchResumes():
    """collisionCheck='adaptive' stops its length-only run at the first collision (a
    Custom stopping rule with state of its own).  With that run cut off part
    way and resumed, the rule's checkpointed state carries over: the run
    stops at the same step, and the search finds the same state, which the
    search stage's fingerprint (q_initial included) confirms by loading its
    finished run.  (seed108, 4 joints; round ends, to keep it quick.)"""
    tree = randomTree(108, 4, 0.7)
    configurations = randomConfigurations(tree, 3, seed=7)
    result, run = optimizeTreeLength(tree, configurations=configurations, flatEnds=False, checkpointEvery=5)
    view = loadRun(run.record)
    short = view.stages['lengthOnly'].run().result
    assert 'first collision' in short.message and list(view.stages) == ['lengthOnly', 'adaptive']
    copy = run.record + '_killed'
    shutil.copytree(run.record, copy)
    os.remove(os.path.join(copy, 'done.json'))
    os.remove(os.path.join(copy, 'lengthOnly', 'run.pkl'))
    steps = os.path.join(copy, 'lengthOnly', 'steps.rec')
    with open(steps, 'r+b') as f:
        f.truncate(int(os.path.getsize(steps) * 0.6) + 5)
    _, resumed = resumeRun(copy)
    stages = dict(loadRun(copy).done['stages'])
    assert stages['lengthOnly'].startswith('resumed from step') and stages['adaptive'] == 'loaded', stages
    again = loadRun(copy).stages['lengthOnly'].run().result
    assert again.message == short.message and again.resumed_from_step > 0
    assert np.array_equal(np.array(again.q_history), np.array(short.q_history))
    assert resumed.search.index == run.search.index and resumed.search.checked == run.search.checked
    assert np.array_equal(resumed.result.q_final, run.result.q_final)
    return (f"length-only stopped after {len(short.q_history)} states, {stages['lengthOnly']}; "
            f"search state {run.search.index} again")


def testKilledRiskySetResumes():
    """With riskyOnly the clearances depend on the states evaluated before:
    a collision-avoiding run cut off part way still ends exactly as the
    uninterrupted run, its risky set restored from the checkpoint."""
    tree = randomTree(27, 4, 0.5)
    configurations = randomConfigurations(tree, 1, seed=7)
    _, run = optimizeTreeLength(tree, configurations=configurations, riskyOnly=True, checkpointEvery=10)
    r = run.result
    out = []
    for share in (0.4, 0.8):
        copy = f"{run.record}_killed{share}"
        shutil.copytree(run.record, copy)
        os.remove(os.path.join(copy, 'done.json'))
        os.remove(os.path.join(copy, 'adaptive', 'run.pkl'))
        steps = os.path.join(copy, 'adaptive', 'steps.rec')
        with open(steps, 'r+b') as f:
            f.truncate(int(os.path.getsize(steps) * share) + 5)
        state = recording.load_checkpoint(steps)['monitor']['custom']
        assert len(state) == 1 and np.any(next(iter(state.values()))), "no risky set in the checkpoint"
        _, resumed = resumeRun(copy)
        s = resumed.result
        assert np.array_equal(r.q_final, s.q_final) and r.message == s.message and r.n_iter == s.n_iter
        assert np.array_equal(np.array(r.q_history), np.array(s.q_history))
        assert s.resumed_from_step > 0
        out.append(str(s.resumed_from_step))
    return f"resumed from steps {', '.join(out)} of {len(r.alpha_history)}; identical results"


def testOtherCallRefused():
    """A record directory of another call is not reused."""
    tree, configurations, result, run = recorded()
    try:
        optimizeTreeLength(randomTree(0, 4, 0.0), collisionCheck='staged', configurations=configurations,
                           record=run.record)
    except ValueError as e:
        return f"refused: {e}"
    raise AssertionError("a record of another call was reused")


def testNoRecord():
    before = set(os.listdir(ROOT))
    _, run = optimizeTreeLength(randomTree(0, 4, 0.0), collisionCheck='never', record=False)
    assert run.record is None and set(os.listdir(ROOT)) == before and run.recordingSeconds == 0


def testGivenStart():
    """A q_initial passed to optimizeTreeLength starts the run from it,
    recorded or not, with identical results (it reached optimize_tree twice
    with recording on, a TypeError)."""
    from dubins_gd.path_optimizer import TreeModel
    from dubinsGradientDescent import toPathTree
    tree = randomTree(0, 4, 0.0)
    configurations = randomConfigurations(tree, 3, seed=7)
    model = TreeModel(toPathTree(tree).copy().resolve_targets())
    q0 = model.get_q() + 1e-3 * np.random.default_rng(0).standard_normal(model.n_total)
    out = []
    for record in (True, False):
        _, run = optimizeTreeLength(tree, collisionCheck='always', configurations=configurations,
                                    q_initial=q0, record=record)
        out.append(run)
    a, b = out
    assert np.array_equal(a.result.q_history[0], b.result.q_history[0])
    assert not np.array_equal(a.result.q_history[0], model.get_q())
    assert np.array_equal(a.result.q_final, b.result.q_final)
    view = loadRun(a.record)
    assert np.array_equal(view.stages['always'].q_initial, q0)
    return f"links {a.tree_after.edge_length():.4f} both ways"


def testLegacyRecord():
    """A record made before collisionCheck (avoidCollisions, start, search in
    call.pkl; stage folders single, search, direct) still loads, with its
    collisionCheck translated, and resumeRun refuses it with that value."""
    import pickle
    tree, configurations, result, run = recorded()
    old = run.record + '_legacy'
    shutil.copytree(run.record, old)
    with open(os.path.join(old, 'call.pkl'), 'rb') as f:
        call = pickle.load(f)
    out = []
    for legacy, expected in ((dict(avoidCollisions=True, start='auto'), 'staged'),
                             (dict(avoidCollisions=True, start='search', search='periodic', checkEvery='auto',
                                   stopAtCollision=True), 'adaptive'),
                             (dict(avoidCollisions=True, start='search', search='periodic', checkEvery=4), 4),
                             (dict(avoidCollisions=True, start='search'), 'binary'),
                             (dict(avoidCollisions=True, start='tree'), 'always'),
                             (dict(avoidCollisions=False), 'never')):
        arguments = {k: v for k, v in call.items() if k not in ('collisionCheck', 'verifyFinal')}
        with open(os.path.join(old, 'call.pkl'), 'wb') as f:
            pickle.dump({**arguments, **legacy, 'checkCollisions': None}, f)
        view = loadRun(old)
        assert view.collisionCheck == expected, (legacy, view.collisionCheck)
        assert list(view.stages) == ['lengthOnly', 'twoStage']
        out.append(str(expected))
    try:
        resumeRun(old)
    except ValueError as e:
        assert "collisionCheck='never'" in str(e), e
        return f"translated: {', '.join(out)}; resume refused"
    raise AssertionError("resumeRun accepted an old record")


def testDefaultCutoff():
    """A record states the default cutoff its runs used.  In records made when
    it was 2r (before 2026-12-24) it is None: they load with 2r, and resumeRun
    refuses them with that value."""
    import pickle
    tree, configurations, result, run = recorded()
    view = loadRun(run.record)
    expected = DEFAULT_CUTOFF_RADII * tree.r
    assert view.arguments['cutoff'] == expected == view.stages['twoStage'].clearanceOptions['cutoff']

    def rows(stage, cutoff):
        """Pairs the stage's inequality reports over some states; the same as evaluate's within cutoff."""
        inequality, clearance = stage.inequality()
        count = 0
        for k in range(0, len(stage), max(1, len(stage) // 10)):
            model = stage.model()
            model.set_q(stage.q(k))
            g = inequality(model)[0]
            spots = cutoff if stage.clearanceOptions.get('allSpots') else None
            result = clearance.evaluate(stage.q(k), cutoff=cutoff, spots=spots)
            d = result.clearance[np.isfinite(result.clearance)]
            if spots is not None:
                d = np.concatenate([d, result.spots.clearance])
            assert np.array_equal(g, d), k
            count += len(g)
        return count
    old = run.record + '_cutoffNone'
    shutil.copytree(run.record, old)
    with open(os.path.join(old, 'call.pkl'), 'rb') as f:
        call = pickle.load(f)
    with open(os.path.join(old, 'call.pkl'), 'wb') as f:
        pickle.dump({**call, 'cutoff': None}, f)
    stage = loadRun(old).stages['twoStage']
    stage.clearanceOptions = {**stage.clearanceOptions, 'cutoff': None}
    now, before = rows(view.stages['twoStage'], expected), rows(stage, 2 * tree.r)
    assert 0 < now < before, (now, before)
    try:
        resumeRun(old)
    except ValueError as e:
        assert f"cutoff={2 * tree.r}" in str(e), e
        return f"{now} pairs reported (default), {before} (old record, 2r); resume refused"
    raise AssertionError("resumeRun accepted a record of the old default cutoff")


def testPruneRuns():
    """pruneRuns.py on a temporary directory of fake records: a dry run
    removes nothing; --older-than and --max-total choose the oldest records,
    never a directory without call.pkl nor a recent record; --delete
    removes exactly the chosen ones."""
    import io
    import pruneRuns
    root = tempfile.mkdtemp(prefix='kinegami_prune_')
    try:
        now = time.time()
        ages = dict(a=10, b=5, c=2, d=0.01)            # days since the last change
        for name, days in ages.items():
            path = os.path.join(root, name)
            os.makedirs(os.path.join(path, 'lengthOnly'))
            for file, size in (('call.pkl', 1000), (os.path.join('lengthOnly', 'steps.rec'), 9000)):
                with open(os.path.join(path, file), 'wb') as f:
                    f.write(b'x' * size)
            stamp = now - days * 86400
            for folder, _, files in os.walk(path):
                for file in files:
                    os.utime(os.path.join(folder, file), (stamp, stamp))
                os.utime(folder, (stamp, stamp))
        os.makedirs(os.path.join(root, 'notARecord'))   # no call.pkl
        old = now - 30 * 86400
        os.utime(os.path.join(root, 'notARecord'), (old, old))
        records = pruneRuns.findRecords([root])
        assert [os.path.basename(r[0]) for r in records] == ['a', 'b', 'c', 'd']
        assert all(r[1] == 10000 for r in records)

        def names(chosen):
            return [os.path.basename(r[0]) for r in chosen]
        quiet = io.StringIO()
        assert names(pruneRuns.prune([root], olderThanDays=3, out=quiet)) == ['a', 'b']
        assert sorted(os.listdir(root)) == ['a', 'b', 'c', 'd', 'notARecord']      # dry run
        assert names(pruneRuns.prune([root], maxTotalBytes=25000, out=quiet)) == ['a', 'b']
        assert names(pruneRuns.prune([root], maxTotalBytes=0, out=quiet)) == ['a', 'b', 'c']  # d is recent
        assert names(pruneRuns.prune([root], olderThanDays=7, maxTotalBytes=35000, out=quiet)) == ['a']
        assert names(pruneRuns.prune([root], olderThanDays=3, delete=True, out=quiet)) == ['a', 'b']
        assert sorted(os.listdir(root)) == ['c', 'd', 'notARecord']
        return "dry run, --older-than, --max-total, recent and non-record directories kept, --delete"
    finally:
        shutil.rmtree(root, ignore_errors=True)


if __name__ == '__main__':
    tests = [testRecordContents, testRerunLoads, testKilledRunResumes, testOtherCallRefused, testNoRecord,
             testGivenStart, testKilledSearchResumes, testKilledRiskySetResumes, testLegacyRecord, testDefaultCutoff,
             testPruneRuns]
    failed = 0
    for test in tests:
        start = time.time()
        try:
            out = test()
            note = f"  {out}" if out is not None else ""
            print(f"PASS {test.__name__} ({time.time() - start:.1f} s){note}", flush=True)
        except Exception as e:
            import traceback
            traceback.print_exc()
            failed += 1
            print(f"FAIL {test.__name__}: {type(e).__name__}: {e}", flush=True)
    print(f"{len(tests) - failed}/{len(tests)} passed")
    shutil.rmtree(ROOT, ignore_errors=True)
    sys.exit(1 if failed else 0)
