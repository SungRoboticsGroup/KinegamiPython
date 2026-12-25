"""
Records of optimizeTreeLength runs, to inspect any state of a run afterwards
without rerunning it, and to resume a run that stopped (killed, crashed, the
laptop closed) from its last checkpoint.

optimizeTreeLength(record=True) (the default) writes one directory per call,
under DEFAULT_RECORD_ROOT (save/runs, or $KINEGAMI_RUN_DIR) unless record
names one:

    call.pkl, call.json   the tree and every argument (resumeRun reruns the call)
    done.json             written when the call finishes: strategy, attempts, collisions,
                          verifySeconds
    <stage>/              one per optimize_tree run the call makes, named
                          lengthOnly, twoStage, adaptive, everyN, binary, always
                          or never (run.strategy names the one returned; records
                          made before 2026-12-23 have single, search and direct):
        stage.json        its parameters, a fingerprint of its inputs, code versions
        start.pkl         the KinematicTree it starts from, the configurations,
                          q_initial and the clearance options (to rebuild the
                          exact model and clearance the optimizer used)
        steps.rec         dubins_gd.recording: every outer step's history entries
                          (q included), written as the run goes, and a checkpoint
                          of the optimizer's state every checkpointEvery steps
        run.pkl           the finished TreeRun

Inspecting: loadRun(directory) gives a RunView; view.stages[name] is a
StageView with the histories (as far as they were recorded), q(k), tree(k)
(the KinematicTree at recorded state k), inequality() / clearance() (the ones
the optimizer used, rebuilt) and evaluate(k); view.collisionCheck is the
call's collisionCheck (translated for records made before it existed,
dubinsGradientDescent.legacyCollisionCheck).

Resuming: resumeRun(directory), or optimizeTreeLength(..., record=directory)
with the same arguments: finished stages are loaded from run.pkl, a stage
that stopped part way continues from its last checkpoint (bit for bit as if
it had not stopped), and later stages run as usual.  A stage whose inputs
differ from the recorded ones (another tree, other arguments) raises
ValueError instead of mixing two runs.  Records made before collisionCheck
replaced avoidCollisions / start / search (2026-12-23) cannot be resumed.

Time spent recording is measured (run.recordingSeconds, wall, and
run.recordingCpuSeconds) and left out of TreeRun.cpu_seconds; scripts that
time runs on the wall clock subtract run.recordingSeconds (and
run.verifySeconds, optimizeTreeLength's final KinematicTree check).
"""
from __future__ import annotations

import datetime
import hashlib
import itertools
import json
import os
import pickle
import subprocess
import time
from typing import Optional

import numpy as np

from dubins_gd import recording
from dubins_gd.path_optimizer import TreeModel, optimize_tree
from dubins_gd.stopping import Custom, to_spec

DEFAULT_RECORD_ROOT = os.environ.get('KINEGAMI_RUN_DIR', os.path.join('save', 'runs'))
DEFAULT_CHECKPOINT_EVERY = 10     # measureRecordingOverhead.py: every step costs about the same CPU, twice the disk
_REPO = os.path.dirname(os.path.abspath(__file__))
_counter = itertools.count()
_versions = None


def codeVersions() -> dict:
    """Commit and whether there are uncommitted changes, for KinegamiPython
    and the dubins_gd submodule (computed once per process)."""
    global _versions
    if _versions is None:
        def git(path, *args):
            try:
                return subprocess.run(['git', '-C', path, *args], capture_output=True, text=True,
                                      timeout=10).stdout.strip()
            except Exception:
                return None
        _versions = {}
        for name, path in (('KinegamiPython', _REPO),
                           ('dubins_gd', os.path.join(_REPO, 'external', 'DubinsPathOptimization'))):
            status = git(path, 'status', '--porcelain', '--untracked-files=no')
            _versions[name] = {'commit': git(path, 'rev-parse', 'HEAD'),
                               'dirty': None if status is None else bool(status)}
    return _versions


def _jsonable(value):
    if isinstance(value, dict):
        return {str(k): _jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        if value and all(type(v).__module__ == 'dubins_gd.stopping' or
                         (isinstance(v, tuple) and v[:1] == ('Custom',)) for v in value):
            value = tuple(Custom(None, v[1]) if isinstance(v, tuple) else v for v in value)
            return to_spec(value)
        return [_jsonable(v) for v in value]
    if isinstance(value, (np.floating, np.integer)):
        return value.item()
    if isinstance(value, np.ndarray):
        return value.tolist()
    if value is None or isinstance(value, (bool, int, float, str)):
        return value
    return repr(value)


def _writeJson(path, data):
    with open(path, 'w') as f:
        json.dump(_jsonable(data), f, indent=1)


def _writePickle(path, data):
    tmp = path + '.tmp'
    with open(tmp, 'wb') as f:
        pickle.dump(data, f, protocol=pickle.HIGHEST_PROTOCOL)
    os.replace(tmp, path)


def temporaryRecordRoot() -> str:
    """Send this process's run records to a new temporary directory, deleted
    when the process exits (sets $KINEGAMI_RUN_DIR, which child processes
    inherit).  For test scripts: call it only when the script runs as main,
    so a script that imports a test module (e.g. for randomTree) keeps its
    records where it put them."""
    import atexit
    import shutil
    import tempfile
    root = tempfile.mkdtemp(prefix='kinegami_runs_')
    os.environ['KINEGAMI_RUN_DIR'] = root
    atexit.register(shutil.rmtree, root, ignore_errors=True)
    return root


def newRecordDirectory(root: Optional[str] = None) -> str:
    if root is None:
        root = os.environ.get('KINEGAMI_RUN_DIR', DEFAULT_RECORD_ROOT)
    stamp = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
    while True:
        path = os.path.join(root, f"{stamp}_{os.getpid()}_{next(_counter)}")
        if not os.path.exists(path):
            os.makedirs(path)
            return path


class RecordMismatch(ValueError):
    """The directory holds the record of another call or run."""


class Recorder:
    """The record of one optimizeTreeLength call (see the module docstring).
    stage() runs (or loads, or resumes) one optimize_tree run.  Accumulates
    the time spent recording in seconds / cpuSeconds."""

    def __init__(self, directory: str, checkpointEvery: Optional[int] = None):
        self.directory = directory
        self.checkpointEvery = DEFAULT_CHECKPOINT_EVERY if checkpointEvery is None else int(checkpointEvery)
        os.makedirs(directory, exist_ok=True)
        self.seconds = 0.0
        self.cpuSeconds = 0.0
        self.stages = []            # (name, 'ran' | 'loaded' | 'resumed from step k')

    def _timed(self, fn, *args):
        w, c = time.perf_counter(), time.process_time()
        try:
            return fn(*args)
        finally:
            self.seconds += time.perf_counter() - w
            self.cpuSeconds += time.process_time() - c

    def saveCall(self, arguments: dict) -> None:
        def save():
            path = os.path.join(self.directory, 'call.pkl')
            if os.path.exists(path):
                with open(path, 'rb') as f:
                    old = pickle.load(f)
                if _fingerprint(old) != _fingerprint(arguments):
                    raise RecordMismatch(f"{self.directory} records a call with other arguments; "
                                     "record a new run in another directory")
                return
            _writePickle(path, arguments)
            _writeJson(os.path.join(self.directory, 'call.json'),
                       {**{k: v for k, v in arguments.items() if k != 'tree'},
                        'joints': len(arguments['tree'].Joints), 'versions': codeVersions(),
                        'created': datetime.datetime.now().isoformat(timespec='seconds')})
        self._timed(save)

    def finish(self, run, result) -> None:
        def save():
            _writeJson(os.path.join(self.directory, 'done.json'), {
                'strategy': getattr(run, 'strategy', None), 'attempts': getattr(run, 'attempts', None),
                'collisions': getattr(run, 'collisions', None),
                'verifySeconds': getattr(run, 'verifySeconds', 0.0), 'message': run.result.message,
                'converged': run.result.converged, 'links': run.tree_after.edge_length(),
                'stages': self.stages, 'recordingSeconds': self.seconds})
        self._timed(save)

    def stage(self, name: str, startTree, rootOnAxis: bool, pathTree, kwargs: dict,
              q_initial=None, clearanceOptions: Optional[dict] = None):
        """optimize_tree(pathTree, q_initial=q_initial, **kwargs), recorded in
        <directory>/<name>: loaded if that run finished, resumed from its last
        checkpoint if it stopped part way.  startTree (the KinematicTree
        pathTree was made from) and clearanceOptions (clearanceInequality's
        arguments besides the tree, None without collision avoidance) let
        loadRun rebuild the model and clearance."""
        folder = os.path.join(self.directory, name)
        spec = {k: v for k, v in kwargs.items() if k not in ('inequality', 'accept_step')}
        if 'accept_step' in kwargs:                 # (a function too; optimizeTreeLength's noPassThrough)
            spec['noPassThrough'] = True
        if 'stopping' in spec:      # a caller's Custom rule (a closure) is kept by its label
            spec['stopping'] = tuple(('Custom', r.name) if isinstance(r, Custom) else r for r in spec['stopping'])
        fingerprint = _fingerprint({'pathTree': _treeKey(pathTree), 'kwargs': spec,
                                    'q_initial': q_initial, 'clearance': clearanceOptions})
        steps = os.path.join(folder, 'steps.rec')
        runPath = os.path.join(folder, 'run.pkl')

        def prepare():
            if os.path.exists(os.path.join(folder, 'stage.json')):
                with open(os.path.join(folder, 'stage.json')) as f:
                    if json.load(f)['fingerprint'] != fingerprint:
                        raise RecordMismatch(f"{folder} records a run with other inputs; "
                                         "record a new run in another directory")
                if os.path.exists(runPath):
                    with open(runPath, 'rb') as f:
                        return 'loaded', pickle.load(f), None
                if os.path.exists(steps):
                    try:
                        state = recording.load_checkpoint(steps)
                    except ValueError:
                        state = None
                    if state is not None:
                        recording.truncate_after_checkpoint(steps, state)
                        return 'resume', state, recording.RunRecorder(
                            steps, checkpoint_every=self.checkpointEvery, append=True)
            os.makedirs(folder, exist_ok=True)
            _writeJson(os.path.join(folder, 'stage.json'), {
                'name': name, 'fingerprint': fingerprint, 'kwargs': spec, 'clearance': clearanceOptions,
                'q_initial': None if q_initial is None else 'start.pkl', 'checkpointEvery': self.checkpointEvery,
                'versions': codeVersions(), 'created': datetime.datetime.now().isoformat(timespec='seconds')})
            _writePickle(os.path.join(folder, 'start.pkl'), {
                'tree': startTree, 'rootOnAxis': rootOnAxis, 'q_initial': q_initial,
                'clearance': clearanceOptions, 'kwargs': spec})
            return 'ran', None, recording.RunRecorder(steps, checkpoint_every=self.checkpointEvery)

        how, state, recorder = self._timed(prepare)
        if how == 'loaded':
            self.stages.append((name, 'loaded'))
            return state
        if how == 'resume':
            run = optimize_tree(pathTree, resume=state, recorder=recorder, **kwargs)
            self.stages.append((name, f"resumed from step {state['step']}"))
        else:
            run = optimize_tree(pathTree, q_initial=q_initial, recorder=recorder, **kwargs)
            self.stages.append((name, 'ran'))
        self.seconds += run.result.logging_wall_seconds
        self.cpuSeconds += run.result.logging_cpu_seconds
        self._timed(_writePickle, runPath, run)
        return run


def _treeKey(pathTree):
    """The numbers that define a PathTree's optimization: its model's start
    state and bounds (the targets resolved)."""
    model = TreeModel(pathTree.copy().resolve_targets())
    return (model.n_total, model.get_q().tobytes(), np.asarray(model.q_min).tobytes(),
            np.asarray(model.q_max).tobytes())


def _fingerprint(data) -> str:
    def norm(v):
        if isinstance(v, dict):
            return {str(k): norm(x) for k, x in sorted(v.items(), key=lambda kv: str(kv[0]))}
        if isinstance(v, (list, tuple)):
            return [norm(x) for x in v]
        if isinstance(v, np.ndarray):
            return ('array', v.dtype.str, v.shape, v.tobytes().hex())
        if isinstance(v, bytes):
            return v.hex()
        if hasattr(v, 'Joints') and hasattr(v, 'Links'):        # a KinematicTree: its numbers
            from dubinsGradientDescent import toPathTree           # (a pickle's bytes can vary)
            return ('KinematicTree', len(v.Joints), float(v.r), norm(_treeKey(toPathTree(v, True))))
        if isinstance(v, (np.floating, np.integer)):
            return v.item()
        if v is None or isinstance(v, (bool, int, float, str)):
            return v
        return repr(v)
    return hashlib.sha256(repr(norm(data)).encode()).hexdigest()


# ---------------------------------------------------------------------------
# Inspecting a record
# ---------------------------------------------------------------------------

class StageView:
    """One recorded optimize_tree run (see the module docstring)."""

    def __init__(self, folder: str):
        self.folder = folder
        with open(os.path.join(folder, 'stage.json')) as f:
            self.info = json.load(f)
        with open(os.path.join(folder, 'start.pkl'), 'rb') as f:
            start = pickle.load(f)
        self.startTree = start['tree']
        self.rootOnAxis = start['rootOnAxis']
        self.q_initial = start['q_initial']
        self.clearanceOptions = start['clearance']
        self.kwargs = start['kwargs']
        self.histories = recording.histories(os.path.join(folder, 'steps.rec'))
        self.finished = os.path.exists(os.path.join(folder, 'run.pkl'))
        self._model = None
        self._inequality = None

    def __len__(self):
        """The number of recorded states (outer iterations, then final pass)."""
        return len(self.histories['q_history'])

    def run(self):
        """The finished TreeRun (None if the run did not finish)."""
        if not self.finished:
            return None
        with open(os.path.join(self.folder, 'run.pkl'), 'rb') as f:
            return pickle.load(f)

    def q(self, k: int) -> np.ndarray:
        return np.asarray(self.histories['q_history'][k], dtype=float)

    def model(self):
        """A TreeModel as the optimizer built it (its q layout is the records')."""
        if self._model is None:
            from dubinsGradientDescent import toPathTree
            self._model = TreeModel(toPathTree(self.startTree, self.rootOnAxis).copy().resolve_targets())
        return self._model

    def pathTree(self, k: int):
        """The PathTree at recorded state k."""
        model = self.model()
        model.set_q(self.q(k))
        tree = model.tree.copy()
        model.write_tree(tree)
        return tree

    def tree(self, k: int):
        """The KinematicTree at recorded state k (rebuilt as optimizeTreeLength
        rebuilds its result)."""
        from dubinsGradientDescent import fromPathTree
        return fromPathTree(self.startTree, self.pathTree(k))

    def inequality(self):
        """(inequality, clearance): what the optimizer evaluated, rebuilt from
        the start tree (None without collision avoidance)."""
        if self.clearanceOptions is None:
            return None
        if self._inequality is None:
            from dubinsGradientDescent import clearanceInequality
            options = {'allSpots': False, **self.clearanceOptions}      # (recorded since 2026-12-24)
            if options.get('cutoff') is None:        # recorded before 2026-12-24, when the default was 2r
                options['cutoff'] = 2 * self.startTree.r
            self._inequality = clearanceInequality(self.startTree, **options, rootOnAxis=self.rootOnAxis)
        return self._inequality

    def clearance(self):
        pair = self.inequality()
        return None if pair is None else pair[1]

    def evaluate(self, k: int, cutoff=None):
        """The clearance (TreeClearance.evaluate) the optimizer saw at state k."""
        options = self.clearanceOptions
        spots = None
        if options.get('allSpots'):
            spots = options['margin'] + options['cutoff']
        return self.clearance().evaluate(self.q(k), cutoff=cutoff, spots=spots)


class RunView:
    """A recorded optimizeTreeLength call: arguments, stages, outcome."""

    def __init__(self, directory: str):
        self.directory = directory
        with open(os.path.join(directory, 'call.pkl'), 'rb') as f:
            self.arguments = pickle.load(f)
        done = os.path.join(directory, 'done.json')
        self.done = None
        if os.path.exists(done):
            with open(done) as f:
                self.done = json.load(f)
        self.stages = {}                    # in the order they were made
        names = [n for n in os.listdir(directory) if os.path.exists(os.path.join(directory, n, 'stage.json'))]
        for name in sorted(names, key=lambda n: os.path.getmtime(os.path.join(directory, n, 'stage.json'))):
            self.stages[name] = StageView(os.path.join(directory, name))
        from dubinsGradientDescent import legacyCollisionCheck
        self.collisionCheck = legacyCollisionCheck(self.arguments)

    def __repr__(self):
        parts = [f"{n}: {len(s)} states{'' if s.finished else ' (unfinished)'}" for n, s in self.stages.items()]
        return f"RunView({self.directory}; {'; '.join(parts)}; {'done' if self.done else 'not done'})"


def loadRun(directory: str) -> RunView:
    return RunView(directory)


def resumeRun(directory: str, **overrides):
    """Rerun the recorded optimizeTreeLength call with the same record
    directory: finished stages are loaded, a stopped one resumes from its
    last checkpoint.  Returns (result, run) as optimizeTreeLength does."""
    from dubinsGradientDescent import optimizeTreeLength
    with open(os.path.join(directory, 'call.pkl'), 'rb') as f:
        arguments = pickle.load(f)
    if 'collisionCheck' not in arguments:
        from dubinsGradientDescent import legacyCollisionCheck
        raise ValueError(f"{directory} records a call made before collisionCheck replaced avoidCollisions, "
                         f"start and search (2026-12-23), which cannot be resumed; rerun it with "
                         f"collisionCheck={legacyCollisionCheck(arguments)!r} in a new record directory")
    if arguments['cutoff'] is None and arguments['collisionCheck'] != 'never':
        raise ValueError(f"{directory} records a call made when the default cutoff was 2r (before 2026-12-24), "
                         f"which cannot be resumed; rerun it with cutoff={2 * arguments['tree'].r} in a new record directory")
    arguments = {'keepValid': False, 'allSpots': False, **arguments, **overrides}      # (recorded only when on, since 2026-12-24)
    optimizeKwargs = arguments.pop('optimizeKwargs')
    tree = arguments.pop('tree')
    return optimizeTreeLength(tree, record=directory, **arguments, **optimizeKwargs)
