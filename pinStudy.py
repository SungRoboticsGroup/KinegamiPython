"""Pinning: go on with the length-only descent after a collision, with the
colliding parts held where they are (a study; not an option of
optimizeTreeLength).

    .venv/bin/python pinStudy.py [seed259 chain335 ...] [--option riskyTol]    check single cases
    .venv/bin/python adaptiveSpeedStudy.py --variants riskyTol pin:riskyTol ...    timed runs

optimizePinned:
 1. the length-only descent to the last collision-free state before its first
    collision, as collisionCheck='adaptive' does;
 2. every node of a colliding pair is pinned where it is (dubins_gd Pinned():
    the joint of a module, both ends of a link, whose six path variables the
    two ends then fix);
 3. the length-only descent of the rest, with the same checks, to its next
    collision; those nodes are pinned too, and so on;
 4. until the descent converges, a round shortens the links by less than
    MIN_GAIN, no new node can be pinned, or no link is left with a free end;
    (or the pinned model cannot be built: polish leaves a node condition
    unmet by more than NewGD accepts);
 5. every pin is released, and the collision-avoiding run starts from there.
Pinned nodes are fixed in every configuration too: a configuration moves
bodies by fixed rigid motions, which moves along the axes do not change.  The
clearance of a pinned pair can still change if its path window does (it
depends on the lengths of the links between the two): then nothing new can be
pinned, and the pinning ends there.

Between the pinned models and the original one the variables are carried over
(PinnedModel.full): link variables and slides along axes are the same numbers;
a Free node's six are taken anew from its frame, as its anchor is another one.
So the released run has the model 'adaptive' has, with another start."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')
import time
import numpy as np
from spatialmath.base import trinv

from dubins_gd import DEFAULT_STOPPING, OnAxis, Pinned, optimize_tree
from dubins_gd.constraints import axis_coordinates
from dubins_gd.path_optimizer import TreeModel, _bounded_gn_step
from dubins_gd.stopping import FeasibleWithin
from dubinsGradientDescent import (DEFAULT_AVOID_STOPPING, DEFAULT_CUTOFF_RADII, DEFAULT_FEASIBLE_WITHIN,
                                   DEFAULT_MAX_VIOLATION_RADII, clearanceInequality,
                                   defaultSpacing, fromPathTree, nodeName, riskyCheckpoint, searchCollisionFree,
                                   stopAtFirstCollision, toPathTree)
from tubeClearance import EdgeObject

MIN_GAIN = 0.01
MAX_ROUNDS = 30
TOL = 1e-4                          # inequality_tol, constraint_tol


def polish(model, q, steps=5):
    """q moved onto the node conditions (Gauss-Newton), so that a tree can be
    rebuilt from it whose conditions hold."""
    model.set_q(q)
    for _ in range(steps):
        fk = model.fk()
        e = model.error(fk)
        if np.linalg.norm(e) < 1e-10:
            break
        model.set_q(_bounded_gn_step(model.jacobian(fk), e, model.get_q(), model.q_min, model.q_max))
    return model.get_q()


def nodeFramesOf(model):
    """Each node's frame at the model's state, from its own variables."""
    from dubins_gd.kinematics import forward_kinematics
    out = {}
    for v, nb in model.nodes.items():
        if nb.kind == 'free_leaf':              # (no variables: where its link ends)
            k = model.section_into[v]
            S = model.tree.nodes[v].S_p
            tip = forward_kinematics(model.sections[k].chain).T_frames[-1]
            out[v] = tip if S is None else tip @ S
        elif not len(nb.cols):
            out[v] = nb.anchor.copy()
        else:
            T = nb.anchor.copy()
            for j, x in zip(nb.chain.joints, model.get_q()[nb.cols]):
                T = T @ _virtual(j.joint_type, x)
            out[v] = T
    return out


def _virtual(kind, x):
    from spatialmath.base import transl, trotx, troty, trotz
    axis = kind[-1]
    if kind.startswith('prismatic'):
        return transl(*(x if a == axis else 0. for a in 'xyz'))
    return dict(x=trotx, y=troty, z=trotz)[axis](x)


def freeCoordinates(anchor, T):
    """free_frame_joints' values: T = anchor Trans(x, y, z) Rz Ry Rx."""
    M = trinv(anchor) @ T
    return np.array([*M[:3, 3], np.arctan2(M[1, 0], M[0, 0]), np.arcsin(np.clip(-M[2, 0], -1, 1)),
                     np.arctan2(M[2, 1], M[2, 2])])


class PinnedModel:
    """The original model at state q with some nodes pinned: pathTree, to
    optimize, and full(q'), its states in the original model's variables."""

    def __init__(self, model, resolved, q, pins):
        self.original = model
        model.set_q(polish(model, q))
        self.q0 = model.get_q()
        self.frames = nodeFramesOf(model)
        tree = resolved.copy()
        model.write_tree(tree)
        for v in pins:
            tree.nodes[v].condition = Pinned(self.frames[v].copy())
        self.pathTree = tree
        self.model = TreeModel(tree.copy().resolve_targets())
        here, there = [], []                    # same numbers: (original columns, this model's)
        self.moved = []                         # Free nodes: (node, original columns, this model's block)
        for a, b in zip(model.sections, self.model.sections):
            assert (a.parent, a.child) == (b.parent, b.child)
            here.append(a.cols[a.n_junction_start:])
            there.append(b.cols[b.n_junction_start:])
        for v, nb in model.nodes.items():
            other = self.model.nodes[v]
            if not len(nb.cols) or not len(other.cols):
                continue                        # no variables, or pinned: q0's stay
            if isinstance(resolved.nodes[v].condition, OnAxis):
                here.append(nb.cols)
                there.append(other.cols)
            else:
                self.moved.append((nb, other))
        self.here, self.there = np.concatenate(here), np.concatenate(there)

    def full(self, q):
        q = np.asarray(q, dtype=float)
        out = self.q0.copy()
        out[self.here] = q[self.there]
        for nb, other in self.moved:
            T = other.anchor.copy()
            for j, x in zip(other.chain.joints, q[other.cols]):
                T = T @ _virtual(j.joint_type, x)
            out[nb.cols] = freeCoordinates(nb.anchor, T)
        return out


class _State:
    def __init__(self, q):
        self.q = q

    def get_q(self):
        return self.q


class _Clearance:
    """What PeriodicSchedule uses of a TreeClearance, at a PinnedModel's states."""

    def __init__(self, clearance, pinned):
        self.clearance, self.pinned, self.objects = clearance, pinned, clearance.objects

    def samplePoints(self, q):
        return self.clearance.samplePoints(self.pinned.full(q))


def pairNodes(clearance, pair, parent):
    """The nodes whose poses fix both objects of a pair."""
    nodes = set()
    for o in clearance.pairs[pair]:
        obj = clearance.objects[o]
        nodes |= ({obj.child, parent[obj.child]} if isinstance(obj, EdgeObject) else
                  {node for terms in obj.vertices for _, node, _, _ in terms})
    return nodes


def optimizePinned(tree, configurations, record, options, check=False):
    """(result, run, info): see the module docstring.  options: the
    collision-avoiding run's, as optimizeTreeLength's avoidStopping, cutoff and
    riskyOnly.  check: also assert that pins hold and variables carry over."""
    from runRecord import Recorder
    options = dict(options)
    began = time.perf_counter()
    recorder = Recorder(record)
    spacing = defaultSpacing(r=tree.r, inequalityTol=TOL, margin=0., contactTolerance=tree.CONTACT_TOLERANCE * tree.r,
                             finalTol=1e-5)
    cutoff = options.get('cutoff') or DEFAULT_CUTOFF_RADII * tree.r
    clearanceOptions = dict(configurations=configurations, margin=0., cutoff=cutoff, spacing=spacing,
                            ignoreInitialOverlaps=False, flatEnds=True, trueDistance=False)
    inequality, clearance = clearanceInequality(tree, **clearanceOptions)
    pathTree = toPathTree(tree)
    resolved = pathTree.copy().resolve_targets()
    model = TreeModel(resolved.copy())
    parent = {nodeName(i): (nodeName(p) if p != -1 else None) for i, p in enumerate(tree.Parents)}
    edges = [(p, v) for v, p in parent.items() if p is not None]
    q, pins, rounds, length, why = model.get_q(), set(), [], None, 'round limit'

    def colliding(state):
        d = clearance.evaluate(state, cutoff=0.1 * tree.r).clearance
        return np.nonzero((d < -TOL).any(axis=0))[0]

    for k in range(MAX_ROUNDS):
        start = time.perf_counter()
        try:
            pinned = PinnedModel(model, resolved, q, pins)
        except ValueError as e:                 # the rebuilt tree misses a condition by more than NewGD's 1e-6
            why = f'no pinned model: {e}'
            break
        see = _Clearance(clearance, pinned)
        rule, schedules = stopAtFirstCollision(lambda m: inequality(_State(pinned.full(m.get_q()))), TOL, see)
        descent = optimize_tree(pathTree if k == 0 else pinned.pathTree, max_iter_before_final_pass=50000,
                                stopping=(rule,) + DEFAULT_STOPPING)
        found = searchCollisionFree(descent, lambda m: inequality(_State(pinned.full(m.get_q()))), TOL, 'periodic', see,
                                    schedule=schedules[-1])
        r = descent.result
        if found.index is None:                 # the start collides: nothing to pin against
            why = 'no collision-free state'
            break
        q = pinned.full(found.q)
        if check:
            model.set_q(q)
            e = np.linalg.norm(model.error(model.fk()))
            assert e < 2e-4 and abs(model.path_length() - found.length) < 1e-8, (e, model.path_length(), found.length)
            now = nodeFramesOf(model)
            assert all(np.abs(now[v] - pinned.frames[v]).max() < 1e-9 for v in pins), 'a pinned node moved'
        gain = None if length is None else 1 - found.length / length
        length = found.length
        rounds.append(dict(pins=len(pins), steps=len(r.q_history), index=int(found.index), length=float(length),
                           seconds=time.perf_counter() - start))
        later = [j for j in range(found.index + 1, len(r.q_history)) if r.constraint_error_history[j] < TOL]
        pairs = colliding(pinned.full(r.q_history[later[0]])) if later else []
        if not len(pairs):
            why = 'descent converged'
            break
        if gain is not None and gain < MIN_GAIN:
            why = f'round gained {gain:.2%}'
            break
        new = set().union(*(pairNodes(clearance, p, parent) for p in pairs)) - pins
        if not new:
            why = 'only pinned pairs collide'
            break
        pins |= new
        if all(p in pins and v in pins for p, v in edges):
            why = 'every link pinned'
            break
    released = q if rounds else None            # (a state of the last descent, or its first when that failed)

    # as optimizeTreeLength's collision-avoiding run
    stopping = tuple(options.get('avoidStopping', DEFAULT_AVOID_STOPPING)) + (FeasibleWithin(DEFAULT_FEASIBLE_WITHIN),)
    if options.get('riskyOnly'):
        clearanceOptions['riskyOnly'] = True
        inequality, clearance = clearanceInequality(tree, **clearanceOptions)
        stopping += (riskyCheckpoint(inequality),)
    name = 'adaptive' if released is not None else 'always'
    pinSeconds = time.perf_counter() - began
    run = recorder.stage(name, tree, True, pathTree, dict(
        max_iter_before_final_pass=50000, inequality=inequality, stopping=stopping,
        max_inequality_violation=DEFAULT_MAX_VIOLATION_RADII * tree.r), released, clearanceOptions)
    run.strategy, run.record = name, record
    result = fromPathTree(tree, run.tree_after)
    info = dict(rounds=rounds, pinnedNodes=len(pins), nodes=len(parent), pinningEnded=why, pinSeconds=pinSeconds,
                releaseLength=float(length) if length else None, seconds=time.perf_counter() - began - recorder.seconds)
    run.recordingSeconds = recorder.seconds
    return result, run, info


if __name__ == '__main__':
    import argparse, tempfile, warnings
    from adaptiveSpeedStudy import FIRST_CHAIN, SUITES, labelOf, variants
    from benchmarkCollisionAvoidance import makeTree
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('cases', nargs='*', default=['seed259'])
    p.add_argument('--option', default='riskyTol')
    args = p.parse_args()
    warnings.simplefilter('ignore')
    for s, n in SUITES['valid']:
        if labelOf(s, n).split('_')[0] in args.cases:
            tree, configurations = makeTree(s, (4, 8) if s >= FIRST_CHAIN else (4, 10), s >= FIRST_CHAIN)
            with tempfile.TemporaryDirectory() as folder:
                result, run, info = optimizePinned(tree, configurations, folder, variants()[args.option], check=True)
            print(labelOf(s, n), f"{info['seconds']:.0f} s, pinning {info['pinSeconds']:.0f} s ({info['pinningEnded']}), "
                  f"{info['pinnedNodes']} of {info['nodes']} nodes pinned; released at {info['releaseLength']:.3f}, "
                  f"final {run.tree_after.edge_length():.4f} after {len(run.result.alpha_history) + 1} steps: {run.result.message}")
            for x in info['rounds']:
                print('  ', x)
