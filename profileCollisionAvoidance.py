"""
Where the time of collision-avoiding optimization goes: optimizeTreeLength with
collisionCheck 'adaptive' and 'always' on seed1_5joints, seed5_6joints (compare-
CollisionAvoidance.py's trees) and chain302_6joints (a 6-joint gimbal chain,
test_dubinsGradientDescent.randomChain), 4 configurations each (current + 3 random,
seed 7), recording on (the default).

Usage:
    python profileCollisionAvoidance.py [--workers 6] [--out DIR]
    python profileCollisionAvoidance.py --plot [--out DIR]

Each call runs twice, in its own process:
  1. Under a stack sampler (a thread reading the main thread's stack every 2 ms,
     sys._current_frames): each sample goes to the first category its stack falls in,
     in this order:
        verifyFinal     KinematicTree.detectCollisions at the end (left out of timings)
        schedule        the periodic schedule's checks (PeriodicSchedule,
                        stopAtFirstCollision, searchCollisionFree), clearance included
        recording       runRecord.py, dubins_gd/recording.py, where their code runs
                        (not the stages runRecord.Recorder.stage runs)
        setup           toPathTree / fromPathTree, buildTreeClearance, defaultSpacing
        jacobians       the clearance Jacobians (tubeClearance: spatialPointJacobian,
                        pointsAndJacobian, _edgeJacobian, jacAt, _vertexJacobian,
                        _materialJacobians)
        clearance       the rest of the clearance evaluation (tubeClearance: forward
                        kinematics of the sections, samples, k-d queries, closest points
                        on segments, flat ends)
        projection      NewGD's projected step: null-space / active-set steps with their
                        QR, SVD and solves (null_space_step*, _projected_step_with_inequalities,
                        _projected_descent, _orthonormal_rows, _independent_rows,
                        _sym_solve, bound_active_set)
        innerLoop       the rest of NewGD (the Gauss-Newton inner loop on the node
                        conditions, forward kinematics, line search, bookkeeping)
        rest            everything else
     The sampler needs the GIL, so a sample can land a little after a long call that
     holds it; the shares are approximate.  Wall time per category = share x wall.
  2. Under cProfile: DIR/<label>_<check>.prof (open with `python -m pstats` or
     snakeviz), whose top functions by own and cumulative time go to profile.md.
     (cProfile's overhead inflates Python-heavy code, so the shares come from run 1.)

Writes DIR/results.jsonl, DIR/profile.png (stacked bars per run, seconds and shares)
and DIR/profile.md.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

import argparse
import json
import sys
import threading
import time
import traceback
import warnings

import numpy as np

OUT = os.path.join('save', 'overnight', '2026-12-23', 'profile')
CASES = {'seed1_5joints': ('tree', 1, 5, 0.5), 'seed5_6joints': ('tree', 5, 6, 0.3),
         'chain302_6joints': ('chain', 302, 6, None)}
CHECKS = ['adaptive', 'always']
CATEGORIES = ['verifyFinal', 'schedule', 'recording', 'setup', 'jacobians', 'clearance', 'projection',
              'innerLoop', 'rest']
JACOBIANS = {'spatialPointJacobian', 'pointsAndJacobian', '_edgeJacobian', 'jacAt', '_vertexJacobian',
             '_materialJacobians'}
PROJECTION = {'null_space_step', 'null_space_step_truncated', '_projected_step_with_inequalities',
              '_projected_descent', '_orthonormal_rows', '_independent_rows', '_sym_solve', 'bound_active_set'}
SCHEDULE = {'PeriodicSchedule', '_StopAtFirstCollision', 'searchCollisionFree'}
SETUP = {'toPathTree', 'fromPathTree', 'buildTreeClearance', 'defaultSpacing', 'clearanceErrorBudget'}


def categorize(stack):
    """The category of one sampled stack: [(file basename, qualified name)], outermost first."""
    files = {f for f, _ in stack}
    names = [q for _, q in stack]
    heads = {q.split('.')[0] for q in names}
    leaves = {q.split('.')[-1] for q in names}
    if 'KinematicTree.detectCollisions' in names and 'optimizeTreeLength' in names:
        return 'verifyFinal'
    if heads & SCHEDULE:
        return 'schedule'
    for f, _ in reversed(stack):                    # recording code itself, not a stage it runs
        if f in ('runRecord.py', 'dubins_gd/recording.py'):
            return 'recording'
        if f in ('dubins_gd/path_optimizer.py', 'tubeClearance.py', 'dubinsGradientDescent.py'):
            break
    if leaves & SETUP:
        return 'setup'
    inClearance = 'tubeClearance.py' in files
    if inClearance and leaves & JACOBIANS:
        return 'jacobians'
    if inClearance:
        return 'clearance'
    if leaves & PROJECTION:
        return 'projection'
    if any('dubins_gd' in f for f, _ in stack) or 'path_optimizer.py' in files:
        return 'innerLoop'
    return 'rest'


class Sampler:
    def __init__(self, interval=0.002):
        self.interval, self.counts, self.target = interval, {c: 0 for c in CATEGORIES}, threading.get_ident()
        self.running = False

    def _loop(self):
        while self.running:
            frame = sys._current_frames().get(self.target)
            stack = []
            while frame is not None:
                code = frame.f_code
                path = code.co_filename
                name = os.path.basename(path)
                if 'dubins_gd' in path:
                    name = 'dubins_gd/' + name
                stack.append((name, code.co_qualname))
                frame = frame.f_back
            self.counts[categorize(stack[::-1])] += 1
            time.sleep(self.interval)

    def __enter__(self):
        self.running = True
        self.thread = threading.Thread(target=self._loop, daemon=True)
        self.thread.start()
        return self

    def __exit__(self, *exc):
        self.running = False
        self.thread.join()


def setup(label):
    from test_dubinsGradientDescent import randomChain, randomTree
    from test_tubeClearance import randomConfigurations
    kind, seed, n, branching = CASES[label]
    tree = randomChain(seed, n) if kind == 'chain' else randomTree(seed, n, branching)
    return tree, randomConfigurations(tree, 3, seed=7)


def runJob(label, check, out):
    import cProfile
    import pstats
    import io
    from dubinsGradientDescent import optimizeTreeLength
    warnings.simplefilter('ignore')
    record = dict(label=label, check=check)
    try:
        tree, configurations = setup(label)
        began = time.time()
        with Sampler() as sampler:
            result, run = optimizeTreeLength(tree, collisionCheck=check, configurations=configurations)
        record.update(wall=time.time() - began, counts=sampler.counts, links=float(run.tree_after.edge_length()),
                      message=run.result.message, strategy=run.strategy, collisions=run.collisions,
                      recordingSeconds=run.recordingSeconds, verifySeconds=run.verifySeconds,
                      states=len(run.result.path_length_history))
        if getattr(run, 'search', None) is not None:
            record['searchEvaluations'] = run.search.evaluations

        tree, configurations = setup(label)
        profiler = cProfile.Profile()
        began = time.time()
        profiler.enable()
        optimizeTreeLength(tree, collisionCheck=check, configurations=configurations)
        profiler.disable()
        record['profiledWall'] = time.time() - began
        path = os.path.join(out, f"{label}_{check}.prof")
        profiler.dump_stats(path)
        record['prof'] = path
        for key in ('tottime', 'cumulative'):
            text = io.StringIO()
            pstats.Stats(path, stream=text).strip_dirs().sort_stats(key).print_stats(15)
            record[f"top_{key}"] = text.getvalue()
    except Exception:
        record['error'] = traceback.format_exc()
    return record


def _runJob(args):
    return runJob(*args)


def run(args):
    import multiprocessing
    os.makedirs(args.out, exist_ok=True)
    os.environ.setdefault('KINEGAMI_RUN_DIR', os.path.join(args.out, 'runs'))
    path = os.path.join(args.out, 'results.jsonl')
    done = set()
    if os.path.exists(path):
        with open(path) as f:
            done = {(r['label'], r['check']) for r in map(json.loads, f)}
    todo = [(label, check, args.out) for label in CASES for check in CHECKS if (label, check) not in done]
    print(f"{len(todo)} runs, {args.workers} workers", flush=True)
    with multiprocessing.get_context('fork').Pool(args.workers) as pool:
        for record in pool.imap_unordered(_runJob, todo):
            with open(path, 'a') as f:
                f.write(json.dumps(record, default=float) + '\n')
            status = ('ERROR ' + record['error'].strip().splitlines()[-1] if 'error' in record else
                      f"{record['wall']:.0f} s, " + ', '.join(f"{c} {n}" for c, n in record['counts'].items() if n))
            print(f"{record['label']} {record['check']}: {status}", flush=True)


def plot(args):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    with open(os.path.join(args.out, 'results.jsonl')) as f:
        records = [r for r in map(json.loads, f) if 'error' not in r]
    order = {(l, c): i for i, (l, c) in enumerate((l, c) for l in CASES for c in CHECKS)}
    records.sort(key=lambda r: order[(r['label'], r['check'])])
    names = [f"{r['label']}\n{r['check']}" for r in records]
    share = np.array([[r['counts'][c] / max(sum(r['counts'].values()), 1) for c in CATEGORIES] for r in records])
    seconds = share * np.array([r['wall'] for r in records])[:, None]
    fig, axes = plt.subplots(1, 2, figsize=(15, 5.5))
    for ax, values, title in ((axes[0], seconds, 'wall time (s) by category'),
                              (axes[1], 100 * share, 'share of wall time (%)')):
        bottom = np.zeros(len(records))
        for j, c in enumerate(CATEGORIES):
            ax.bar(range(len(records)), values[:, j], bottom=bottom, label=c, color=f"C{j}")
            bottom += values[:, j]
        ax.set_xticks(range(len(records)))
        ax.set_xticklabels(names, fontsize=8)
        ax.set_title(title)
    axes[0].legend(fontsize=8)
    fig.suptitle('Where the time goes (stack samples every 2 ms; recording on)')
    fig.tight_layout()
    fig.savefig(os.path.join(args.out, 'profile.png'), dpi=120)

    lines = ["# Where the time goes", "",
             "Share of wall time per category (stack samples; see profileCollisionAvoidance.py for the "
             "categories), wall time, link length and states of the returned run.", "",
             "| run | wall (s) | states | " + " | ".join(CATEGORIES) + " |",
             "|---|---|---|" + "---|" * len(CATEGORIES)]
    for r, s in zip(records, share):
        lines.append(f"| {r['label']} {r['check']} | {r['wall']:.0f} | {r['states']} | "
                     + " | ".join(f"{100 * x:.0f}%" for x in s) + " |")
    for r in records:
        lines += ["", f"## {r['label']} {r['check']}", "",
                  f"{r['links']:.3f}, {r['message']}; profiled run {r['profiledWall']:.0f} s "
                  f"(cProfile overhead); `{r['prof']}`", "", "Top by own time:", "```",
                  r['top_tottime'].strip().split('\n\n', 1)[-1], "```", "Top by cumulative time:", "```",
                  r['top_cumulative'].strip().split('\n\n', 1)[-1], "```"]
    with open(os.path.join(args.out, 'profile.md'), 'w') as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines[:6 + len(records)]))
    print(f"Wrote {args.out}/profile.png, profile.md")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--workers', type=int, default=6)
    parser.add_argument('--out', default=OUT)
    parser.add_argument('--plot', action='store_true')
    args = parser.parse_args()
    plot(args) if args.plot else run(args)


if __name__ == '__main__':
    main()
