"""
Local minima of collision-avoiding optimization on seed5 and seed8: do other starts reach
PSO's basin?  A study only (no restarts option in optimizeTreeLength).

Usage:
    python localMinimaStudy.py [--workers 8] [--out DIR]
    python localMinimaStudy.py --plot [--out DIR]

Trees and configurations as compareCollisionAvoidance.py (seed5_6joints, seed8_7joints;
current + 3 random, seed 7).  Where things stood (2026-12-22, flat ends): every
gradient-descent strategy ends at 39.266 (seed5) and 63.327 (seed8); PSO reaches 21.95
and 27.03 (comparePSOFlat.py).

Starts, each run with optimizeTreeLength's defaults otherwise (flat ends, margin 0):
    perturbed  the tree's own variables (toPathTree's model) plus Gaussian noise of
               standard deviation 1e-2, 3e-2, 1e-1, 8 starts each, with
               collisionCheck='adaptive' (q_initial starts the length-only descent; the
               inner loop repairs the node conditions first)
    descent    the states of the full length-only descent at 0%, 10%, ..., 100% of its
               recorded states (those meeting the node conditions), each run with
               collisionCheck='always' and q_initial = that state; states that collide
               (by the inequality optimizeTreeLength uses) are skipped, as a
               collision-avoiding run cannot start from them.  0% is the tree itself.

Per run: link length, validity (node condition error < 1e-4, no KinematicTree collision
in any configuration, exact flat-ended clearance > -6e-4 r), converged and the stop
message, wall time (recording and the final check left out).  Results go to
DIR/results.jsonl (rerunning skips finished runs), result trees to DIR/trees/ (and the
best valid result per tree to DIR/trees/<label>_best.tree); --plot writes
DIR/minima.png and DIR/minima.md.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

import argparse
import json
import shutil
import time
import traceback
import warnings

import numpy as np

OUT = os.path.join('save', 'overnight', '2026-12-23', 'minima')
TREES = {'seed5_6joints': (5, 6, 0.3), 'seed8_7joints': (8, 7, 0.5)}
GD_BEST = {'seed5_6joints': 39.266, 'seed8_7joints': 63.327}
PSO = {'seed5_6joints': 21.949, 'seed8_7joints': 27.029}
NOISES = [1e-2, 3e-2, 1e-1]
STARTS = 8
FRACTIONS = [i / 10 for i in range(11)]
FLAT_TOL = 6e-4


def jobs():
    """Every run, interleaved (round k of every tree and start kind before
    round k + 1), so that a run cut short still covers each kind."""
    groups = []
    for label in TREES:
        for noise in NOISES:
            groups.append([dict(label=label, kind='perturbed', noise=noise, start=k, name=f"perturbed{noise:g}_{k}")
                           for k in range(STARTS)])
        order = [1.0, 0.5, 0.2, 0.8, 0.0, 0.3, 0.7, 0.1, 0.9, 0.4, 0.6]       # spread out first
        groups.append([dict(label=label, kind='descent', fraction=f, name=f"descent{int(round(100 * f))}")
                       for f in order])
    for k in range(max(len(g) for g in groups)):
        for g in groups:
            if k < len(g):
                yield g[k]


def setup(label):
    from test_dubinsGradientDescent import randomTree
    from test_tubeClearance import randomConfigurations
    seed, n, branching = TREES[label]
    tree = randomTree(seed, n, branching)
    return tree, randomConfigurations(tree, 3, seed=7)


def runJob(job, out):
    from dubinsGradientDescent import optimizeTreeLength, optimize_tree, toPathTree, _QModel
    from dubins_gd.path_optimizer import TreeModel
    from benchmarkCollisionAvoidance import measure
    from scheduleStudy import avoidingInequality
    warnings.simplefilter('ignore')
    record = dict(job)
    try:
        tree, configurations = setup(job['label'])
        kwargs = dict(configurations=configurations)
        if job['kind'] == 'perturbed':
            model = TreeModel(toPathTree(tree).copy().resolve_targets())
            rng = np.random.default_rng([int(1e6 * job['noise']), job['start']])
            kwargs.update(collisionCheck='adaptive',
                          q_initial=model.get_q() + job['noise'] * rng.standard_normal(model.n_total))
        else:
            if job['fraction'] > 0:
                full = optimize_tree(toPathTree(tree), max_iter_before_final_pass=50000)
                r = full.result
                candidates = [k for k, e in enumerate(r.constraint_error_history) if e < 1e-4]
                k = candidates[int(round(job['fraction'] * (len(candidates) - 1)))]
                inequality, _ = avoidingInequality(tree, configurations)
                q = _QModel(len(r.q_final))
                q.q = np.array(r.q_history[k], dtype=float)
                g, _ = inequality(q)
                record.update(state=k, states=len(r.q_history), stateLength=float(r.path_length_history[k]),
                              stateClearance=float(g.min()) if len(g) else None)
                if len(g) and g.min() < -1e-4:
                    record['skipped'] = 'collides'
                    return record
                kwargs['q_initial'] = q.q
            kwargs['collisionCheck'] = 'always'
        began = time.time()
        result, run = optimizeTreeLength(tree, **kwargs)
        seconds = time.time() - began - run.recordingSeconds - run.verifySeconds
        m = measure(result, run, configurations, seconds)
        record.update({k: m[k] for k in ('links', 'seconds', 'converged', 'message', 'condition',
                                         'minFlatClearance', 'collisions', 'record')})
        record['strategy'] = run.strategy
        if getattr(run, 'search', None) is not None:
            record.update(searchIndex=run.search.index, searchLength=float(run.search.length))
        record['valid'] = (m['condition'] < 1e-4 and sum(m['collisions']) == 0
                           and m['minFlatClearance'] is not None and m['minFlatClearance'] > -FLAT_TOL * tree.r)
        trees = os.path.join(out, 'trees')
        os.makedirs(trees, exist_ok=True)
        record['tree'] = os.path.join(trees, f"{job['label']}_{job['name']}.tree")
        result.save(record['tree'], saveDir=False)
        with open(os.path.join(trees, f"{job['label']}_configs.json"), 'w') as f:
            json.dump([list(map(float, c)) for c in configurations], f)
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
            done = {(r['label'], r['name']) for r in map(json.loads, f)}
    todo = [j for j in jobs() if (j['label'], j['name']) not in done]
    print(f"{len(todo)} runs to do ({len(done)} done), {args.workers} workers", flush=True)
    with multiprocessing.get_context('fork').Pool(args.workers) as pool:
        for record in pool.imap_unordered(_runJob, [(j, args.out) for j in todo]):
            with open(path, 'a') as f:
                f.write(json.dumps(record, default=float) + '\n')
            status = ('ERROR ' + record['error'].strip().splitlines()[-1] if 'error' in record else
                      f"skipped ({record['skipped']}, state {record['state']})" if 'skipped' in record else
                      f"{record['links']:.3f} {'valid' if record['valid'] else 'INVALID'} {record['seconds']:.0f} s "
                      f"{record['message']}")
            print(f"{record['label']} {record['name']}: {status}", flush=True)


def plot(args):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    with open(os.path.join(args.out, 'results.jsonl')) as f:
        records = [json.loads(line) for line in f if line.strip()]
    ran = [r for r in records if 'links' in r]
    groups = [f"perturbed {n:g}" for n in NOISES] + ['descent']

    def group(r):
        return f"perturbed {r['noise']:g}" if r['kind'] == 'perturbed' else 'descent'

    fig, axes = plt.subplots(1, len(TREES), figsize=(13, 5))
    lines = ["# Local minima on seed5 and seed8", "",
             "Within 10%: valid results no longer than 1.1 x PSO's length.", "",
             "| tree | starts | runs | valid | within 10% of PSO | best valid | median valid |",
             "|---|---|---|---|---|---|---|"]
    for ax, label in zip(axes, TREES):
        mine = [r for r in ran if r['label'] == label]
        for i, g in enumerate(groups):
            rs = [r for r in mine if group(r) == g]
            x = i + np.random.default_rng(i).uniform(-0.15, 0.15, len(rs))
            ax.scatter(x, [r['links'] for r in rs], s=30, color=f"C{i}",
                       facecolors=[f"C{i}" if r['valid'] else 'none' for r in rs])
            valid = [r['links'] for r in rs if r['valid']]
            near = sum(L <= 1.1 * PSO[label] for L in valid)
            skipped = sum(1 for r in records if r['label'] == label and 'skipped' in r and group(r) == g)
            lines.append(f"| {label} | {g} | {len(rs)}{f' ({skipped} skipped: collide)' if skipped else ''} | "
                         f"{len(valid)} | {near} | {min(valid) if valid else float('nan'):.3f} | "
                         f"{np.median(valid) if valid else float('nan'):.3f} |")
        ax.axhline(GD_BEST[label], color='0.4', linestyle='--', label=f"GD best so far {GD_BEST[label]:.2f}")
        ax.axhline(PSO[label], color='C3', linestyle='-', label=f"PSO {PSO[label]:.2f}")
        ax.axhspan(PSO[label], 1.1 * PSO[label], color='C3', alpha=0.1)
        ax.set_xticks(range(len(groups)))
        ax.set_xticklabels(groups, fontsize=8)
        ax.set_ylabel('link length')
        ax.set_title(f"{label} (hollow: invalid)")
        ax.legend(fontsize=8)
        valid = [r for r in mine if r['valid']]
        if valid:
            best = min(valid, key=lambda r: r['links'])
            shutil.copy(best['tree'], os.path.join(args.out, 'trees', f"{label}_best.tree"))
            lines.append(f"| {label} | best: {best['name']} | | | | {best['links']:.3f} | |")
    fig.tight_layout()
    fig.savefig(os.path.join(args.out, 'minima.png'), dpi=120)
    lines += ["", "## Every run", "", "| tree | start | links | valid | converged | flat clearance | time (s) | message |",
              "|---|---|---|---|---|---|---|---|"]
    for r in sorted(records, key=lambda r: (r['label'], r['name'])):
        if 'error' in r:
            lines.append(f"| {r['label']} | {r['name']} | error | | | | | {r['error'].strip().splitlines()[-1]} |")
        elif 'skipped' in r:
            lines.append(f"| {r['label']} | {r['name']} | skipped: state {r['state']} collides "
                         f"({r['stateClearance']:.3f}) | | | | | |")
        else:
            lines.append(f"| {r['label']} | {r['name']} | {r['links']:.3f} | {r['valid']} | {r['converged']} | "
                         f"{r['minFlatClearance']:.1e} | {r['seconds']:.0f} | {r['message']} |")
    with open(os.path.join(args.out, 'minima.md'), 'w') as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines[:4 + 2 * (len(groups) + 1) + 2]))
    print(f"Wrote {args.out}/minima.png, minima.md")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--workers', type=int, default=8)
    parser.add_argument('--out', default=OUT)
    parser.add_argument('--plot', action='store_true')
    args = parser.parse_args()
    plot(args) if args.plot else run(args)


if __name__ == '__main__':
    main()
