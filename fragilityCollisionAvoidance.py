"""
How sensitive collision-avoiding optimization is to small changes: the same tree run
with different clearance margins, and from slightly perturbed starts, with
optimizeTreeLength's collisionCheck (--collision-check; default 'adaptive': the length-only
descent up to its first collision, then the collision-avoiding run from there; 'always':
directly from the tree).

Usage:
    python fragilityCollisionAvoidance.py [--workers 12] [--collision-check adaptive|always|...] [--out DIR]
    python fragilityCollisionAvoidance.py --plot [--collision-check adaptive|always|...] [--out DIR]

Trees: seed5_6joints, seed3_7joints, seed11_6joints (compareCollisionAvoidance.py's) and
seed100_7joints (the benchmark's), 4 configurations each (current + 3 random, seed 7).
Runs per tree: margins 0 (the default, DEFAULT_MARGIN_RADII), 1e-4, 5e-4, 1e-3, 2e-3 r;
and at the default margin, four starts with the tree's variables perturbed by Gaussian
noise of standard deviation 1e-3 (q_initial; the inner loop repairs the node conditions
first; with 'adaptive' they start the length-only descent).  Everything else is
optimizeTreeLength's defaults.  Each record notes its collisionCheck, so several can
share DIR (records from before 2026-12-23 note start: 'search', now 'adaptive', or
'tree', now 'always', which records without either are).  (The overnight run,
save/overnight/fragility/, used the defaults of that time: margin 1e-3 r for the
perturbed starts, the earlier sampling, max_inequality_violation r/2.)  Each
result is checked (node conditions, exact clearance, KinematicTree collisions).
Results go to DIR/results.jsonl (one line per run); --plot writes
DIR/fragility_<collisionCheck>.png (fragility_search.png and fragility_tree.png before
2026-12-23).
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

import argparse
import json
import time
import traceback
import warnings

import numpy as np

OUT = os.path.join('save', 'fragility')
TREES = {'seed5_6joints': (5, 6, 0.3), 'seed3_7joints': (3, 7, 0.7), 'seed11_6joints': (11, 6, 0.5),
         'seed100_7joints': (100, 7, 0.7)}
MARGINS = [0.0, 1e-4, 5e-4, 1e-3, 2e-3]
PERTURBATIONS = 4
NOISE = 1e-3
CHECK = 'adaptive'    # optimizeTreeLength's collisionCheck (--collision-check)

from dubinsGradientDescent import DEFAULT_MARGIN_RADII as PERTURBED_MARGIN   # the perturbed starts' margin


def collisionCheckOf(record):
    """A record's collisionCheck (records from before 2026-12-23 note start)."""
    if 'collisionCheck' in record:
        return record['collisionCheck']
    return 'adaptive' if record.get('start', 'tree') == 'search' else 'always'


def jobs():
    for label in TREES:
        for margin in MARGINS:
            yield dict(label=label, margin=margin, perturbation=None, collisionCheck=CHECK)
        for k in range(PERTURBATIONS):
            yield dict(label=label, margin=PERTURBED_MARGIN, perturbation=k, collisionCheck=CHECK)


def runJob(job):
    from benchmarkCollisionAvoidance import measure
    from dubinsGradientDescent import optimizeTreeLength, toPathTree
    from dubins_gd.path_optimizer import TreeModel
    from test_dubinsGradientDescent import randomTree
    from test_tubeClearance import randomConfigurations
    warnings.simplefilter('ignore')
    seed, n, branching = TREES[job['label']]
    record = dict(job)
    try:
        tree = randomTree(seed, n, branching)
        configurations = randomConfigurations(tree, 3, seed=7)
        kwargs = {}
        if job['perturbation'] is not None:
            model = TreeModel(toPathTree(tree).copy().resolve_targets())
            rng = np.random.default_rng(1000 + job['perturbation'])
            kwargs['q_initial'] = model.get_q() + NOISE * rng.standard_normal(model.n_total)
        start = time.time()
        result, run = optimizeTreeLength(tree, collisionCheck=job['collisionCheck'], configurations=configurations,
                                         margin=job['margin'] * tree.r, **kwargs)
        record.update(measure(result, run, configurations,
                              time.time() - start - run.recordingSeconds - run.verifySeconds))
    except Exception:
        record['error'] = traceback.format_exc()
    return record


def run(args):
    import multiprocessing
    os.makedirs(args.out, exist_ok=True)
    path = os.path.join(args.out, 'results.jsonl')
    done = set()
    if os.path.exists(path):
        with open(path) as f:
            done = {(r['label'], r['margin'], r['perturbation'], collisionCheckOf(r))
                    for r in map(json.loads, f) if 'error' not in r}
    todo = [j for j in jobs() if (j['label'], j['margin'], j['perturbation'], j['collisionCheck']) not in done]
    print(f"{len(todo)} runs", flush=True)
    with multiprocessing.get_context('fork').Pool(args.workers) as pool:
        for record in pool.imap_unordered(runJob, todo):
            with open(path, 'a') as f:
                f.write(json.dumps(record) + '\n')
            print(record['label'], record['margin'], record['perturbation'],
                  'ERROR' if 'error' in record else f"{record['links']:.3f}", flush=True)


def plot(args):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    with open(os.path.join(args.out, 'results.jsonl')) as f:
        records = [json.loads(line) for line in f if line.strip()]
    records = [r for r in records if 'error' not in r and collisionCheckOf(r) == CHECK]
    labels = list(TREES)
    fig, ax = plt.subplots(figsize=(9, 5))
    for i, label in enumerate(labels):
        mine = [r for r in records if r['label'] == label]
        for r in mine:
            valid = r['converged'] and sum(r['collisions']) == 0 and r['condition'] < 1e-4
            if r['perturbation'] is None:
                x = i - 0.25 + 0.5 * MARGINS.index(r['margin']) / (len(MARGINS) - 1)
                ax.scatter(x, r['links'], color=plt.cm.viridis(MARGINS.index(r['margin']) / (len(MARGINS) - 1)),
                           marker='o' if valid else 'x', s=40)
            else:
                ax.scatter(i + 0.35, r['links'], color='C3', marker='^' if valid else 'x', s=40)
    for m, margin in enumerate(MARGINS):
        ax.scatter([], [], color=plt.cm.viridis(m / (len(MARGINS) - 1)), label=f"margin {margin:g} r")
    ax.scatter([], [], color='C3', marker='^', label=f"perturbed start (noise {NOISE:g}), margin {PERTURBED_MARGIN:g} r")
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels)
    ax.set_ylabel('link length (collision-free)')
    ax.set_title(f"Sensitivity to the margin and the start (collisionCheck={CHECK!r}; x: invalid)")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(args.out, f'fragility_{CHECK}.png'), dpi=120)
    for label in labels:
        lengths = sorted(r['links'] for r in records if r['label'] == label)
        print(label, ' '.join(f"{L:.2f}" for L in lengths))
    print(f"Wrote {args.out}/fragility_{CHECK}.png")


def main():
    global CHECK
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--workers', type=int, default=12)
    parser.add_argument('--out', default=OUT)
    parser.add_argument('--plot', action='store_true')
    parser.add_argument('--collision-check', default=CHECK,
                        help="optimizeTreeLength's collisionCheck (default 'adaptive'; an int for every N)")
    args = parser.parse_args()
    CHECK = int(args.collision_check) if args.collision_check.isdigit() else args.collision_check
    plot(args) if args.plot else run(args)


if __name__ == '__main__':
    main()
