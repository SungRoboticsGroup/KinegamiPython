"""
Benchmark of collision-avoiding link-length optimization on many random trees.

Usage:
    python benchmarkCollisionAvoidance.py [--trees 25] [--first-seed 100] [--workers 8] [--out DIR]
    python benchmarkCollisionAvoidance.py --plot [--out DIR]
    python benchmarkCollisionAvoidance.py --round-ends --out save/benchmarkRound
    python benchmarkCollisionAvoidance.py --max-violation 0.01 --out save/benchmark_maxviol
    python benchmarkCollisionAvoidance.py --joints 4 10 --first-seed 200 --trees 100 --out DIR
    python benchmarkCollisionAvoidance.py --chains --joints 4 8 --first-seed 300 --trees 40 --out DIR
    python benchmarkCollisionAvoidance.py --starts colliding --joints 4 10 --first-seed 200 --trees 100 --out DIR

For each tree (test_dubinsGradientDescent.randomTree with seed s, 4-8 joints and a
branching probability chosen from the seed; with --joints LO HI, LO + s % (HI - LO + 1)
joints, so the counts are balanced across seeds, and the branching probability still
from the seed; with --chains, test_dubinsGradientDescent.randomChain, a serial chain
built by the gimbal algorithm, LO..HI then counting real joints, the waypoints the
gimbals add not included) and its configurations (current + 3 random,
seed 7), it runs, each checked on the tree rebuilt as a KinematicTree:

    never        optimizeTreeLength(tree, collisionCheck='never')   (length only)
    twoStage     never, then optimizeTreeLength(result, collisionCheck='always')
    always       optimizeTreeLength(tree, collisionCheck='always')
    adaptive     optimizeTreeLength(tree) (collisionCheck='adaptive', the default): the
                 length-only descent up to its first collision (where the run stops),
                 then the collision-avoiding run from there
    staged       collisionCheck='staged': twoStage if it converges, otherwise adaptive
                 (derived from those two runs: 'staged' searches its whole length-only
                 run afterwards, which finds the same state; its time is twoStage's plus
                 adaptive's less adaptive's shortened length-only run)

(Before 2026-12-23 the variants were lengthOnly, twoStage, direct, periodic and auto;
--plot reads results.jsonl files with those names.)

Two suites, never mixed in a report: 'valid' starts (the tree as given has no
KinematicTree collision in any of its configurations; the case of interest) and
'colliding' starts (it has one in at least one configuration, so avoiding collisions
first means repairing the start).  --starts chooses which of the seeds to run ('valid' by
default, 'colliding' or 'all'); --trees counts seeds before that choice.  Each suite is
plotted and summarized on its own, in DIR/valid/ and DIR/colliding/.

Checks per result: total link length; time (wall, single-threaded BLAS, leaving out
recording and the final KinematicTree check, run.recordingSeconds and run.verifySeconds;
before 2026-12-23 times included the final check, about 0.2-0.4 s per configuration
per call); converged and
the stop message; node condition error on the returned PathTree; the smallest exact
clearance over every pair KinematicTree checks in every configuration
(test_tubeClearance.referenceClearances); KinematicTree.detectCollisions per configuration.

--true-distance: they measure by the true distance between flat-ended parts
(optimizeTreeLength(trueDistance=True)); minTrueClearance is the smallest of those.
--round-ends: the collision-avoiding variants treat tubes as round-ended
(optimizeTreeLength(flatEnds=False)).  minFlatClearance is the smallest exact flat-ended
clearance (KinematicTree's measure), minClearance the round-ended one, which can be
negative where only round caps overlap: judge validity by the former and the collision
counts.  (Flat ends are the default since 2026-12-22; before, --flat-ends chose them.)

Trees run in parallel worker processes, those with the fewest joints first; each
finished tree is appended to
DIR/results.jsonl (so an interrupted run keeps what it finished; rerunning skips trees
already there).  Each optimizeTreeLength call's run record (runRecord.py) goes to
DIR/runs/ (or $KINEGAMI_RUN_DIR); results.jsonl gives each variant's record directory.  Trees and configurations are saved to DIR/trees/ for
viewConfigurations.py / inspectOverlaps.py.  --plot writes, in each suite's folder,
lengths.png, times.png, timeVsJoints.png (time per variant against the number of real
joints) and summary.md (validity, lengths and times per variant, then per joint
count) from results.jsonl.  DIR/starts.json holds each seed's collisions per
configuration at the start (startCollisions), computed when missing.  Each record has kind ('tree' or 'chain'), joints (real
joints) and treeJoints (all joints of the KinematicTree, waypoints included).
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

import argparse
import copy
import json
import time
import traceback
import warnings

import numpy as np

OUT = os.path.join('save', 'overnight', 'benchmark')
VARIANTS = ['never', 'twoStage', 'always', 'adaptive', 'staged']
LEGACY = dict(lengthOnly='never', direct='always', periodic='adaptive', auto='staged')   # names before 2026-12-23
BRANCHING = [0.0, 0.3, 0.5, 0.7]


def treeSpec(seed):
    """(joints, branching) of the tree with this seed: 4-8 joints and a
    branching probability, both from the seed."""
    rng = np.random.default_rng(seed)
    return int(rng.integers(4, 9)), float(rng.choice(BRANCHING))


def spec(seed, joints=None, chains=False):
    """(kind, real joints, branching) for this seed.  joints=None: treeSpec's
    (the benchmarks before 2026-12-23).  joints=(LO, HI): LO + seed % (HI - LO + 1)
    joints, the branching probability drawn from the seed as treeSpec does (None
    for chains)."""
    if joints is None and not chains:
        return ('tree',) + treeSpec(seed)
    lo, hi = joints if joints is not None else (4, 8)
    n = lo + seed % (hi - lo + 1)
    if chains:
        return 'chain', n, None
    rng = np.random.default_rng(seed)
    rng.integers(4, 9)                       # as treeSpec draws it
    return 'tree', n, float(rng.choice(BRANCHING))


def makeTree(seed, joints=None, chains=False):
    """(tree, configurations) of this seed: current + 3 random configurations."""
    from test_dubinsGradientDescent import randomChain, randomTree
    from test_tubeClearance import randomConfigurations
    _, n, branching = spec(seed, joints, chains)
    tree = randomChain(seed, n) if chains else randomTree(seed, n, branching)
    return tree, randomConfigurations(tree, 3, seed=7)


def startCollisions(tree, configurations):
    """KinematicTree.detectCollisions of the tree as given, per configuration."""
    counts = []
    for configuration in configurations:
        moved = copy.deepcopy(tree)
        moved.setConfiguration(list(configuration))
        counts.append(int(moved.detectCollisions()))
    return counts


def _startOf(job):
    warnings.simplefilter('ignore')
    return job[0], startCollisions(*makeTree(*job))


def classifyStarts(out, jobs, workers):
    """{seed: collisions per configuration at the start} for jobs (seed,
    joints, chains), kept in out/starts.json."""
    import multiprocessing
    path = os.path.join(out, 'starts.json')
    known = {}
    if os.path.exists(path):
        with open(path) as f:
            known = {int(k): v for k, v in json.load(f).items()}
    missing = [j for j in jobs if j[0] not in known]
    if missing:
        with multiprocessing.get_context('fork').Pool(workers) as pool:
            known.update(pool.imap_unordered(_startOf, missing))
        with open(path, 'w') as f:
            json.dump({k: known[k] for k in sorted(known)}, f)
    return known


def suiteOf(collisions):
    return 'colliding' if sum(collisions) else 'valid'


def measure(result, run, configurations, seconds):
    from test_tubeClearance import referenceClearances, smallestFlatClearances, smallestTrueClearances
    from tubeClearance import buildTreeClearance
    r = run.result
    reference = referenceClearances(result, configurations, buildTreeClearance(result, configurations)[2])
    finite = reference[np.isfinite(reference)]
    collisions = getattr(run, 'collisions', None)
    if collisions is None:
        collisions = []
        for configuration in configurations:
            moved = copy.deepcopy(result)
            moved.setConfiguration(list(configuration))
            collisions.append(int(moved.detectCollisions()))
    g = (np.array(r.inequality_min_history) if len(r.inequality_min_history)
         else np.zeros(len(r.path_length_history)))
    feasible = int(np.sum((np.array(r.constraint_error_history) < 1e-4) & ~(g < -1e-4)))
    return dict(links=float(run.tree_after.edge_length()), total=float(result.totalLength()),
                seconds=float(seconds), converged=bool(r.converged), message=r.message,
                iterations=int(r.n_iter), condition=float(run.tree_after.condition_error_norm()),
                minClearance=float(finite.min()) if finite.size else None,
                minFlatClearance=float(smallestFlatClearances(result, configurations).min()) if finite.size else None,
                minTrueClearance=float(smallestTrueClearances(result, configurations).min()) if finite.size else None,
                collisions=[int(c) for c in collisions], feasibleStates=feasible,
                states=len(r.path_length_history), record=getattr(run, 'record', None),
                recordingSeconds=float(getattr(run, 'recordingSeconds', 0.0)))


def runTree(seed, out, flatEnds=True, maxViolation=None, trueDistance=False, joints=None, chains=False):
    from dubinsGradientDescent import optimizeTreeLength
    warnings.simplefilter('ignore')
    kind, n, branching = spec(seed, joints, chains)
    label = f"{'chain' if chains else 'seed'}{seed}_{n}joints"
    record = dict(seed=seed, label=label, kind=kind, joints=n, branching=branching, flatEnds=flatEnds,
                  trueDistance=trueDistance, maxViolation=maxViolation)
    try:
        tree, configurations = makeTree(seed, joints, chains)
        record['treeJoints'] = len(tree.Joints)
        trees = os.path.join(out, 'trees')
        os.makedirs(trees, exist_ok=True)
        with open(os.path.join(trees, f"{label}_configs.json"), 'w') as f:
            json.dump([list(map(float, c)) for c in configurations], f)
        record['initialLinks'] = float(sum(l.path.length for l in tree.Links[1:]))
        avoid = dict(configurations=configurations, flatEnds=flatEnds, trueDistance=trueDistance)
        if maxViolation is not None:
            avoid['max_inequality_violation'] = maxViolation * tree.r

        def save(name, result):
            result.save(os.path.join(trees, f"{label}_{name}.tree"), saveDir=False)

        def seconds(start, run):                    # recording and the final check left out
            return time.time() - start - run.recordingSeconds - run.verifySeconds

        start = time.time()
        short, run = optimizeTreeLength(tree, collisionCheck='never', verifyFinal=True, configurations=configurations)
        lengthSeconds = seconds(start, run)
        record['never'] = measure(short, run, configurations, lengthSeconds)
        save('never', short)

        start = time.time()
        result, run = optimizeTreeLength(short, collisionCheck='always', **avoid)
        record['twoStage'] = measure(result, run, configurations, lengthSeconds + seconds(start, run))
        save('twoStage', result)

        start = time.time()
        result, run = optimizeTreeLength(tree, collisionCheck='always', **avoid)
        record['always'] = measure(result, run, configurations, seconds(start, run))
        save('always', result)

        start = time.time()
        result, run = optimizeTreeLength(tree, collisionCheck='adaptive', **avoid)
        record['adaptive'] = measure(result, run, configurations, seconds(start, run))
        found = run.search
        record['adaptive'].update(searchIndex=found.index, searchStates=found.states,
                                  searchLength=None if found.index is None else float(found.length),
                                  searchEvaluations=found.evaluations, unguardedSteps=found.unguardedSteps,
                                  searchLengthSeconds=float(found.lengthRun.cpu_seconds),
                                  searchLengthStates=len(found.lengthRun.result.q_history))
        save('adaptive', result)

        # 'staged' = twoStage if it converged, else adaptive (the same search
        # result, found afterwards along twoStage's length-only run)
        two = record['twoStage']
        if two['converged']:
            record['staged'] = dict(two, strategy='twoStage')
        else:
            record['staged'] = dict(record['adaptive'], strategy='adaptive',
                                    seconds=two['seconds'] + record['adaptive']['seconds']
                                    - record['adaptive']['searchLengthSeconds'])
    except Exception:
        record['error'] = traceback.format_exc()
    return record


def run(args):
    import multiprocessing
    os.makedirs(args.out, exist_ok=True)
    os.environ.setdefault('KINEGAMI_RUN_DIR', os.path.join(args.out, 'runs'))   # run records (workers inherit it)
    path = os.path.join(args.out, 'results.jsonl')
    done = set()
    if os.path.exists(path):
        with open(path) as f:
            done = {json.loads(line)['seed'] for line in f if line.strip()}
    joints = tuple(args.joints) if args.joints else None
    seeds = [s for s in range(args.first_seed, args.first_seed + args.trees) if s not in done]
    if args.starts != 'all':
        starts = classifyStarts(args.out, [(s, joints, args.chains) for s in seeds], args.workers)
        seeds = [s for s in seeds if suiteOf(starts[s]) == args.starts]
    seeds.sort(key=lambda s: (spec(s, joints, args.chains)[1], s))       # smallest first
    print(f"{len(seeds)} trees to run (starts: {args.starts}; {len(done)} already in {path}), {args.workers} workers", flush=True)
    with multiprocessing.get_context('fork').Pool(args.workers) as pool:
        for record in pool.imap_unordered(_runTree, [(s, args.out, not args.round_ends, args.max_violation, args.true_distance, joints, args.chains)
                                             for s in seeds]):
            with open(path, 'a') as f:
                f.write(json.dumps(record) + '\n')
            status = 'ERROR' if 'error' in record else ' '.join(
                f"{v} {record[v]['links']:.2f}" for v in VARIANTS)
            print(f"{record['label']}: {status}", flush=True)


def _runTree(args):
    return runTree(*args)


def legacyNames(record):
    """A results.jsonl record with the variant names of before 2026-12-23
    (LEGACY) renamed."""
    record = {LEGACY.get(k, k): v for k, v in record.items()}
    if isinstance(record.get('staged'), dict) and record['staged'].get('strategy') == 'periodic':
        record['staged'] = dict(record['staged'], strategy='adaptive')
    return record


def plot(args):
    """Each suite's plots and summary, in its own folder."""
    with open(os.path.join(args.out, 'results.jsonl')) as f:
        records = [legacyNames(json.loads(line)) for line in f if line.strip()]
    # (joints=None regenerates treeSpec's trees: the records of before --joints)
    def job(r):
        chains = r.get('kind') == 'chain'
        return r['seed'], ((r['joints'], r['joints']) if chains or r['joints'] != treeSpec(r['seed'])[0] else None), chains
    starts = classifyStarts(args.out, [job(r) for r in records], args.workers)
    for suite in ('valid', 'colliding'):
        chosen = [r for r in records if suiteOf(starts[r['seed']]) == suite]
        if chosen:
            os.makedirs(os.path.join(args.out, suite), exist_ok=True)
            plotSuite(chosen, os.path.join(args.out, suite), suite)
        else:
            print(f"No {suite} starts")


def plotSuite(records, out, suite):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    errors = [r for r in records if 'error' in r]
    records = sorted((r for r in records if 'error' not in r), key=lambda r: (r['joints'], r['seed']))
    avoiding = ['twoStage', 'always', 'adaptive', 'staged']
    colors = dict(never='0.5', twoStage='C0', always='C1', adaptive='C2', staged='C3')

    def valid(m):
        return m['converged'] and sum(m['collisions']) == 0 and m['condition'] < 1e-4

    # lengths relative to length-only
    fig, ax = plt.subplots(figsize=(max(8, 0.45 * len(records)), 5))
    x = np.arange(len(records))
    for i, v in enumerate(avoiding):
        rel = np.array([r[v]['links'] / r['never']['links'] for r in records])
        ok = np.array([valid(r[v]) for r in records])
        dx = (i - 1.5) * 0.18
        ax.scatter(x[ok] + dx, rel[ok], color=colors[v], label=v, s=25)
        ax.scatter(x[~ok] + dx, rel[~ok], color=colors[v], marker='x', s=40)
    ax.axhline(1, color='0.5', linestyle=':')
    ax.set_yscale('log')
    ax.set_xticks(x)
    ax.set_xticklabels([r['label'] for r in records], rotation=70, fontsize=7)
    ax.set_ylabel('link length / length-only link length')
    ax.set_title(f'{suite.capitalize()} starts: collision-avoiding link length relative to length-only (x: invalid or gave up)')
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'lengths.png'), dpi=120)

    fig, ax = plt.subplots(figsize=(max(8, 0.45 * len(records)), 5))
    for i, v in enumerate(['never'] + avoiding):
        ax.scatter(x + (i - 2) * 0.15, [r[v]['seconds'] for r in records], color=colors[v], label=v, s=20)
    ax.set_yscale('log')
    ax.set_xticks(x)
    ax.set_xticklabels([r['label'] for r in records], rotation=70, fontsize=7)
    ax.set_ylabel('wall time (s)')
    ax.set_title(f'Time per variant ({suite} starts)')
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'times.png'), dpi=120)

    # time against the number of real joints: every result, and the median per count
    counts = sorted({r['joints'] for r in records})
    fig, ax = plt.subplots(figsize=(8, 5))
    for i, v in enumerate(['never'] + avoiding):
        jitter = (i - 2) * 0.08
        ax.scatter([r['joints'] + jitter for r in records], [r[v]['seconds'] for r in records],
                   color=colors[v], s=10, alpha=0.4)
        ax.plot(counts, [np.median([r[v]['seconds'] for r in records if r['joints'] == n]) for n in counts],
                color=colors[v], marker='o', label=f"{v} (median)")
    ax.set_yscale('log')
    ax.set_xticks(counts)
    kinds = sorted({r.get('kind', 'tree') for r in records})
    ax.set_xlabel('real joints')
    ax.set_ylabel('wall time (s)')
    ax.set_title(f"Time against joints ({'/'.join(kinds)}s, {suite} starts, {len(records)})")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'timeVsJoints.png'), dpi=120)

    lines = [f"# Benchmark, {suite} starts ({len(records)} {'/'.join(kinds)}s, {len(errors)} errors)", "",
             "| variant | valid | median length / length-only | best on | median time (s) |",
             "|---|---|---|---|---|"]
    best = {v: 0 for v in avoiding if v != 'staged'}
    for r in records:
        candidates = {v: r[v]['links'] for v in best if valid(r[v])}
        if candidates:
            low = min(candidates.values())
            for v, L in candidates.items():
                if L <= low * (1 + 1e-4):
                    best[v] += 1
    for v in ['never'] + avoiding:
        ok = [r for r in records if valid(r[v])]
        rel = [r[v]['links'] / r['never']['links'] for r in ok]
        lines.append(f"| {v} | {len(ok)}/{len(records)} | {np.median(rel) if rel else float('nan'):.3f} | "
                     f"{best.get(v, '-')} | {np.median([r[v]['seconds'] for r in records]):.1f} |")
    lines += ["", "Valid: converged, 0 KinematicTree collisions in every configuration, node condition "
              "error < 1e-4 (length-only is never meant to avoid collisions).  'best on': trees where "
              "the variant's valid result is shortest (ties within 1e-4 count for each).", "",
              "## Per joint count", "",
              "Valid results and median time (s) per variant.", "",
              "| joints | n | " + " | ".join(['never'] + avoiding) + " |", "|---|---|" + "---|" * (1 + len(avoiding))]
    for n in counts:
        group = [r for r in records if r['joints'] == n]
        cells = [f"{sum(valid(r[v]) for r in group)} / {np.median([r[v]['seconds'] for r in group]):.1f}"
                 for v in ['never'] + avoiding]
        lines.append(f"| {n} | {len(group)} | " + " | ".join(cells) + " |")
    lines += ["", "## Per tree", "",
              "| tree | " + " | ".join(['never'] + avoiding) + " |", "|---|" + "---|" * (1 + len(avoiding))]
    for r in records:
        cells = []
        for v in ['never'] + avoiding:
            m = r[v]
            mark = '' if valid(m) else (' (collides)' if v == 'never' else ' ✗')
            cells.append(f"{m['links']:.2f}{mark}")
        lines.append(f"| {r['label']} | " + " | ".join(cells) + " |")
    for r in errors:
        lines += ["", f"Error in {r['label']}:", "```", r['error'], "```"]
    with open(os.path.join(out, 'summary.md'), 'w') as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines[:4 + len(avoiding) + 1]))
    print(f"Wrote {out}/lengths.png, times.png, timeVsJoints.png, summary.md")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--trees', type=int, default=25)
    parser.add_argument('--first-seed', type=int, default=100)
    parser.add_argument('--workers', type=int, default=8)
    parser.add_argument('--out', default=OUT)
    parser.add_argument('--plot', action='store_true')
    parser.add_argument('--starts', choices=('valid', 'colliding', 'all'), default='valid',
                        help="which seeds to run: those whose tree starts collision-free (default), those "
                             "that start with collisions, or all")
    parser.add_argument('--round-ends', action='store_true')
    parser.add_argument('--true-distance', action='store_true')
    parser.add_argument('--joints', type=int, nargs=2, metavar=('LO', 'HI'),
                        help="joint counts LO..HI, balanced across seeds (real joints with --chains)")
    parser.add_argument('--chains', action='store_true', help="gimbal chains instead of trees (default --joints 4 8)")
    parser.add_argument('--max-violation', type=float, default=None,
                        help="max_inequality_violation for the collision-avoiding runs, in r "
                             "(default: optimizeTreeLength's, 0.01)")
    args = parser.parse_args()
    plot(args) if args.plot else run(args)


if __name__ == '__main__':
    main()
