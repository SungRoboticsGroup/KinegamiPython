"""Ways to make collisionCheck='adaptive' faster, on a fixed set of trees and chains.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python adaptiveSpeedStudy.py \\
        [--variants base tol ...] [--suite valid|wider|colliding] [--cases seed206 ...] [--workers 10] [--out DIR]
    ... adaptiveSpeedStudy.py --plot [--suite ...] [--out DIR]

Variants (all optimizeTreeLength(collisionCheck='adaptive'), VARIANTS below):
  base        the defaults of the time (projected gradient 3e-3; every pair within 2r)
  tol         avoidStopping with projected gradient 1e-2
  cut1, cut05 cutoff 1r and 0.5r (pairs beyond it are not reported)
  risky       riskyOnly: only pairs whose bounding boxes meet are measured (cutoff 2r)
  riskyCut05  risky, and of those only the pairs within 0.5r reported
  *Tol        that variant with tol's stopping rules
  free, kept  the defaults since 2026-12-24 (cutoff 0.5r, gradient 5e-3) without
              and with keepValid; alwaysFree, alwaysKept: from the tree itself
  pin:X       pinStudy.optimizePinned, its last stage with X's options
Trees and configurations are the 2026-12-23 benchmark's (current + 3 random).
The suites: 'valid' (starts without collisions; conclusions rest on it),
'wider' (31 more valid starts) and 'colliding', which is never pooled with
the others.  Or a category of testCases.py: gimbalChain, randomChain, wafrNeutral,
wafrTree, randomTree, invalid.  (Seeds' trees changed on 2026-12-25 with the fix of
the WAFR construction; gimbal chains did not.)

Cases and variants run in one shuffled order, one process per run, so that all
see the same load.  Each result is checked on the rebuilt tree
(benchmarkCollisionAvoidance.measure).  A run stops after LIMIT seconds and is
kept as 'timeout' with its last recorded length.  Also recorded, during the
collision-avoiding stage: outer steps, those halved, the worst overlap at a
recorded state, evaluations and their time, pairs measured per evaluation, and
the pairs newly measured (finite now, not in the evaluation before) that
already overlapped, by more and by less than max_inequality_violation, apart
for the first evaluation after an outer step ('trial') and the others.

DIR/results.jsonl gets one line per run (finished runs are skipped on a rerun);
DIR/runs/ the run records, DIR/trees/ the results for viewConfigurations.py.
--plot: DIR/speed_<suite>.png and a table per suite."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')
import argparse, json, shutil, signal, time, traceback, warnings
import multiprocessing
import numpy as np

OUT = 'save/overnight/2026-12-24/speed'
LIMIT = 3600
SUITES = dict(
    valid=[(259, 4), (253, 5), (226, 6), (206, 7), (227, 7), (214, 8), (284, 8), (201, 9), (278, 9), (209, 10),
           (335, 4), (336, 5), (322, 6), (328, 7), (304, 8)],
    colliding=[(204, 5), (283, 7), (249, 8), (257, 9), (292, 9)],
    # more of the benchmark's valid starts, drawn at random: 3 trees and 2 chains per joint count
    wider=[(252, 4), (294, 4), (203, 4), (239, 5), (281, 5), (274, 5), (254, 6), (240, 6), (261, 6), (234, 7), (255, 7),
           (220, 7), (256, 8), (207, 8), (228, 8), (222, 9), (208, 9), (250, 9), (251, 10), (244, 10), (258, 10),
           (300, 4), (325, 4), (301, 5), (326, 5), (312, 6), (317, 6), (323, 7), (303, 7), (319, 8), (324, 8)])
# runs NewGD's inner loop stalled in (all start valid)
SUITES['stalled'] = [(301, 5), (326, 5), (337, 6), (328, 7), (304, 8), (251, 10)]
SUITES['stalledAlways'] = [(310, 4), (301, 5), (321, 5), (327, 6), (337, 6), (328, 7)]
CHAIN_SEEDS = set(range(300, 340)) | set(range(500, 520))   # chains; every other seed is a tree


def isChain(seed):
    return seed in CHAIN_SEEDS


def case(seed):
    """(seed, joints), as benchmarkCollisionAvoidance.spec counts them for --joints 4 10 / chains 4 8."""
    return seed, 4 + seed % (5 if isChain(seed) else 7)


# The whole 2026-12-23 benchmark, by whether the start collides (its starts.json; 202, 215
# and 265 did not finish then), and seeds first used on 2026-12-25 (the valid starts from 400 on)
COLLIDING = [202, 204, 221, 223, 224, 230, 237, 241, 242, 243, 249, 257, 263, 264, 265, 267, 269, 272, 277, 279, 283, 286,
             290, 292, 297, 298, 299]
FRESH_TREES = [400, 401, 402, 403, 404, 405, 407, 408, 409, 410, 412, 413, 414, 415, 416, 417, 419, 420, 421, 422, 424, 425, 426, 427, 428, 429, 430, 431, 432, 433, 434, 435, 436, 437, 438, 439, 440, 441, 442, 443]
SUITES['allTrees'] = [case(s) for s in range(200, 300) if s not in COLLIDING]
SUITES['allChains'] = [case(s) for s in range(300, 340)]
SUITES['allColliding'] = [case(s) for s in COLLIDING]
SUITES['freshTrees'] = [case(s) for s in FRESH_TREES]
SUITES['freshChains'] = [case(s) for s in range(500, 520)]


CATEGORIES = ('gimbalChain', 'randomChain', 'wafrNeutral', 'wafrTree', 'randomTree', 'invalid')


def suite(name):
    """The suite's cases: (seed, joints), or a name of testCases.py."""
    if name in CATEGORIES:
        import testCases
        return [e['name'] for e in testCases.manifest()[name] if e['length'] is not None]
    return SUITES[name]


def makeCase(c):
    """(tree, configurations, q_initial) of a suite's case."""
    if isinstance(c, str):
        import testCases
        case = testCases.load(c)
        return case.tree, case.configurations, case.q_initial
    from benchmarkCollisionAvoidance import makeTree
    chain = isChain(c[0])               # (its joint ranges, which seeds and branching depend on)
    return *makeTree(c[0], (4, 8) if chain else (4, 10), chain), None


def variants():
    from dubins_gd.stopping import Patience, ProjectedGradient
    tol = dict(avoidStopping=(Patience(rtol=1e-6), ProjectedGradient(1e-2)))
    # r = 1; the defaults when the study ran: cutoff 2r, projected gradient 3e-3
    pairs = dict(base=dict(cutoff=2.0), cut1=dict(cutoff=1.0), cut05=dict(cutoff=0.5),
                 risky=dict(riskyOnly=True, cutoff=2.0),
                 riskyCut05=dict(riskyOnly=True, cutoff=0.5))
    was = dict(avoidStopping=(Patience(rtol=1e-6), ProjectedGradient(3e-3)))
    study = {**{k: {**v, **was} for k, v in pairs.items()}, **{'tol' if k == 'base' else k + 'Tol': {**v, **tol} for k, v in pairs.items()}}
    one = dict(allSpots=False)          # one contact spot per pair, as before 2026-12-24
    return {**{k: dict(keepValid=False, **one, **v) for k, v in study.items()},
            'free': dict(keepValid=False, **one), 'kept': dict(keepValid=True, **one),
            'alwaysFree': dict(keepValid=False, collisionCheck='always', **one),
            'alwaysKept': dict(keepValid=True, collisionCheck='always', **one),
            'spots': dict(keepValid=True, allSpots=True),
            'spotsTol3': dict(keepValid=True, allSpots=True, **was),    # the gradient tolerance before 2026-12-24
            'stagedSpots': dict(keepValid=True, allSpots=True, collisionCheck='staged'),
            'alwaysSpots': dict(keepValid=True, allSpots=True, collisionCheck='always')}


NAMES = ['base', 'tol', 'cut1', 'cut05', 'risky', 'riskyCut05', 'cut1Tol', 'cut05Tol', 'riskyTol', 'riskyCut05Tol']
NAMES += ['pin:' + v for v in NAMES]
KEEP = ['free', 'kept', 'alwaysFree', 'alwaysKept', 'spots', 'spotsTol3', 'stagedSpots', 'alwaysSpots']


def labelOf(c):
    if isinstance(c, str):
        return c
    seed, joints = c
    return f"{'chain' if isChain(seed) else 'seed'}{seed}_{joints}joints"


class Timeout(BaseException):       # (an Exception would be taken for a failure and rescued by keepValid)
    pass


class Watch:
    """Counts what the collision-avoiding stage's evaluations measure, by
    wrapping TreeClearance.evaluate and StoppingMonitor.check in this process."""

    def __init__(self, violation):
        from dubins_gd import path_optimizer
        from tubeClearance import TreeClearance
        self.violation = violation
        self.reset()
        evaluate, check, runModel = TreeClearance.evaluate, path_optimizer.StoppingMonitor.check, path_optimizer._run_model
        watch = self

        def evaluated(clearance, *a, **k):
            began = time.perf_counter()
            result = evaluate(clearance, *a, **k)
            if watch.active:
                watch.seconds += time.perf_counter() - began
                watch.saw(result.clearance)
            return result

        def checked(monitor, state):
            stop = check(monitor, state)
            watch.trial = True              # the next evaluation is the outer step's
            return stop

        def run(model, **k):
            watch.active = k.get('inequality') is not None
            if watch.active:
                watch.reset()
                watch.active = True
            try:
                return runModel(model, **k)
            finally:
                watch.active = False
        TreeClearance.evaluate, path_optimizer.StoppingMonitor.check, path_optimizer._run_model = evaluated, checked, run

    def reset(self):
        self.active = self.trial = False
        self.before = None
        self.evaluations, self.seconds, self.measured, self.total, self.entered = 0, 0., 0, 0, 0
        self.newOverlaps = dict(trialDeep=0, trialShallow=0, otherDeep=0, otherShallow=0)
        self.trialsDeep, self.deepest = 0, 0.

    def saw(self, d):
        now = np.isfinite(d)
        self.evaluations += 1
        self.measured += int(now.sum())
        self.total = d.size
        if self.before is not None:
            new = d[now & ~self.before]
            self.entered += len(new)
            if len(new):
                deep = int((new < -self.violation).sum())
                where = 'trial' if self.trial else 'other'
                self.newOverlaps[where + 'Deep'] += deep
                self.newOverlaps[where + 'Shallow'] += int(((new < -1e-4) & (new >= -self.violation)).sum())
                self.trialsDeep += bool(deep) and self.trial
                self.deepest = min(self.deepest, float(new.min()))
        self.before = now
        self.trial = False

    def record(self):
        return dict(evaluations=self.evaluations, evaluateSeconds=self.seconds, entered=self.entered,
                    measuredShare=self.measured / max(1, self.evaluations * self.total), pairs=self.total,
                    newOverlaps=self.newOverlaps, trialsWithDeepNew=self.trialsDeep, deepestNew=self.deepest)


def runCase(job):
    c, variant, suite, out, limit = job
    warnings.simplefilter('ignore')
    from benchmarkCollisionAvoidance import measure
    from dubinsGradientDescent import DEFAULT_MAX_VIOLATION_RADII, optimizeTreeLength
    from dubins_gd import recording
    label = labelOf(c)
    seed, joints = (None, int(label.split('_')[1][:-6])) if isinstance(c, str) else c
    folder = os.path.join(out, 'runs', f"{label}_{variant.replace(':', '_')}")
    record = dict(seed=seed, label=label, joints=joints, kind='chain' if 'chain' in label.lower() else 'tree', suite=suite,
                  variant=variant, record=folder)
    watch = Watch(DEFAULT_MAX_VIOLATION_RADII)

    def expired(*_):
        raise Timeout
    signal.signal(signal.SIGALRM, expired)
    try:
        tree, configurations, q = makeCase(c)
        if os.path.isdir(folder):           # a run of this study cut off: resuming it would mistime it
            shutil.rmtree(folder)
        signal.alarm(limit)
        began, cpu = time.time(), time.process_time()
        if variant.startswith('pin:'):
            from pinStudy import optimizePinned
            result, run, info = optimizePinned(tree, configurations, folder, variants()[variant[4:]])
            signal.alarm(0)
            seconds = info.pop('seconds')
            record.update(info, cpuSeconds=time.process_time() - cpu)
        else:
            result, run = optimizeTreeLength(tree, configurations=configurations, record=folder,
                                             **({} if q is None else dict(q_initial=q)), **variants()[variant])
            signal.alarm(0)
            seconds = time.time() - began - run.recordingSeconds - run.verifySeconds
            record.update(cpuSeconds=run.cpu_seconds, rejected=run.result.n_rejected, fallback=run.fallback,
                          fallbackSeconds=run.fallbackSeconds)
            if getattr(run, "search", None) is not None:
                record.update(lengthSteps=len(run.search.lengthRun.result.q_history), searchIndex=run.search.index)
        r = run.result
        alphas = np.array(r.alpha_history)
        g = np.array(r.inequality_min_history)
        record.update(measure(result, run, configurations, seconds), strategy=run.strategy,
                      steps=len(alphas) + 1,
                      halvedSteps=int((alphas < alphas.max()).sum()) if len(alphas) else 0,
                      wastedHalvings=int(np.round(np.log2(alphas.max() / alphas)).sum()) if len(alphas) else 0,
                      worstOverlap=float(np.nanmin(g)) if len(g) else None, **watch.record())
        trees = os.path.join(out, 'trees')
        os.makedirs(trees, exist_ok=True)
        with open(os.path.join(trees, f'{label}_configs.json'), 'w') as f:
            json.dump([list(map(float, c)) for c in configurations], f)
        result.save(os.path.join(trees, f"{label}_{variant.replace(':', '_')}.tree"), saveDir=False)
    except Timeout:
        record['timeout'] = limit
        for stage in ('adaptive', 'always', 'twoStage'):
            steps = os.path.join(folder, stage, 'steps.rec')
            if os.path.exists(steps):
                h = recording.histories(steps)
                record.update(links=float(h['path_length_history'][-1]), steps=len(h['path_length_history']),
                              strategy=stage, gradient=float(h['grad_norm_history'][-1]))
    except Exception:
        signal.alarm(0)
        record['error'] = traceback.format_exc()
    return record


def load(out):
    path = os.path.join(out, 'results.jsonl')
    return [json.loads(l) for l in open(path) if l.strip()] if os.path.exists(path) else []


def run(args):
    os.makedirs(args.out, exist_ok=True)
    done = {(r['label'], r['variant']) for r in load(args.out) if 'error' not in r}
    jobs = [(c, v, args.suite, args.out, args.limit) for c in suite(args.suite) for v in args.variants
            if (labelOf(c), v) not in done and (not args.cases or labelOf(c).split('_')[0] in args.cases)]
    jobs = [jobs[i] for i in np.random.default_rng(0).permutation(len(jobs))]
    print(f'{len(jobs)} runs, {args.workers} workers', flush=True)
    with multiprocessing.get_context('fork').Pool(args.workers, maxtasksperchild=1) as pool:
        for r in pool.imap_unordered(runCase, jobs):
            with open(os.path.join(args.out, 'results.jsonl'), 'a') as f:
                f.write(json.dumps(r) + '\n')
            print(r['label'], r['variant'], 'ERROR ' + r['error'][-300:] if 'error' in r else
                  f"timeout at {r.get('links')}" if 'timeout' in r else
                  f"{r['links']:.4f} {r['steps']} steps {r['seconds']:.0f} s {r['message'][:60]}", flush=True)


def valid(r):
    return ('error' not in r and 'timeout' not in r and r['converged'] and sum(r['collisions']) == 0
            and r['condition'] < 1e-4 and r['minFlatClearance'] > -6e-4)


def report(args):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    R = {(r['label'], r['variant']): r for r in load(args.out) if r['suite'] == args.suite and 'error' not in r}
    labels = [l for l in (labelOf(c) for c in suite(args.suite)) if (l, args.baseline) in R]
    names = [v for v in args.variants if any((l, v) in R for l in labels)]
    print(f'# {args.suite} suite; ratios to {args.baseline}')
    for kind in ('tree', 'chain'):
        group = [l for l in labels if ('chain' in l.lower()) == (kind == 'chain')]
        if not group:
            continue
        print(f"\n{kind}s ({len(group)})\n"
              '| variant | valid | time, total | time, median | steps, total | s/step, median | longer >0.1% / >1% | shorter >0.1% / >1% '
              '| halved steps | worst overlap | measured | new pairs overlapping (trial >0.01r, <0.01r) of entered |\n|' + '---|' * 12)
        for v in names:
            P = [(R[l, args.baseline], R[l, v]) for l in group if (l, v) in R]
            ok = [(a, b) for a, b in P if 'timeout' not in a and 'timeout' not in b]
            if not ok:
                continue
            col = lambda f: np.array([f(b) / f(a) for a, b in ok])
            total = lambda f: sum(f(b) for _, b in ok) / sum(f(a) for a, _ in ok)
            sec, steps, length = (lambda r: r['seconds']), (lambda r: r['steps']), (lambda r: r['links'])
            d = col(length) - 1
            print(f"| {v} | {sum(valid(b) for _, b in P)}/{len(P)} | {total(sec):.2f} | {np.median(col(sec)):.2f} | {total(steps):.2f} | "
                  f"{np.median(col(lambda r: r['seconds'] / r['steps'])):.2f} | {(d > 1e-3).sum()} / {(d > 1e-2).sum()} | {(d < -1e-3).sum()} / {(d < -1e-2).sum()} | "
                  f"{sum(b['halvedSteps'] for _, b in ok)} | {min(b['worstOverlap'] or 0 for _, b in ok):.3f} | "
                  f"{np.median([b['measuredShare'] for _, b in ok]):.1%} | {sum(b['newOverlaps']['trialDeep'] for _, b in ok)}, "
                  f"{sum(b['newOverlaps']['trialShallow'] for _, b in ok)} of {sum(b['entered'] for _, b in ok)} |")
    print('\nper case: length change, time ratio, steps (* invalid, T timeout)')
    print('| case | ' + ' | '.join(names) + ' |\n|' + '---|' * (len(names) + 1))
    for l in labels:
        a, cells = R[l, args.baseline], []
        for v in names:
            b = R.get((l, v))
            cells.append('' if b is None else f"T {b.get('links', np.nan):.2f}" if 'timeout' in b else
                         f"{b['links']:.3f} ({b['seconds']:.0f} s, {b['steps']})" + ('' if valid(b) else ' *') if v == args.baseline or 'timeout' in a else
                         f"{b['links'] / a['links'] - 1:+.2%}, {b['seconds'] / a['seconds']:.2f}x, {b['steps']}" + ('' if valid(b) else ' *'))
        print(f'| {l} | ' + ' | '.join(cells) + ' |')

    fig, axes = plt.subplots(3, 1, figsize=(max(9, .8 * len(labels)), 10), sharex=True)
    for i, v in enumerate(names):
        for ax, f, name in ((axes[0], lambda a, b: b['seconds'] / a['seconds'], 'time'), (axes[1], lambda a, b: b['steps'] / a['steps'], 'steps'),
                            (axes[2], lambda a, b: 100 * (b['links'] / a['links'] - 1), 'length change (%)')):
            for good, marker in ((True, 'o'), (False, 'x')):
                pts = [(x + (i - (len(names) - 1) / 2) * .8 / len(names), f(R[l, args.baseline], R[l, v])) for x, l in enumerate(labels)
                       if (l, v) in R and valid(R[l, v]) == good and 'timeout' not in R[l, v] and 'timeout' not in R[l, args.baseline]]
                if pts:
                    ax.plot(*zip(*pts), marker, color=f'C{i}', ms=5, label=v if good else None)
            ax.set_ylabel(name + ('' if '%' in name else f' / {args.baseline}'))
    for ax in axes:
        for x in range(1, len(labels)):
            ax.axvline(x - .5, color='0.9', lw=.8)
    axes[0].axhline(1, color='0.6', ls=':'), axes[1].axhline(1, color='0.6', ls=':')
    axes[2].set_yscale('symlog', linthresh=.1)
    axes[2].axhline(0, color='0.6', ls=':')
    axes[0].legend(fontsize=8, ncol=4)
    axes[2].set_xticks(range(len(labels)), labels, rotation=60, fontsize=8, ha='right')
    axes[0].set_title(f"'adaptive' variants, {args.suite} suite (x: invalid or not converged)")
    fig.tight_layout()
    path = os.path.join(args.out, f'speed_{args.suite}.png')
    fig.savefig(path, dpi=130)
    print(f'\nWrote {path}')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--variants', nargs='+', default=NAMES, choices=NAMES + KEEP)
    p.add_argument('--suite', choices=[*SUITES, *CATEGORIES], default='valid')
    p.add_argument('--cases', nargs='+', help='only these (seed206 chain335 ...)')
    p.add_argument('--baseline', default='base')
    p.add_argument('--workers', type=int, default=10)
    p.add_argument('--limit', type=int, default=LIMIT, help='seconds per run')
    p.add_argument('--out', default=OUT)
    p.add_argument('--plot', action='store_true')
    args = p.parse_args()
    report(args) if args.plot else run(args)
