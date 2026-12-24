"""How much could checking pairs lazily save in TreeClearance.evaluate?

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python lazyPairStudy.py [--plot]

Replays recorded states of the benchmark's 'adaptive' runs (their
collision-avoiding stage): windows of consecutive outer states at 10, 50 and
90% of each run.  At each state a lazy evaluation would measure only the
(configuration, pair)s that are due: those whose clearance at their last
check, less the motion of both objects since (largest sample displacement,
summed over the states), is at most `near`.  Pairs beyond the 2r cutoff at
their last check count as 2r away.  Timed at some of the states, in random order:
  full    evaluate as the optimizer calls it (cutoff 2r)
  lazy    only the due pairs measured (cutoff 2r), for each `near`
  cutoff  every pair, with the cutoff lowered from 2r to `near`
  none    no pair measured: the fixed cost (samples, views, windows)
A pair is 'missed' if it was left out at a state and overlaps (< -1e-4) there
or at the next one.  Output: save/lazyPairs/ (results.json, lazyPairs.png)."""
import argparse, glob, json, os, time, warnings
from multiprocessing import Pool
import numpy as np

B = 'save/overnight/2026-12-23'
OUT = 'save/lazyPairs'
NEAR = (0.1, 0.5)                   # in r (r = 1 in the benchmark)
SPAN, TIMED = 40, 8


def study(job):
    warnings.simplefilter('ignore')
    import runRecord
    kind, label, folder, seed = job
    stage = runRecord.loadRun(folder).stages['adaptive']
    _, cl = stage.inequality()
    rng = np.random.default_rng(seed)
    C, P = len(cl.bodyTransforms), len(cl.pairs)
    A, Bk = np.array(cl.pairs).T
    original, mask = cl.windows, [None]

    def windows(model):
        lo, hi, dlo, dhi = (original(model) if original is not None else
                            (np.full((C, P), -np.inf), np.full((C, P), np.inf), None, None))
        if mask[0] is not None:
            lo, hi = np.where(mask[0], lo, np.inf), np.where(mask[0], hi, -np.inf)
        return lo, hi, dlo, dhi
    cl.windows = windows

    def run(q, cutoff=2.0, due=None):
        mask[0] = due
        t = time.perf_counter()
        r = cl.evaluate(q, cutoff=cutoff)
        t = time.perf_counter() - t
        mask[0] = None
        return r.clearance, t

    out = dict(kind=kind, label=label, C=C, P=P, times={}, due={n: [] for n in NEAR}, within=[],
               missed={n: 0 for n in NEAR}, wrong=0, step=[])
    n = len(stage)
    for at in (0.1, 0.5, 0.9):
        first = max(0, min(int(at * n), n - SPAN))
        ks = range(first, min(n, first + SPAN))
        timed = set(rng.choice(np.arange(1, len(ks)), min(TIMED, len(ks) - 1), replace=False)) if len(ks) > 1 else set()
        bound, points, left = {}, None, {}
        for j, k in enumerate(ks):
            q = stage.q(k)
            d, _ = run(q)
            known = np.where(np.isfinite(d), d, 2.0)
            new = cl.samplePoints(q, byObject=True)
            if points is None:
                bound = {m: known.copy() for m in NEAR}
                points = new
                continue
            motion = np.array([[np.linalg.norm(a - b, axis=1).max() if len(a) else 0. for a, b in zip(x, y)]
                               for x, y in zip(new, points)])
            points = new
            pairMotion = motion[:, A] + motion[:, Bk]
            out['step'].append(float(pairMotion.max()))
            out['within'].append(float((d <= 2).mean()))
            due = {}
            for m in NEAR:
                bound[m] -= pairMotion
                due[m] = bound[m] <= m
                bound[m] = np.where(due[m], known, bound[m])
                out['due'][m].append(float(due[m].mean()))
                over = ~due[m] & (d < -1e-4)
                if m in left:
                    over |= left[m] & (d < -1e-4)
                out['missed'][m] += int(over.sum())
                left[m] = ~due[m]
            if j in timed:
                cases = [('full', 2.0, None), ('none', 2.0, np.zeros((C, P), bool))]
                for m in NEAR:
                    cases += [(f'lazy {m}', 2.0, due[m]), (f'cutoff {m}', m, None)]
                for i in rng.permutation(len(cases)):
                    name, cutoff, sel = cases[i]
                    e, t = run(q, cutoff, sel)
                    out['times'].setdefault(name, []).append(t)
                    if sel is not None and not np.array_equal(e[sel], d[sel]):
                        out['wrong'] += 1
    return out


def jobs(trees, chains):
    result = []
    for kind, count in (('Trees', trees), ('Chains', chains)):
        base = f'{B}/benchmark{kind}'
        label = {round(r['adaptive']['links'], 6): r['label'] for r in map(json.loads, open(base + '/results.jsonl'))
                 if r['adaptive']['converged']}
        found = []
        for done in sorted(glob.glob(base + '/runs/*/done.json')):
            folder = os.path.dirname(done)
            if json.load(open(folder + '/call.json'))['collisionCheck'] != 'adaptive':
                continue
            name = label.get(round(json.load(open(done))['links'], 6))
            record = folder + '/adaptive/run.pkl'
            if name and os.path.exists(record) and os.path.getsize(folder + '/adaptive/steps.rec') > 2e5:
                found.append((name, folder))
        found.sort(key=lambda x: (int(x[0].split('_')[1].split('j')[0]), x[0]))    # spread over joint counts
        pick = np.unique(np.linspace(0, len(found) - 1, count).astype(int))
        result += [(kind, *found[i], int(i)) for i in pick]
    return result


def report(R):
    names = ['none'] + [f'{a} {m}' for a in ('lazy', 'cutoff') for m in NEAR]
    for kind in ('Trees', 'Chains'):
        S = [r for r in R if r['kind'] == kind and r['times']]
        print(f"== {kind}: {len(S)} runs; full evaluate median {1e3 * np.median([np.mean(r['times']['full']) for r in S]):.0f} ms")
        print(f"  (configuration, pair)s within 2r: median {np.median([np.mean(r['within']) for r in S]):.1%}; "
              f"largest pair motion per outer step: median {np.median(np.concatenate([r['step'] for r in S])):.3f} r, "
              f"99% {np.percentile(np.concatenate([r['step'] for r in S]), 99):.2f} r")
        for m in NEAR:
            print(f"  near {m}: due median {np.median([np.mean(r['due'][str(m)]) for r in S]):.1%}, "
                  f"missed overlaps {sum(r['missed'][str(m)] for r in S)}")
        print('  differing values', sum(r['wrong'] for r in S))
        for name in names:
            x = np.array([np.mean(r['times'][name]) / np.mean(r['times']['full']) for r in S])
            print(f"  {name:10s} time / full: median {np.median(x):.2f}, range {x.min():.2f}-{x.max():.2f}")


def plot(R):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    names = [f'{a} {m}' for m in NEAR[::-1] for a in ('cutoff', 'lazy')] + ['none']
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), sharey=True)
    for ax, kind in zip(axes, ('Trees', 'Chains')):
        S = [r for r in R if r['kind'] == kind and r['times']]
        for i, name in enumerate(names):
            x = [np.mean(r['times'][name]) / np.mean(r['times']['full']) for r in S]
            ax.plot(i + np.linspace(-.15, .15, len(x)), x, 'o', ms=4, alpha=.5, color='C0')
            ax.plot([i - .3, i + .3], [np.median(x)] * 2, color='k')
            ax.text(i + .32, np.median(x), f'{np.median(x):.2f}', va='center', fontsize=8)
        ax.set_xticks(range(len(names)), [n + (' r' if n != 'none' else '\n(fixed cost)') for n in names])
        ax.axhline(1, color='0.6', ls=':')
        ax.set_title(f'{kind} ({len(S)} runs; line: median)')
    axes[0].set_ylabel('evaluate time / current (cutoff 2r)')
    axes[0].set_ylim(0, 1.15)
    fig.tight_layout()
    fig.savefig(f'{OUT}/lazyPairs.png', dpi=130)
    print(f'Wrote {OUT}/lazyPairs.png')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--trees', type=int, default=14)
    p.add_argument('--chains', type=int, default=10)
    p.add_argument('--workers', type=int, default=10)
    p.add_argument('--plot', action='store_true')
    args = p.parse_args()
    os.makedirs(OUT, exist_ok=True)
    if not args.plot:
        with Pool(args.workers) as pool:
            json.dump(list(pool.imap_unordered(study, jobs(args.trees, args.chains))), open(f'{OUT}/results.json', 'w'))
    R = json.load(open(f'{OUT}/results.json'))
    report(R)
    plot(R)
