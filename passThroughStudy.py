"""Could a tube have passed through another between two states of a run?

    .venv/bin/python passThroughStudy.py DIR [DIR ...] [--out OUT] [--workers 10]

keepValid checks every state, not the way between two.  Reads the runs under
each DIR (adaptiveSpeedStudy.py's results.jsonl) and takes the
collision-avoiding stage's states one step at a time, with q going straight
from each state to the next.  (An outer step has no physical path; a tube that
passed through would only mean that the result is in another arrangement, not
that it is invalid.)

For parts a and b with center lines d apart at one state and d' at the next,
passing through needs them to move at least d + d' relative to each other,
which is at least 4r for two valid states.  Per step:
1. `motion`: the largest distance any two checked parts can have moved relative
   to each other, from their samples' own motion (sum of the two parts' largest).
2. Where that is 4r or more, the pairs for which it reaches d + d' are the
   candidates; most steps end here.
3. Candidates are evaluated between the states, in steps short enough that no
   part moves more than r/2: a tube went through if a pair's center lines come
   within that motion of each other.  Also kept: the deepest overlap on the way.
Also: what noPassThrough's check (1.) costs, as a share of the run's own time
per step.  --steps N: only the first N steps of each run (enough for the cost).

Prints a table per DIR and writes OUT/passThrough.json and passThrough.png."""
import argparse
import json
import os
import time
import warnings
from multiprocessing import Pool

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from contactSpotStudy import stage


def largestMotion(before, after):
    """(configurations, objects): the largest distance a sample of each moved."""
    return np.array([[np.linalg.norm(b - a, axis=1).max() if len(a) else 0. for a, b in zip(A, B)]
                     for A, B in zip(before, after)])


def study(job):
    folder, label, record, perStep, limit = job
    warnings.simplefilter('ignore')
    s = stage(record)
    _, clearance = s.inequality()
    clearance.flatEnds = False                          # round clearance: center-line distance less the radii
    r = s.startTree.r
    pairs = np.array(clearance.pairs)
    radii = np.array([sum(clearance.objects[k].radius for k in p) for p in clearance.pairs])
    n = min(len(s), len(s.histories['alpha_history']) + 1)      # the main loop's states
    n = min(n, limit + 1) if limit else n
    motion, candidates, through, deepest, checking = [], [], [], 0., 0.
    points = clearance.samplePoints(s.q(0), byObject=True)
    for k in range(n - 1):
        began = time.perf_counter()
        following = clearance.samplePoints(s.q(k + 1), byObject=True)
        moved = largestMotion(points, following)
        points = following
        relative = moved[:, pairs[:, 0]] + moved[:, pairs[:, 1]]
        checking += time.perf_counter() - began
        motion.append(float(relative.max()) / r)
        if motion[-1] < 4:
            continue
        a, b = s.q(k), s.q(k + 1)
        d = [clearance.evaluate(q).clearance + radii for q in (a, b)]
        crossing = np.isfinite(d[0]) & np.isfinite(d[1]) & (relative >= d[0] + d[1])
        if not crossing.any():
            continue
        candidates.append(k)
        m = int(np.ceil(2 * relative.max() / r)) + 1
        for t in np.linspace(0, 1, m + 1)[1:-1]:
            between = clearance.evaluate(a + t * (b - a)).clearance + radii
            deepest = min(deepest, float(np.min((between - radii)[crossing], initial=0.)) / r)
            for c, p in np.argwhere(crossing & (between <= 2 * relative / m)):
                through.append((k, int(c), clearance.pairLabels[p]))
    return dict(folder=folder, label=label, steps=n - 1, motion=motion, candidates=candidates,
                through=sorted(set(through)), deepest=deepest,
                checkShare=checking / (n - 1) / perStep if n > 1 else None)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('folders', nargs='+')
    p.add_argument('--out', default='save/passThrough')
    p.add_argument('--workers', type=int, default=10)
    p.add_argument('--steps', type=int, default=0)
    args = p.parse_args()
    os.makedirs(args.out, exist_ok=True)
    jobs = [(f, f"{r['label']} {r['variant']}", r['record'], r['seconds'] / r['steps'], args.steps) for f in args.folders
            for r in map(json.loads, open(os.path.join(f, 'results.jsonl'))) if 'error' not in r and 'timeout' not in r]
    with Pool(args.workers) as pool:
        R = pool.map(study, jobs, chunksize=1)
    with open(os.path.join(args.out, 'passThrough.json'), 'w') as f:
        json.dump(R, f)
    print('| runs | steps | largest motion | median of the runs\' largest | steps over 4r | over 2r | over 1r | candidates '
          '| passed through | deepest overlap on the way '
          '| check / run time, median (max) |\n|' + '---|' * 11)
    fig, ax = plt.subplots(figsize=(8, 5))
    for i, folder in enumerate(args.folders):
        S = [r for r in R if r['folder'] == folder and r['steps']]
        m = np.concatenate([r['motion'] for r in S])
        print(f"| {os.path.basename(folder)} ({len(S)}) | {len(m)} | {m.max():.2f} r | {np.median([max(r['motion']) for r in S]):.2f} r | "
              + ' | '.join(f'{(m >= x).sum()} ({(m >= x).mean():.2%})' for x in (4, 2, 1))
              + f" | {sum(len(r['candidates']) for r in S)} | {sum(len(r['through']) for r in S)} | {min(r['deepest'] for r in S):.3f} r | "
              + '{:.1%} ({:.1%}) |'.format(*(f([r['checkShare'] for r in S]) for f in (np.median, max))))
        for r in S:
            if r['candidates']:
                print(f"    {r['label']}: candidates at steps {r['candidates']}, through {r['through']}, deepest {r['deepest']:.3f} r")
        ax.plot(np.sort(m), 1 - np.arange(len(m)) / len(m), color=f'C{i}', label=f'{os.path.basename(folder)}: {len(S)} runs')
    ax.axvline(4, color='k', ls=':')
    ax.annotate('below: no tube can pass\nthrough another unseen', (4, .5), xytext=(-6, 0), textcoords='offset points', ha='right')
    ax.set(xscale='log', yscale='log', xlabel='largest relative motion of two parts in a step (r)', ylabel='share of steps at least that',
           title='Motion between consecutive states of the collision-avoiding runs')
    ax.grid(color='0.92')
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(args.out, 'passThrough.png'), dpi=130)
    print(f'\nWrote {args.out}/passThrough.png')


if __name__ == '__main__':
    main()
