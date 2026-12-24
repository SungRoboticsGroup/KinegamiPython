"""Time TreeClearance.evaluate on recorded optimizer states, and check that a
changed tubeClearance.py / flatEndDistance.py gives the same values.

The states are recorded states of collisionCheck='always' runs (every state
is checked, so they cover a whole descent), evenly spaced: 40 each of
profileCollisionAvoidance.py's seed1_5joints, seed5_6joints and
chain302_6joints (timed), and 12 each of the 2026-12-23 benchmark's largest
(seed209_10joints, seed201_9joints, chain309_8joints: checked only), evaluated
as the optimizer does (cutoff margin + the recorded one, 2r in runs before 2026-12-24; flat ends).

    python timeClearance.py --reference [REV]    # REV's (default: this checkout's) outputs -> reference.npz
    python timeClearance.py --compare REV        # time REV's clearance against this checkout's,
                                                 # interleaved, and check outputs against the reference
    python timeClearance.py --plot               # timings.png from the saved timings

--compare runs each version in its own subprocess (REV's tubeClearance.py and
flatEndDistance.py come first on the path; -P keeps this directory from
coming before them), ROUNDS times alternately, and
reports CPU time (process_time) per evaluation.  On a busy machine add
--parallel: each round then runs both at the same time, so they share its
load (alternating runs can see loads differing by 2x).  The output deviations are
the largest absolute differences in clearance and gradient over the pairs
measured by both versions, and the pairs measured by only one."""
import argparse
import glob
import json
import os
import subprocess
import sys
import tempfile
import time
import warnings
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DAY = os.path.join(HERE, 'save/overnight/2026-12-23')
OUT = os.path.join(HERE, 'save/clearanceSpeed')
# label: (record folder, states); the first three timed, all checked
CASES = {'seed1_5joints': ('profile/runs/*_316914_0', 40), 'seed5_6joints': ('profile/runs/*_316914_2', 40),
         'chain302_6joints': ('profile/runs/*_316914_4', 40),
         'seed209_10joints': ('benchmarkTrees/runs/20261223_090057_184604_26', 12),
         'seed201_9joints': ('benchmarkTrees/runs/20261223_042420_184599_46', 12),
         'chain309_8joints': ('benchmarkChains/runs/20261223_075529_184990_34', 12)}
TIMED = ['seed1_5joints', 'seed5_6joints', 'chain302_6joints']


def states(label):
    """(clearance, cutoff, [q]) for a case."""
    from runRecord import loadRun
    pattern, count = CASES[label]
    folder, = glob.glob(os.path.join(DAY, pattern))
    stage = loadRun(folder).stages['always']
    _, clearance = stage.inequality()
    options = stage.clearanceOptions
    cutoff = options.get('margin', 0.0) + (options.get('cutoff') or 2 * stage.startTree.r)    # None: an old record, 2r
    ks = np.unique(np.linspace(0, len(stage) - 1, count).round().astype(int))
    return clearance, cutoff, [stage.q(k) for k in ks]


def evaluateAll(repeat=1):
    """{label: (seconds per evaluation, clearance (S, C, P), gradient (S, C, P, n))}"""
    out = {}
    for label in CASES:
        clearance, cutoff, qs = states(label)
        clearance.evaluate(qs[0], cutoff=cutoff)                # warm up
        values, gradients = [], []
        t0 = time.process_time()
        for _ in range(repeat):
            for q in qs:
                r = clearance.evaluate(q, cutoff=cutoff)
                values.append(r.clearance)
                gradients.append(r.gradient)
        seconds = (time.process_time() - t0) / (repeat * len(qs))
        out[label] = (seconds, np.array(values[:len(qs)]), np.array(gradients[:len(qs)]))
    return out


def deviations(a, b):
    """(max |dclearance|, max |dgradient|, pairs measured by only one)"""
    va, ga = a
    vb, gb = b
    both = np.isfinite(va) & np.isfinite(vb)
    only = int(np.sum(np.isfinite(va) != np.isfinite(vb)))
    if not both.any():
        return 0.0, 0.0, only
    return float(np.max(np.abs(va[both] - vb[both]))), float(np.max(np.abs(ga[both] - gb[both]))), only


def worker(outPath, repeat):
    warnings.simplefilter('ignore')
    import tubeClearance
    result = evaluateAll(repeat)
    np.savez(outPath, source=tubeClearance.__file__,
             **{f'{k}_seconds': v[0] for k, v in result.items()},
             **{f'{k}_clearance': v[1] for k, v in result.items()},
             **{f'{k}_gradient': v[2] for k, v in result.items()})


def runVersion(rev, repeat):
    """Run a worker with REV's clearance files (None: this checkout's); returns its npz."""
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
    with tempfile.TemporaryDirectory(dir=OUT) as tmp:
        path = [HERE]
        if rev is not None:
            for name in ('tubeClearance.py', 'flatEndDistance.py'):
                text = subprocess.run(['git', 'show', f'{rev}:{name}'], cwd=HERE, check=True,
                                      capture_output=True, text=True).stdout
                with open(os.path.join(tmp, name), 'w') as f:
                    f.write(text)
            path.insert(0, tmp)
        env['PYTHONPATH'] = os.pathsep.join(path)
        out = os.path.join(tmp, 'out.npz')
        subprocess.run([sys.executable, '-P', __file__, '--worker', out, '--repeat', str(repeat)],
                       cwd=HERE, env=env, check=True)
        data = dict(np.load(out))
    expected = os.path.join(tmp if rev is not None else HERE, 'tubeClearance.py')
    if os.path.realpath(str(data['source'])) != os.path.realpath(expected):
        raise RuntimeError(f"the worker loaded {data['source']}, not {expected}")
    return data


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--reference', nargs='?', const='', default=None, metavar='REV')
    ap.add_argument('--compare', metavar='REV')
    ap.add_argument('--rounds', type=int, default=3)
    ap.add_argument('--repeat', type=int, default=1)
    ap.add_argument('--parallel', action='store_true', help='run the two versions of each round at the same time')
    ap.add_argument('--name', help='label of this checkout in timings.json (default: git describe)')
    ap.add_argument('--plot', action='store_true')
    ap.add_argument('--worker', metavar='NPZ')
    args = ap.parse_args()
    if args.worker:
        return worker(args.worker, args.repeat)
    os.makedirs(OUT, exist_ok=True)
    if args.reference is not None:
        data = runVersion(args.reference or None, args.repeat)
        np.savez(os.path.join(OUT, 'reference.npz'), **data)
        for label in CASES:
            print(f"{label}: {1e3 * float(data[label + '_seconds']):.1f} ms/evaluation")
        print('source', data['source'])
    if args.compare:
        reference = dict(np.load(os.path.join(OUT, 'reference.npz')))
        old, new = {k: [] for k in CASES}, {k: [] for k in CASES}
        for r in range(args.rounds):
            order = (('old', args.compare), ('new', None)) if r % 2 == 0 else (('new', None), ('old', args.compare))
            if args.parallel:                           # both at once: the same load for each
                with ThreadPoolExecutor(2) as pool:
                    results = list(pool.map(lambda job: (job[0], runVersion(job[1], args.repeat)), order))
            else:
                results = [(which, runVersion(rev, args.repeat)) for which, rev in order]
            for which, data in results:
                for label in CASES:
                    (old if which == 'old' else new)[label].append(float(data[label + '_seconds']))
                if which == 'new':
                    last = data
        name = args.name or subprocess.run(['git', 'describe', '--always', '--dirty'], cwd=HERE,
                                           capture_output=True, text=True).stdout.strip()
        rows = {}
        for label in CASES:
            dv, dg, only = deviations((reference[label + '_clearance'], reference[label + '_gradient']),
                                      (last[label + '_clearance'], last[label + '_gradient']))
            o, n_ = np.median(old[label]), np.median(new[label])
            rows[label] = dict(old=o, new=n_, oldAll=old[label], newAll=new[label], dClearance=dv, dGradient=dg, onlyOne=only,
                               timed=label in TIMED)
            print(f"{label}: {1e3 * o:.1f} -> {1e3 * n_:.1f} ms/evaluation ({o / n_:.2f}x); "
                  f"max |dclearance| {dv:.2e}, max |dgradient| {dg:.2e}, pairs in only one {only}")
        path = os.path.join(OUT, 'timings.json')
        saved = json.load(open(path)) if os.path.exists(path) else {}
        saved[name] = dict(against=args.compare, rows=rows)
        json.dump(saved, open(path, 'w'), indent=1)
    if args.plot:
        plot()


def plot():
    """timings.png: per case, each saved version's speedup over the first
    one's base (the median over rounds of old / new, measured interleaved;
    a version compared against a later base is chained through the last
    version compared against the first base).  Speedups, not times, since
    the machine's load varied between comparisons."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    saved = json.load(open(os.path.join(OUT, 'timings.json')))
    names = list(saved)
    first = saved[names[0]]['against']

    def speedup(name, label):
        row = saved[name]['rows'].get(label)
        if row is None:
            return None
        s = float(np.median(np.array(row['oldAll']) / np.array(row['newAll'])))
        if saved[name]['against'] != first:          # chain through the latest version on the first base
            base = [m for m in names if saved[m]['against'] == first and label in saved[m]['rows']]
            s = s * speedup(base[-1], label) if base else None
        return s
    labels = [label for label in CASES if any(label in saved[n]['rows'] for n in names)]
    fig, ax = plt.subplots(figsize=(11, 4.5))
    width = 0.8 / len(names)
    x = np.arange(len(labels))
    for i, name in enumerate(names):
        have = [(j, speedup(name, label)) for j, label in enumerate(labels)]
        have = [(j, s) for j, s in have if s is not None]
        bars = ax.bar(x[[j for j, _ in have]] + i * width, [s for _, s in have], width,
                      label=name + ('' if saved[name]['against'] == first else f" (chained via {saved[name]['against']})"))
        for bar, (_, s) in zip(bars, have):
            ax.text(bar.get_x() + bar.get_width() / 2, s, f'{s:.2f}', ha='center', va='bottom', fontsize=7)
    ax.axhline(1, color='0.5', lw=0.8)
    ax.set_xticks(x + width * (len(names) - 1) / 2)
    ax.set_xticklabels([label + ('' if label in TIMED else '\n(12 states)') for label in labels], fontsize=8)
    ax.set_ylabel(f'speedup over {first}')
    ax.set_title('TreeClearance.evaluate on recorded states (flat ends, cutoff margin + 2r), CPU time')
    ax.legend(fontsize=8, loc='upper left')
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, 'timings.png'), dpi=120)
    print(os.path.join(OUT, 'timings.png'))


if __name__ == '__main__':
    main()
