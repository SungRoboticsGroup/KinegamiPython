"""What reporting every contact spot of a pair (allSpots) does to whole runs.

    .venv/bin/python contactSpotStudy.py [--out DIR]

Reads the runs adaptiveSpeedStudy.py made with and without it, both variants
interleaved in one batch (which evens out the load on average; single times
still vary by up to 2x), all with keepValid, every start
valid:

    adaptiveSpeedStudy.py --suite valid --variants kept spots --out DIR/valid
    ... --suite stalled --variants kept spots --out DIR/stalled
    ... --suite stalledAlways --variants alwaysKept alwaysSpots --out DIR/stalledAlways

Prints per case length, steps, inner-loop iterations and time, whether the
rebuilt tree is valid, and the lowest clearance at a recorded state; writes
DIR/contactSpots.png."""
import argparse
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from adaptiveSpeedStudy import load
from keepValidStudy import validResult
from runRecord import loadRun

OUT = 'save/overnight/2026-12-24/keepvalid/spots'
SUITES = {'valid': ('kept', 'spots', "'adaptive', the usual 15 cases"),
          'stalled': ('kept', 'spots', "'adaptive', runs that stalled before"),
          'stalledAlways': ('alwaysKept', 'alwaysSpots', "'always', runs that stalled before")}
COLORS = ('0.55', 'C0')                 # one spot per pair, every spot


def stage(record):
    """The collision-avoiding stage of a run's record."""
    stages = [s for s in loadRun(record).stages.values() if s.clearanceOptions]
    return stages[-1]


def cell(r, h):
    state = 'timeout' if 'timeout' in r else 'valid' if validResult(r) else 'INVALID'
    seconds = r.get('timeout', r.get('seconds'))
    return (f"{r['links']:.3f}, {r['steps']} steps, {int(h['iterations'][-1])} it., {seconds:.0f} s, "
            f"{state}, g {np.nanmin(h['g']):.1e}")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--out', default=OUT)
    p.add_argument('--curve', default='seed251_10joints', help='the stalled case whose descent is drawn')
    args = p.parse_args()
    points, curve = [], {}
    for suite, (one, every, title) in SUITES.items():
        R = {(r['label'], r['variant']): r for r in load(os.path.join(args.out, suite)) if 'links' in r}
        for l, v in list(R):
            if v == one and (l, every) not in R:
                del R[l, v]
        labels = [l for l, v in R if v == every and (l, one) in R]
        print(f'\n## {title}\n| case | one spot per pair | every spot | length | time |\n|---|---|---|---|---|')
        ratios = []
        for l in sorted(labels, key=lambda l: (l.startswith('chain'), int(l.split('_')[1][:-6]), l)):
            pair, H = (R[l, one], R[l, every]), []
            for r in pair:
                h = stage(r['record']).histories
                H.append(dict(length=h['path_length_history'], iterations=h['cumulative_iter_history'], g=h['inequality_min_history']))
            if suite == 'stalled' and l == args.curve:
                curve = dict(zip((one, every), H))
            seconds = [r.get('timeout', r.get('seconds')) for r in pair]
            change = pair[1]['links'] / pair[0]['links'] - 1
            ratios.append((l, change, seconds[1] / seconds[0], [int(h['iterations'][-1]) for h in H], any('timeout' in r for r in pair)))
            print(f"| {l} | {cell(pair[0], H[0])} | {cell(pair[1], H[1])} | {change:+.2%} | {seconds[1] / seconds[0]:.2f}x |")
        points += [(suite, *x) for x in ratios]
        done = [x for x in ratios if not x[4]]
        if done:
            print(f'\nfinished both ways ({len(done)}): median time {np.median([x[2] for x in done]):.2f}x, iterations '
                  f'{sum(x[3][1] for x in done) / sum(x[3][0] for x in done):.2f}x in total')

    fig, axes = plt.subplots(1, 3, figsize=(17, 6), gridspec_kw=dict(width_ratios=(1.2, 1, 1)))
    ax = axes[0]
    for (v, h), color, name in zip(curve.items(), COLORS, ('one spot per pair', 'every spot')):
        ax.plot(h['iterations'], h['length'],
                color=color, label=f"{name}: {h['length'][-1]:.1f} in {len(h['length'])} steps")
    ax.set(xlabel='inner-loop iterations', ylabel='total link length (r)', title=args.curve, yscale='log')
    ax.legend()
    names = [f'{x[1]}{" (always)" if x[0] == "stalledAlways" else ""}' for x in points]
    y = np.arange(len(points))[::-1]
    for ax, k, label in ((axes[1], 2, 'length change (%)'), (axes[2], 3, 'time ratio')):
        values = [100 * x[k] if k == 2 else x[k] for x in points]
        colors = ['C3' if x[5] else 'C0' for x in points]
        ax.barh(y, [v - (k == 3) for v in values], left=1 if k == 3 else 0, color=colors)
        ax.axvline(1 if k == 3 else 0, color='0.4', lw=.8)
        ax.set_yticks(y, names if k == 2 else [''] * len(y), fontsize=7)
        ax.set_xlabel(label + ', every spot against one per pair')
        ax.grid(axis='x', color='0.9')
        ax.set_axisbelow(True)
    axes[1].set_xscale('symlog', linthresh=.1)
    axes[1].set_title('negative: shorter with every spot')
    axes[2].set_title('red: one spot per pair stopped after 1 h')
    fig.tight_layout()
    fig.savefig(os.path.join(args.out, 'contactSpots.png'), dpi=130)
    print(f"\nWrote {args.out}/contactSpots.png")


if __name__ == '__main__':
    main()
