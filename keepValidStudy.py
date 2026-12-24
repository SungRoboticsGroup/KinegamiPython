"""What keepValid (NewGD's keep_feasible) and the fix of NewGD's inner loop do to whole runs.

    .venv/bin/python keepValidStudy.py [--out DIR]

Reads the runs adaptiveSpeedStudy.py made with the variants free / kept (or
alwaysFree / alwaysKept) before and after the inner-loop fix (NewGD a710396 and
9575dbd), in DIR/revert and DIR/innerfix, one folder per suite:

    adaptiveSpeedStudy.py --suite valid --variants free kept --out DIR/<revert|innerfix>/valid
    ... --suite stalled --variants free kept ...
    ... --suite stalledAlways --variants alwaysFree alwaysKept ...

Every start is valid.  Prints per suite the validity of the results on the
rebuilt tree, lengths, steps and time against 'free' before the fix, and how
the runs behaved (states outside the feasible set, rejected steps, fallbacks);
writes DIR/keepValid.png.  Times: the runs of the two folders were made at
different times and loads, so only steps compare across them (run at once, five
cases took the same time within 3% in all four combinations).
"""
import argparse
import json
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from runRecord import loadRun

OUT = 'save/overnight/2026-12-24/keepvalid'
COMBOS = [('revert', 'ree', 'neither'), ('revert', 'ept', 'revert rule'),
          ('innerfix', 'ree', 'inner-loop fix'), ('innerfix', 'ept', 'both')]
COLORS = {'neither': '0.55', 'revert rule': 'C0', 'inner-loop fix': 'C1', 'both': 'C2'}
SUITES = {'valid': "'adaptive', the plan's 15 cases", 'stalled': "'adaptive', runs that stalled",
          'stalledAlways': "'always', runs that stalled"}


def load(out):
    R = {}
    for phase, ending, name in COMBOS:
        for suite in SUITES:
            path = f'{out}/{phase}/{suite}/results.jsonl'
            for r in map(json.loads, open(path)) if os.path.exists(path) else ():
                if r['variant'].endswith(ending) and 'error' not in r:
                    R[suite, r['label'], name] = r
    return R


def validResult(r):
    """On the rebuilt tree: KinematicTree's check, the node conditions, the exact clearance."""
    return 'timeout' not in r and sum(r['collisions']) == 0 and r['condition'] < 1e-4 and r['minFlatClearance'] > -6e-4


def behaviour(r):
    """(states outside the feasible set after the first in it, worst overlap) of the main loop."""
    stages = loadRun(r['record']).stages
    h = stages[r['strategy']].histories
    n = len(h['alpha_history']) + 1
    e, g = np.array(h['constraint_error_history'][:n]), np.array(h['inequality_min_history'][:n], float)
    bad = (e >= 1e-4) | (g < -1e-4)
    if bad.all():
        return n, 0.
    first = int(np.argmin(bad))
    return int(bad[first:].sum()), float(max(0, -np.nanmin(np.append(g[first:], 0))))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--out', default=OUT)
    args = p.parse_args()
    R = load(args.out)
    names = [c[2] for c in COMBOS]
    fig, axes = plt.subplots(3, len(SUITES), figsize=(17, 10), gridspec_kw=dict(width_ratios=[15, 6, 6]), squeeze=False)
    for col, (suite, title) in enumerate(SUITES.items()):
        labels = sorted({l for s, l, _ in R if s == suite})
        print(f'\n## {title}\n| case | ' + ' | '.join(names) + ' |\n|' + '---|' * (len(names) + 1))
        for x, l in enumerate(labels):
            base, cells = R.get((suite, l, 'neither')), []
            shortest = min(R[suite, l, n]['links'] for n in names if (suite, l, n) in R)
            for i, name in enumerate(names):
                r = R.get((suite, l, name))
                if r is not None:
                    r['_out'], r['_worst'] = behaviour(r)
                    marker = '^' if 'timeout' in r else 'o' if validResult(r) else 'X'
                    for ax, v in zip(axes[:, col], (100 * (r['links'] / shortest - 1), r['steps'], r['_out'])):
                        ax.plot(x + (i - 1.5) * .2, v, marker, color=COLORS[name], ms=6, mfc='none' if marker == '^' else None, clip_on=False)
            for i, name in enumerate(names):
                r = R.get((suite, l, name))
                if r is None or base is None:
                    cells.append('')
                    continue
                if 'timeout' in r or 'timeout' in base:
                    cells.append(f"{r.get('links', np.nan):.2f}" + (' (timeout)' if 'timeout' in r else ''))
                    continue
                out = r['_out']
                change = r['links'] / base['links'] - 1
                cells.append((f"{r['links']:.2f}" if name == 'neither' else f'{change:+.2%}') + f", {r['steps']} steps, {r['seconds']:.0f} s"
                             + f", {out} infeasible" * (out > 0) + f", {r['rejected']} rejected" * (r['rejected'] > 0)
                             + ', FALLBACK' * (r['fallback'] is not None) + ('' if validResult(r) else ', INVALID')
                             + ('' if r['converged'] else ', not converged'))
            print(f'| {l} | ' + ' | '.join(cells) + ' |')
        for name in names:
            done = [(R[suite, l, 'neither'], R[suite, l, name]) for l in labels
                    if all((suite, l, k) in R and 'timeout' not in R[suite, l, k] for k in names)]
            if done:
                d = np.array([b['links'] / a['links'] - 1 for a, b in done])
                print(f"{name}: valid {sum(validResult(b) for _, b in done)}/{len(done)}, steps {sum(b['steps'] for _, b in done) / sum(a['steps'] for a, _ in done):.2f}, "
                      f"time {sum(b['seconds'] for _, b in done) / sum(a['seconds'] for a, _ in done):.2f} (median {np.median([b['seconds'] / a['seconds'] for a, b in done]):.2f}), "
                      f"length median {np.median(d):+.3%}, longer >0.1% {(d > 1e-3).sum()}, shorter >0.1% {(d < -1e-3).sum()}, "
                      f"infeasible states {sum(b['_out'] for _, b in done)}, worst overlap {max(b['_worst'] for _, b in done):.4f}, rejected {sum(b['rejected'] for _, b in done)}")
        for ax in axes[:, col]:
            ax.set_xticks(range(len(labels)), [] if ax is not axes[2, col] else [l.replace('joints', '') for l in labels], rotation=60, ha='right', fontsize=8)
            for x in range(1, len(labels)):
                ax.axvline(x - .5, color='0.9', lw=.8)
        axes[0, col].set_title(title, fontsize=10)
        axes[0, col].set_yscale('symlog', linthresh=.01)
        axes[0, col].set_ylim(0, 1000)
        axes[2, col].set_ylim(0, 1e4)
        axes[1, col].set_yscale('log')
        axes[1, col].set_ylim(100, 2e4)
        axes[2, col].set_yscale('symlog', linthresh=1)
    for ax, name in zip(axes[:, 0], ('length over the shortest of the four (%)', 'outer steps', 'states outside the feasible set')):
        ax.set_ylabel(name)
    handles = [plt.Line2D([], [], marker='o', ls='', color=COLORS[n], label=n) for n in names]
    handles += [plt.Line2D([], [], marker='X', ls='', color='k', label='invalid result'),
                plt.Line2D([], [], marker='^', ls='', color='k', mfc='none', label='stopped at the time limit')]
    axes[0, 0].legend(handles=handles, fontsize=8, ncol=3, loc='upper right')
    fig.tight_layout()
    fig.savefig(f'{args.out}/keepValid.png', dpi=130)
    print(f'\nWrote {args.out}/keepValid.png')


if __name__ == '__main__':
    main()
