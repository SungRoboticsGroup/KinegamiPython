"""The current defaults on whole sets of cases: how many runs are valid, how
many converge and what stops the others, and lengths against the 2026-12-23
benchmark and between variants.

    .venv/bin/python defaultsBenchmark.py DIR [DIR ...] [--out OUT]

Reads adaptiveSpeedStudy.py outputs, one DIR per suite (allTrees, allChains,
freshTrees, freshChains, allColliding; variants spots = 'adaptive',
spotsTol3 = 'adaptive' with the earlier gradient tolerance 3e-3, stagedSpots,
alwaysSpots).  Each DIR is reported alone, so valid and colliding
starts, trees and chains are never pooled.  Writes OUT/defaults_<suite>.png."""
import argparse
import json
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from adaptiveSpeedStudy import load
from keepValidStudy import behaviour, validResult

OLD = 'save/overnight/2026-12-23'
NAMES = {'spots': 'adaptive', 'spotsTol3': 'adaptive at 3e-3', 'stagedSpots': 'staged', 'alwaysSpots': 'always'}


def before():
    """The 2026-12-23 benchmark's records by label (3 of its trees never finished)."""
    out = {}
    for kind in ('Trees', 'Chains'):
        for r in map(json.loads, open(f'{OLD}/benchmark{kind}/results.jsonl')):
            out[r['label']] = r
    return out


def why(r):
    """What ended a run."""
    if 'timeout' in r:
        return 'time limit'
    m = r['message']
    for text, name in (('projected gradient', 'gradient'), ('no improvement', 'no improvement'), ('last feasible', 'last feasible state'),
                       ('no feasible', 'no feasible state')):
        if text in m:
            return name
    return m[:40]


def changes(pairs):
    """Text for [(label, new length, old length)]."""
    d = np.array([a / b - 1 for _, a, b in pairs])
    far = sorted((x, p[0]) for x, p in zip(d, pairs) if abs(x) > .01)
    return (f'{len(d)} cases, total {sum(p[1] for p in pairs) / sum(p[2] for p in pairs) - 1:+.2%}, median {np.median(d):+.3%}; '
            f'longer / shorter by >0.1%: {(d > 1e-3).sum()} / {(d < -1e-3).sum()}, by >1%: {(d > 1e-2).sum()} / {(d < -1e-2).sum()}'
            + (''.join(f'\n      {l} {x:+.1%}' for x, l in far)))


def report(folder, old, out):
    R = {(r['label'], r['variant']): r for r in load(folder) if 'error' not in r}
    errors = [r for r in load(folder) if 'error' in r and (r['label'], r['variant']) not in R]
    variants = [v for v in NAMES if any(k[1] == v for k in R)]
    labels = sorted({l for l, _ in R}, key=lambda l: (int(l.split('_')[1][:-6]), l))
    suite = os.path.basename(folder.rstrip('/'))
    print(f'\n## {suite}: {len(labels)} cases\n| variant | runs | valid | converged | ended by | returned an earlier state | main-loop states outside the feasible set '
          '| median steps | median s | total h |\n|' + '---|' * 10)
    for v in variants:
        S = [R[l, v] for l in labels if (l, v) in R]
        done = [r for r in S if 'timeout' not in r]
        reasons = [why(r) for r in S]
        counts = ', '.join(f'{reasons.count(x)} {x}' for x in sorted(set(reasons), key=lambda x: -reasons.count(x)))
        outside = [r['label'] for r in done if behaviour(r)[0]]
        print(f"| {NAMES[v]} | {len(S)} | {sum(validResult(r) for r in done)} | {sum(r['converged'] for r in done)} | {counts} | "
              f"{sum(r.get('fallback') is not None for r in done)} | {len(outside)} {' '.join(outside)} | {np.median([r['steps'] for r in S]):.0f} | "
              f"{np.median([r.get('seconds', r.get('timeout')) for r in S]):.0f} | {sum(r.get('seconds', r.get('timeout')) for r in S) / 3600:.1f} |")
    for r in errors:
        print(f"ERROR {r['label']} {r['variant']}: {r['error'].strip().splitlines()[-1]}")
    for v in variants:
        for l in labels:
            r = R.get((l, v))
            if r and ('timeout' in r or not validResult(r) or not r['converged']):
                valid = '' if 'timeout' in r else 'valid, ' if validResult(r) else 'INVALID, '
                print(f"- {l} {NAMES[v]}: {valid}{r.get('links', np.nan):.3f}, {r.get('steps')} steps; {r.get('message', 'time limit')[:110]}")
    print()
    for v in variants:
        name = NAMES[v]
        P = [(l, R[l, v]['links'], old[l][name]['links']) for l in labels if (l, v) in R and 'links' in R[l, v] and l in old
             and old[l].get(name, {}).get('converged') and 'timeout' not in R[l, v]]
        if P:
            print(f'- {name} against {name} on 2026-12-23 (both ended): {changes(P)}')
        if v != 'spots':
            P = [(l, R[l, 'spots']['links'], R[l, v]['links']) for l in labels if (l, v) in R and (l, 'spots') in R
                 and all('timeout' not in R[l, x] and 'links' in R[l, x] for x in (v, 'spots'))]
            print(f"- adaptive against {name}: {changes(P)}")

    fig, axes = plt.subplots(2, 1, figsize=(max(8, .2 * len(labels) + 2), 8), sharex=True)
    for i, v in enumerate(variants):
        x = [k for k, l in enumerate(labels) if (l, v) in R and 'links' in R[l, v]]
        r = [R[labels[k], v] for k in x]
        ratio = np.array([100 * (a['links'] / R[labels[k], 'spots']['links'] - 1) if (labels[k], 'spots') in R else np.nan for k, a in zip(x, r)])
        good = np.array(['timeout' not in a and validResult(a) and a['converged'] for a in r])
        x = np.array(x)
        for ax, y in ((axes[0], ratio), (axes[1], np.array([a.get('seconds', a.get('timeout')) for a in r]))):
            ax.plot(x[good], y[good], 'o', ms=4, color=f'C{i}', label=NAMES[v])
            ax.plot(x[~good], y[~good], 'x', ms=6, color=f'C{i}')
    was = [(k, 100 * (old[l]['adaptive']['links'] / R[l, 'spots']['links'] - 1)) for k, l in enumerate(labels) if l in old and (l, 'spots') in R and 'links' in R[l, 'spots']]
    if was:
        axes[0].plot(*zip(*was), '_', color='0.4', ms=8, label="adaptive, 2026-12-23")
    axes[0].set_yscale('symlog', linthresh=.1)
    axes[0].set(ylabel="longer than 'adaptive' now (%)", title=f'{suite}, current defaults (x: invalid, not converged or at the time limit)')
    axes[1].set(ylabel='seconds', yscale='log')
    axes[0].legend(fontsize=8)
    axes[1].set_xticks(range(len(labels)), labels, rotation=90, fontsize=6)
    for ax in axes:
        ax.grid(axis='y', color='0.92')
        ax.set_axisbelow(True)
    fig.tight_layout()
    path = os.path.join(out, f'defaults_{suite}.png')
    fig.savefig(path, dpi=130)
    print(f'\nWrote {path}')


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('folders', nargs='+')
    p.add_argument('--out', default='save/defaultsBenchmark')
    args = p.parse_args()
    os.makedirs(args.out, exist_ok=True)
    old = before()
    for folder in args.folders:
        report(folder, old, args.out)


if __name__ == '__main__':
    main()
