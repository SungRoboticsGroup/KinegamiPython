"""The test categories of testCases.py, each on its own: how many runs are valid
and converge, and how much shorter the designs get.

    .venv/bin/python categoryBenchmark.py DIR [DIR ...] [--out FILE.png]

Reads adaptiveSpeedStudy.py outputs, one DIR per category (DIR's last part, or
allChains: seeds 300-339 are the gimbalChain cases), with variant 'spots'
(the default 'adaptive').  Valid and invalid cases are never pooled.  For the
valid categories the result must be valid; for 'invalid' that is a repair, which
nothing promises."""
import argparse
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

import testCases
from adaptiveSpeedStudy import load
from keepValidStudy import validResult


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('folders', nargs='+')
    p.add_argument('--out', default='save/categoryBenchmark.png')
    args = p.parse_args()
    manifest = testCases.manifest()
    fig, axes = plt.subplots(1, len(args.folders), figsize=(3.1 * len(args.folders) + .5, 4.2), sharey=True, squeeze=False)
    print('| category | runs | valid | converged | length, final / as built: median (range) | median s | not valid or not converged |\n|' + '---|' * 7)
    for ax, folder in zip(axes[0], args.folders):
        category = os.path.basename(folder.rstrip('/')).replace('allChains', 'gimbalChain')
        start = {e['name']: e['length'] for e in manifest[category]}
        R = {}
        for r in load(folder):
            name = r['label'].replace('chain', 'gimbalChain') if category == 'gimbalChain' else r['label']
            if r['variant'] == 'spots' and name in start:
                R[name] = r
        ended = {n: r for n, r in R.items() if 'links' in r and 'timeout' not in r}
        good = {n: validResult(r) for n, r in ended.items()}
        ratio = {n: r['links'] / start[n] for n, r in ended.items()}
        q = np.array([v for n, v in ratio.items() if good[n]])
        bad = [f"{n} ({'valid' if good[n] else 'not valid'}, {r['links']:.1f})" for n, r in ended.items() if not (good[n] and r['converged'])]
        bad += [f'{n} (did not end)' for n in R if n not in ended]
        print(f"| {category} | {len(R)} | {sum(good.values())} | {sum(r['converged'] for r in ended.values())} | "
              f"{np.median(q):.2f} ({q.min():.2f}-{q.max():.2f}) | {np.median([r['seconds'] for r in ended.values()]):.0f} | {', '.join(bad)} |")
        rng = np.random.default_rng(0)
        for marker, color, label, chosen in (('o', 'C0', 'valid, converged', lambda n: good[n] and ended[n]['converged']),
                                             ('^', 'C1', 'valid, not converged', lambda n: good[n] and not ended[n]['converged']),
                                             ('x', 'C3', 'not valid', lambda n: not good[n])):
            names = [n for n in ended if chosen(n)]
            ax.plot([ended[n]['joints'] + rng.uniform(-.2, .2) for n in names], [ratio[n] for n in names], marker, color=color, ms=5, label=label)
        ax.set(title=f'{category}\n{sum(good.values())} of {len(R)} valid', xlabel='joints', yscale='log', ylim=(.02, 1.2), xlim=(3, 11))
        ax.set_yticks([.03, .1, .3, 1], ['0.03', '0.1', '0.3', '1'])
        ax.grid(color='0.92')
        ax.set_axisbelow(True)
    axes[0, 0].set_ylabel('total link length, final / as built')
    axes[0, -1].legend(fontsize=7, loc='lower left')
    fig.tight_layout()
    fig.savefig(args.out, dpi=130)
    print(f'\nWrote {args.out}')


if __name__ == '__main__':
    main()
