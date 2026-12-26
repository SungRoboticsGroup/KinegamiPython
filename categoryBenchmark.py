"""The test categories of testCases.py, each on its own: how many runs are valid
and converge, and how much shorter the designs get.

    .venv/bin/python categoryBenchmark.py DIR [DIR ...] [--out FILE.png]

Reads adaptiveSpeedStudy.py outputs, one DIR per category (DIR's last part, or
allChains: seeds 300-339 are the gimbalChain cases), with variant 'spots'
(the default 'adaptive').  Valid and invalid cases are never pooled.  For the
valid categories the result must be valid; for 'invalid' that is a repair, which
nothing promises.

    ... categoryBenchmark.py DIR [DIR ...] --against stagedSpots [--out FILE.png]

compares that variant with 'spots' instead, from the same starts: where each
result is valid, length and time per case, and how that variant found it."""
import argparse
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

import testCases
from adaptiveSpeedStudy import load
from keepValidStudy import validResult


def against(folders, other, out):
    fig, axes = plt.subplots(1, len(folders), figsize=(3.1 * len(folders) + .5, 4.2), sharey=True, squeeze=False)
    print(f"| category | pairs | valid, {other} / spots | converged | length {other} / spots: median (range) | in total | "
          "shorter by over 1% | longer by over 1% | time, total | time, median | found by |\n|" + '---|' * 11)
    details = []
    for ax, folder in zip(axes[0], folders):
        category = os.path.basename(folder.rstrip('/'))
        R = {(r['label'], r['variant']): r for r in load(folder) if 'error' not in r}
        names = sorted(n for n, v in R if v == other and (n, 'spots') in R)
        P = [(R[n, other], R[n, 'spots']) for n in names]
        both = [(a, b) for a, b in P if validResult(a) and validResult(b)]
        if not both:
            print(f'| {category} | {len(P)} | no valid pair yet |')
            continue
        ratio = np.array([a['links'] / b['links'] for a, b in both])
        ended = [(a, b) for a, b in P if 'timeout' not in a and 'timeout' not in b]
        time = np.array([[a['seconds'], b['seconds']] for a, b in ended])
        found = {}
        for a, _ in ended:
            found[a['strategy']] = found.get(a['strategy'], 0) + 1
        print(f"| {category} | {len(P)} | {sum(validResult(a) for a, _ in P)} / {sum(validResult(b) for _, b in P)} | "
              f"{sum(a.get('converged', False) for a, _ in P)} / {sum(b.get('converged', False) for _, b in P)} | "
              f"{np.median(ratio):.3f} ({ratio.min():.2f}-{ratio.max():.2f}) | {sum(a['links'] for a, _ in both) / sum(b['links'] for _, b in both):.3f} | "
              f"{(ratio < .99).sum()} | {(ratio > 1.01).sum()} | {time[:, 0].sum() / time[:, 1].sum():.2f}x | {np.median(time[:, 0] / time[:, 1]):.2f}x | "
              f"{', '.join(f'{k} {v}' for k, v in sorted(found.items()))} |")
        details += [f"{a['label']}: {b['links']:.1f} -> {a['links']:.1f} ({a['links'] / b['links'] - 1:+.0%}), {b['seconds']:.0f} -> {a['seconds']:.0f} s, {a['strategy']}"
                    for a, b in both if abs(a['links'] / b['links'] - 1) > .1]
        details += [f"{a['label']} {a['variant']}: " + ('did not end' if 'timeout' in a else 'not valid' if not validResult(a) else 'not converged: ' + a['message'])
                    for pair in P for a in pair if not (validResult(a) and a['converged'])]
        ax.axhline(1, color='0.5', lw=1)
        for i, strategy in enumerate(sorted(found)):
            chosen = [k for k, (a, _) in enumerate(both) if a['strategy'] == strategy]
            ax.plot([both[k][0]['seconds'] / both[k][1]['seconds'] for k in chosen], ratio[chosen], 'o', ms=5, alpha=.8,
                    color={'lengthOnly': 'C2', 'twoStage': 'C0', 'adaptive': 'C1'}.get(strategy, 'C3'), label=strategy)
        ax.set(title=f'{category}\n{(ratio < .99).sum()} shorter, {(ratio > 1.01).sum()} longer (by over 1%)', xscale='log', yscale='log',
               xlabel=f'time, {other} / adaptive')
        ax.set_yticks([.25, .5, 1, 2, 4], ['0.25', '0.5', '1', '2', '4'])
        ax.minorticks_off()
        ax.grid(color='0.92')
        ax.set_axisbelow(True)
        ax.legend(fontsize=7, title='found by', title_fontsize=7)
    axes[0, 0].set_ylabel(f'link length, {other} / adaptive')
    fig.tight_layout()
    fig.savefig(out, dpi=130)
    print('\nOver 10% apart, and results not valid or not converged:\n' + '\n'.join(details) + f'\n\nWrote {out}')


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('folders', nargs='+')
    p.add_argument('--out', default='save/categoryBenchmark.png')
    p.add_argument('--against', help='compare this variant with spots')
    args = p.parse_args()
    if args.against:
        return against(args.folders, args.against, args.out)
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
