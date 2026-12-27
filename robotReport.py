"""Tables and figures of robotStudy.py's results.

    .venv/bin/python robotReport.py hexapod|front|configurations [--out DIR] [--chosen CCCCCC ...]

hexapod         DIR/hexapod.png: start and results
front           DIR/front.png: the 64 PUMA layouts, workspace coverage (coverage.json) against length: the
                shorter valid result of the two strategies from the gimbal construction (layouts.jsonl),
                also from the progressive designs (progressive.jsonl), and those designs' own lengths,
                which ignore collisions (progressive.json)
configurations  DIR/configurations.png: validity, length, time and held-out configurations against the
                number of configurations optimized for (starts that collide counted apart)"""
import argparse, json, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from robotStudy import STRATEGIES, load, valid

COLOR = dict(adaptive='#2a78d6', staged='#eb6834')
TOOL = 2.                       # the tool's link: in every result, not in progressive.json


def paretoFront(points):
    """Names of {name: (coverage, length)} that no other beats: more coverage, less length."""
    names, best = [], np.inf
    for n in sorted(points, key=lambda n: (-points[n][0], points[n][1])):
        if points[n][1] < best - 1e-9:
            names.append(n)
            best = points[n][1]
    return names


def readJson(out, name):
    with open(os.path.join(out, name)) as f:
        return json.load(f)


def frontData(out, name='layouts.jsonl'):
    """(coverage, {layout: {strategy: result}}, {layout: (coverage, length)} of the best valid results)"""
    coverage = readJson(out, 'coverage.json')['coverage']
    R = {}
    for r in load(os.path.join(out, name)):
        if 'error' not in r:
            R.setdefault(r['design'], {})[r['strategy']] = r
    best = {}
    for l, rs in R.items():
        ok = [r['links'] for r in rs.values() if valid(r)]
        if ok:
            best[l] = (coverage[l], min(ok))
    return coverage, R, best


def reportFront(out, chosen):
    coverage, R, best = frontData(out)
    ideal = {l: (coverage[l], d['length'] + TOOL) for l, d in readJson(out, 'progressive.json').items()}
    _, P, fromProgressive = frontData(out, 'progressive.jsonl')
    both = {l: min((x[l] for x in (best, fromProgressive) if l in x), key=lambda p: p[1]) for l in best}
    front, idealFront, bothFront = paretoFront(best), paretoFront(ideal), paretoFront(both)
    free = [l for l in P if not sum(P[l]['staged']['startCollisions'])]
    for name, group in (('without collisions', free), ('with collisions', [l for l in P if l not in free])):
        done = [l for l in group if l in fromProgressive]
        ratio = np.array([fromProgressive[l][1] / best[l][1] for l in done])
        print(f"progressive designs {name}: {len(group)}, a valid result from {len(done)}; length against the gimbal start's: total "
              f"{sum(fromProgressive[l][1] for l in done) / sum(best[l][1] for l in done):.3f}, median {np.median(ratio):.3f}, "
              f"shorter by >1% {np.sum(ratio < .99)}, longer {np.sum(ratio > 1.01)}")
    for s in STRATEGIES:
        rs = [R[l][s] for l in R if s in R[l]]
        ok = [r for r in rs if valid(r)]
        print(f"{s}: {len(ok)}/{len(rs)} valid, {sum(r['converged'] for r in ok)} converged, length median "
              f"{np.median([r['links'] for r in ok]):.1f} ({min(r['links'] for r in ok):.1f}-{max(r['links'] for r in ok):.1f}), "
              f"{sum(r['seconds'] for r in rs) / 60:.0f} min in all")
    pairs = [(R[l]['staged']['links'], R[l]['adaptive']['links']) for l in R if len(R[l]) == 2 and all(valid(r) for r in R[l].values())]
    ratio = np.array([a / b for a, b in pairs])
    print(f'staged / adaptive: median {np.median(ratio):.3f}, total {sum(a for a, _ in pairs) / sum(b for _, b in pairs):.3f}, '
          f'staged shorter by >1% {np.sum(ratio < .99)}, longer by >1% {np.sum(ratio > 1.01)}')
    print('\n| layout | coverage | adaptive | staged | from the progressive design | that design (no collisions considered) | |\n|---|---|---|---|---|---|---|')
    for l in sorted(both, key=lambda l: both[l][1]):
        cell = lambda s: '' if s not in R[l] else f"{R[l][s]['links']:.2f}" + ('' if valid(R[l][s]) else ' *') if 'links' in R[l][s] else 'timeout'
        print(f"| {l} | {coverage[l]:.3f} | {cell('adaptive')} | {cell('staged')} | "
              + (f'{fromProgressive[l][1]:.2f}' if l in fromProgressive else '') + ('' if l in free else ' (start collides)') + f" | {ideal[l][1]:.2f} | "
              + ', '.join(['front'] * (l in bothFront) + ['gimbal-start front'] * (l in front)) + ' |')
    common = [l for l in best]
    rank = lambda d: np.argsort(np.argsort([d[l][1] for l in common]))
    print('rank correlation, optimized against progressive lengths:', round(float(np.corrcoef(rank(best), rank(ideal))[0, 1]), 2))
    fig, ax = plt.subplots(figsize=(9, 6))
    for points, names, color, label in ((ideal, idealFront, '0.6', 'progressive (length alone, no collisions)'),
                                        (best, front, COLOR['adaptive'], 'optimized from the gimbal construction, valid'),
                                        (fromProgressive, bothFront, '#1baf7a', 'optimized from the progressive design, valid (line: best of both)')):
        ax.plot(*zip(*[points[l] for l in points]), 'o', color=color, ms=5, alpha=.55, label=label, mew=0)
        line = both if names is bothFront else points
        ax.plot(*zip(*[line[l] for l in names]), '-', color=color, lw=1.8)
    for l, p in [(l, best[l]) for l in front] + [(l, both[l]) for l in bothFront if both[l] != best[l]]:
        ax.annotate(l, p, xytext=(5, -10), textcoords='offset points', fontsize=8)
    for l in chosen or []:
        ax.plot(*best[l], 'o', ms=12, mfc='none', mec=COLOR['staged'], mew=2, label='chosen' if l == chosen[0] else None)
    ax.set_xlabel('workspace coverage: share of sampled poses within the joint limits')
    ax.set_ylabel('total link length (r)')
    ax.set_ylim(0)
    ax.grid(color='0.92')
    ax.legend(frameon=False, loc='lower right')
    ax.set_title('PUMA arm: the 64 choices of transverse (T) and coaxial (C) joints; lines: Pareto fronts', fontsize=11)
    save(fig, out, 'front.png')


def save(fig, out, name):
    fig.tight_layout()
    fig.savefig(os.path.join(out, name), dpi=140)
    print('Wrote', os.path.join(out, name))


def drawTrees(entries, out, name, columns=3):
    """entries: (title, tree or its file, configuration or None)"""
    import copy
    from KinematicTree import loadKinematicTree
    rows = -(-len(entries) // columns)
    fig = plt.figure(figsize=(5 * columns, 5.4 * rows))
    for i, (title, tree, configuration) in enumerate(entries):
        tree = copy.deepcopy(loadKinematicTree(tree) if isinstance(tree, str) else tree)
        if configuration is not None:
            tree.setConfiguration(list(configuration))
        ax = fig.add_subplot(rows, columns, i + 1, projection='3d')
        tree.addToPlot(ax, showLinkPoses=False, showJointPoses=False, showLinkPath=False)
        ax.set_aspect('equal')
        ax.text2D(.5, .93, title, transform=ax.transAxes, ha='center', fontsize=11)
        ax.tick_params(labelsize=7)
    save(fig, out, name)
    plt.close(fig)


def reportHexapod(out):
    R = {r['strategy']: r for r in load(os.path.join(out, 'hexapod.jsonl')) if 'links' in r}
    for s, r in R.items():
        print(f"{s}: {r['start']:.1f} -> {r['links']:.3f} r, {'valid' if valid(r) else 'INVALID'}, {r['message']}, used {r['used']}, "
              f"fallback {r['fallback']}, {r['seconds']:.0f} s, node error {r['condition']:.1e}, clearance {r['minFlatClearance']:.1e}, "
              f"worst overlap in the run {r['worstOverlap']}")
    drawTrees([(f"start, {next(iter(R.values()))['start']:.0f} r", os.path.join(out, 'trees', 'hexapod_start.tree'), None)]
              + [(f"'{s}', {r['links']:.1f} r", os.path.join(out, 'trees', f'hexapod_{s}.tree'), None) for s, r in sorted(R.items())],
              out, 'hexapod.png')


def reportConfigurations(out):
    R = [r for r in load(os.path.join(out, 'configurations.jsonl')) if 'error' not in r]
    chosen = list(readJson(out, 'configurations.json'))
    startOf = lambda r: 'progressive' if r.get('progressive') else 'gimbal'
    neutral = {(r['design'], startOf(r), r['strategy']): r for name in ('layouts.jsonl', 'progressive.jsonl')
               for r in load(os.path.join(out, name)) if 'links' in r}
    coverage = readJson(out, 'coverage.json')['coverage']
    collided = [r for r in R if sum(r.get('startCollisions', [0]))]
    print(f"{len(R)} runs; starts that collide in a given configuration: {len(collided)} (apart, below)")
    for s in STRATEGIES:
        g = [r for r in collided if r['strategy'] == s]
        if g:
            print(f"  {s}: a valid result from {sum(map(valid, g))} of {len(g)}")
    R = [r for r in R if not sum(r.get('startCollisions', [0]))]
    print('\n| layout (coverage) | start | strategy | n | valid | converged | timeouts | length, median (range) | minutes, median | '
          'held out free: shared / own |\n|' + '---|' * 10)
    curves = {}
    columns = [(l, k) for l in chosen for k in ('gimbal', 'progressive') if any(r['design'] == l and startOf(r) == k for r in R)]
    for l, k in columns:
        for s in STRATEGIES:
            for n in sorted({0} | {r['n'] for r in R}):
                g = ([neutral[l, k, s]] if n == 0 and (l, k, s) in neutral else
                     [r for r in R if (r['design'], startOf(r), r['strategy'], r['n']) == (l, k, s, n)])
                if not g:
                    continue
                ok = [r for r in g if valid(r)]
                held = [np.array(r['heldOut']) == 0 for r in ok if 'heldOut' in r]
                half = len(held[0]) // 2 if held else 0
                shared, own = (np.mean([h[:half].mean() for h in held]), np.mean([h[half:].mean() for h in held])) if held else (np.nan, np.nan)
                lengths = [r['links'] for r in ok]
                minutes = np.median([r.get('seconds', r.get('timeout')) / 60 for r in g])
                print(f"| {l} ({coverage[l]:.2f}) | {k} | {s} | {n} | {len(ok)}/{len(g)} | {sum(r['converged'] for r in ok)} | {sum('timeout' in r for r in g)} | "
                      + (f"{np.median(lengths):.1f} ({min(lengths):.1f}-{max(lengths):.1f})" if ok else '') + f" | {minutes:.1f} | "
                      + (f"{shared:.0%} / {own:.0%}" if held else '') + ' |')
                if ok:
                    curves.setdefault((l, k, s), []).append((n, np.median(lengths), minutes, shared, own))
    sizes = sorted({r['n'] for r in R})
    fig, axes = plt.subplots(3, len(columns), figsize=(3.3 * len(columns) + .5, 8.5), sharex=True, sharey='row', squeeze=False)
    for j, (l, k) in enumerate(columns):
        for s in STRATEGIES:
            if (l, k, s) not in curves:
                continue
            c = np.array(curves[l, k, s])
            x = np.maximum(c[:, 0], .4)             # (neutral only, drawn at 0.4)
            axes[0, j].plot(x, c[:, 1], 'o-', color=COLOR[s], label=s)
            axes[1, j].plot(x, c[:, 2], 'o-', color=COLOR[s])
            axes[2, j].plot(x, 100 * c[:, 4], 'o-', color=COLOR[s], label='own workspace')
            axes[2, j].plot(x, 100 * c[:, 3], 'o:', color=COLOR[s], mfc='white', label='shared poses')
        axes[0, j].set_title(f'{l}, {k} start\ncoverage {coverage[l]:.0%}', fontsize=10)
        axes[2, j].set_xscale('log')
        axes[2, j].minorticks_off()
        axes[2, j].set_xticks([.4] + sizes, ['neutral'] + [str(n) for n in sizes], fontsize=8)
        axes[2, j].set_xlabel('sampled configurations')
        axes[1, j].set_yscale('log')
        for ax in axes[:, j]:
            ax.grid(color='0.92')
    axes[0, 0].set_ylim(0)
    axes[2, 0].set_ylim(0, 102)
    axes[0, 0].set_ylabel('length, median (r)')
    axes[1, 0].set_ylabel('time, median (min)')
    axes[2, 0].set_ylabel('unseen configurations\nwithout collisions (%)')
    axes[0, 0].legend(frameon=False)
    axes[2, 0].legend(frameon=False, fontsize=7)
    save(fig, out, 'configurations.png')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('what', choices=['hexapod', 'front', 'configurations'])
    p.add_argument('--out', default='save/overnight/2026-12-27/robots')
    p.add_argument('--chosen', nargs='+')
    args = p.parse_args()
    if args.what == 'hexapod':
        reportHexapod(args.out)
    elif args.what == 'front':
        reportFront(args.out, args.chosen)
    else:
        reportConfigurations(args.out)
