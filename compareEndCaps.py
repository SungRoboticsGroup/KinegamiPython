"""
Two ways to measure clearance in whole optimization runs, from two result folders of
benchmarkCollisionAvoidance.py on the same trees: round (--round-ends) against flat end
caps, or flat ends against --true-distance.

Usage:
    python compareEndCaps.py ROUND_DIR FLAT_DIR [--workers 4] [--out DIR]
    python compareEndCaps.py FLAT_DIR TRUE_DIR --names flat true --name trueDistance

For every result of the second folder it checks validity on the saved tree, rebuilt as a KinematicTree:
node condition error, KinematicTree's collisions (both from results.jsonl), and the
smallest exact clearance over every pair in every configuration, by the measure it was
optimized with (test_tubeClearance.smallestFlatClearances, or smallestTrueClearances for
--true-distance results).  Writes OUT/NAME.png and OUT/NAME.md (default OUT: the second
folder's parent; NAME: endCaps).
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

import argparse
import json
import multiprocessing
import warnings

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

VARIANTS = ['twoStage', 'always', 'adaptive', 'staged']
CONDITION_TOL = 1e-4


def results(directory):
    from benchmarkCollisionAvoidance import legacyNames     # results from before 2026-12-23
    with open(os.path.join(directory, 'results.jsonl')) as f:
        return {r['label']: r for r in map(legacyNames, map(json.loads, filter(str.strip, f))) if 'error' not in r}


def smallestClearance(job):
    """(label, variant, smallest exact clearance in r) of a saved result: flat-ended, or the true distance."""
    directory, label, variant, true = job
    from plotFlatEndAccuracy import load
    from test_tubeClearance import smallestFlatClearances, smallestTrueClearances
    warnings.simplefilter('ignore')
    from benchmarkCollisionAvoidance import LEGACY
    path = os.path.join(directory, 'trees', f"{label}_{variant}.tree")
    if not os.path.exists(path):                    # saved under the name of before 2026-12-23
        old = {new: old for old, new in LEGACY.items()}.get(variant, variant)
        path = os.path.join(directory, 'trees', f"{label}_{old}.tree")
    tree, configurations = load(path, None)
    smallest = (smallestTrueClearances if true else smallestFlatClearances)(tree, configurations).min() / tree.r
    return label, variant, float(smallest)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('round')
    parser.add_argument('flat')
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--out')
    parser.add_argument('--names', nargs=2, default=['round', 'flat'], help='what to call the two')
    parser.add_argument('--name', default='endCaps', help='of the output files')
    args = parser.parse_args()
    out = args.out or os.path.dirname(os.path.normpath(args.flat))
    one, two = args.names
    rnd, flat = results(args.round), results(args.flat)
    labels = sorted(set(rnd) & set(flat), key=lambda s: int(s[4:].split('_')[0]))
    jobs = [(args.flat, label, v, flat[label].get('trueDistance', False)) for label in labels for v in VARIANTS if v != 'staged']
    with multiprocessing.get_context('fork').Pool(args.workers) as pool:
        exact = {(label, v): value for label, v, value in pool.imap_unordered(smallestClearance, jobs)}
    for label in labels:
        exact[(label, 'staged')] = exact[(label, flat[label]['staged']['strategy'])]

    from KinematicTree import KinematicTree
    tolerance = KinematicTree.CONTACT_TOLERANCE

    def valid(m, clearance=None):
        return (m['condition'] < CONDITION_TOL and not any(m['collisions'])
                and (clearance is None or clearance > -tolerance))
    ok = {(e, l, v): valid(d[l][v], exact[(l, v)] if e == two else None)
          for e, d in ((one, rnd), (two, flat)) for l in labels for v in VARIANTS}
    lines = [f"# Clearance: {one} ({args.round}) against {two} ({args.flat}), {len(labels)} trees", "",
             f"Valid: node condition error < 1e-4, no KinematicTree collision in any configuration and, for {two}, "
             f"exact clearance > -{tolerance:g} r.  Shorter / longer: by more than 0.01, where both are valid.", "",
             f"| strategy | valid, {one} | valid, {two} | {two} shorter | same | {two} longer | total length, both valid ({one} / {two}) "
             f"| time ratio, median (max) | smallest exact clearance of valid {two} results |", "|---|---|---|---|---|---|---|---|---|"]
    for v in VARIANTS:
        both = [l for l in labels if ok[one, l, v] and ok[two, l, v]]
        d = np.array([flat[l][v]['links'] - rnd[l][v]['links'] for l in both])
        ratio = np.array([flat[l][v]['seconds'] / rnd[l][v]['seconds'] for l in labels])
        lines.append(f"| {v} | {sum(ok[one, l, v] for l in labels)} | {sum(ok[two, l, v] for l in labels)} | {np.sum(d < -0.01)} "
                     f"| {np.sum(np.abs(d) <= 0.01)} | {np.sum(d > 0.01)} | {sum(rnd[l][v]['links'] for l in both):.2f} / "
                     f"{sum(flat[l][v]['links'] for l in both):.2f} | {np.median(ratio):.2f} ({ratio.max():.2f}) | "
                     f"{min(exact[(l, v)] for l in labels if ok[two, l, v]):.1e} r |")
    lines += ["", f"Link lengths (length only; then {one} / {two}; ! invalid) and the exact smallest clearance of {two} staged:", "",
              f"| tree | length only | two-stage | always | adaptive | staged | {two} staged: strategy, clearance | staged time (s) |",
              "|---|---|---|---|---|---|---|---|"]

    def cell(l, v):
        return ' / '.join(f"{d[l][v]['links']:.2f}{'' if ok[e, l, v] else '!'}" for e, d in ((one, rnd), (two, flat)))
    for l in labels:
        short = flat[l]['never']
        lines.append(f"| {l} | {short['links']:.2f}{'' if valid(short) else '!'} | " + ' | '.join(cell(l, v) for v in VARIANTS)
                     + f" | {flat[l]['staged']['strategy']}, {exact[(l, 'staged')]:+.1e} r | {rnd[l]['staged']['seconds']:.0f} / {flat[l]['staged']['seconds']:.0f} |")
    gaveUp = {e: [l for l in labels if not d[l]['twoStage']['converged']] for e, d in ((one, rnd), (two, flat))}
    lines += ["", f"Two-stage gave up: {one} {len(gaveUp[one])} ({', '.join(gaveUp[one])}); "
              f"{two} {len(gaveUp[two])} ({', '.join(gaveUp[two])})."]
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, f'{args.name}.md'), 'w') as f:
        f.write('\n'.join(lines) + '\n')
    print('\n'.join(lines))

    fig, axes = plt.subplots(3, 1, figsize=(max(9, 0.5 * len(labels)), 10), sharex=True)
    x = np.arange(len(labels))
    for ax, v in zip(axes[:2], ('twoStage', 'staged')):
        ax.plot(x, [flat[l]['never']['links'] for l in labels], '_', color='0.4', markersize=16, label='length only (may collide)')
        for e, d, dx, color in ((one, rnd, -0.13, 'C1'), (two, flat, 0.13, 'C0')):
            y = np.array([d[l][v]['links'] for l in labels])
            good = np.array([ok[e, l, v] for l in labels])
            ax.plot(x[good] + dx, y[good], 'o', color=color, markersize=6, label=e)
            ax.plot(x[~good] + dx, y[~good], 'x', color=color, markersize=7, label=f'{e}, invalid')
        ax.set(ylabel='link length', title=f'{v}: link length', ylim=(0, None))
        ax.legend(fontsize=8, ncol=5)
        ax.grid(axis='y', alpha=0.3)
    ax = axes[2]
    for e, d, dx, color in ((one, rnd, -0.2, 'C1'), (two, flat, 0.2, 'C0')):
        ax.bar(x + dx, [d[l]['staged']['seconds'] for l in labels], 0.4, color=color, label=e)
    ax.set(ylabel='seconds', title='staged: time', yscale='log')
    ax.legend(fontsize=8)
    ax.set_xticks(x, [l.replace('joints', '') for l in labels], rotation=60, ha='right', fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(out, f'{args.name}.png'), dpi=120)
    print(f"Wrote {os.path.join(out, f'{args.name}.png')} and {args.name}.md")


if __name__ == '__main__':
    main()
