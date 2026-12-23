"""
Round against flat end caps in whole optimization runs: two result folders of
benchmarkCollisionAvoidance.py (same trees and defaults, one with --flat-ends).

Usage:
    python compareEndCaps.py ROUND_DIR FLAT_DIR [--workers 4] [--out DIR]

For every flat result it checks validity on the saved tree, rebuilt as a KinematicTree:
node condition error, KinematicTree's collisions (both from results.jsonl), and the
smallest exact flat-ended clearance over every pair in every configuration
(test_tubeClearance.exactFlatMeasure on the pairs TreeClearance puts within 0.01 r of
contact, or on the closest one).  Writes OUT/endCaps.png and OUT/endCaps.md (default OUT:
FLAT_DIR's parent).
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

import argparse
import copy
import json
import multiprocessing
import warnings

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

VARIANTS = ['twoStage', 'direct', 'periodic', 'auto']
CONDITION_TOL = 1e-4


def results(directory):
    with open(os.path.join(directory, 'results.jsonl')) as f:
        return {r['label']: r for r in map(json.loads, filter(str.strip, f)) if 'error' not in r}


def smallestFlatClearance(job):
    """(label, variant, smallest exact flat-ended clearance in r) of a saved result."""
    directory, label, variant = job
    from plotFlatEndAccuracy import load
    from test_tubeClearance import exactFlatMeasure
    from tubeClearance import buildTreeClearance, checkedPairs
    warnings.simplefilter('ignore')
    tree, configurations = load(os.path.join(directory, 'trees', f"{label}_{variant}.tree"), None)
    clearance, _, pairs = buildTreeClearance(tree, configurations, spacing=tree.r / 20, flatEnds=True)
    values = clearance.evaluate().clearance
    check = values < 0.01 * tree.r
    check[np.unravel_index(np.argmin(values), values.shape)] = True
    smallest = np.inf
    for c, configuration in enumerate(configurations):
        if check[c].any():
            moved = copy.deepcopy(tree)
            moved.setConfiguration(list(configuration))
            candidates = checkedPairs(moved, pairs)
            for p in np.nonzero(check[c])[0]:
                smallest = min(smallest, exactFlatMeasure(*candidates[p][2:5]) / tree.r)
    return label, variant, float(smallest)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('round')
    parser.add_argument('flat')
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--out')
    args = parser.parse_args()
    out = args.out or os.path.dirname(os.path.normpath(args.flat))
    rnd, flat = results(args.round), results(args.flat)
    labels = sorted(set(rnd) & set(flat), key=lambda s: int(s[4:].split('_')[0]))
    jobs = [(args.flat, label, v) for label in labels for v in VARIANTS if v != 'auto']
    with multiprocessing.get_context('fork').Pool(args.workers) as pool:
        exact = {(label, v): value for label, v, value in pool.imap_unordered(smallestFlatClearance, jobs)}
    for label in labels:
        exact[(label, 'auto')] = exact[(label, flat[label]['auto']['strategy'])]

    from KinematicTree import KinematicTree
    tolerance = KinematicTree.CONTACT_TOLERANCE

    def valid(m, clearance=None):
        return (m['condition'] < CONDITION_TOL and not any(m['collisions'])
                and (clearance is None or clearance > -tolerance))
    ok = {(e, l, v): valid(d[l][v], exact[(l, v)] if e == 'flat' else None)
          for e, d in (('round', rnd), ('flat', flat)) for l in labels for v in VARIANTS}
    lines = [f"# Round ({args.round}) against flat ({args.flat}) end caps, {len(labels)} trees", "",
             "Valid: node condition error < 1e-4, no KinematicTree collision in any configuration and, for flat ends, "
             f"exact flat-ended clearance > -{tolerance:g} r.  Shorter / longer: by more than 0.01, where both are valid.", "",
             "| strategy | valid, round | valid, flat | flat shorter | same | flat longer | total length, both valid (round / flat) "
             "| time ratio, median (max) | smallest exact flat clearance of valid results |", "|---|---|---|---|---|---|---|---|---|"]
    for v in VARIANTS:
        both = [l for l in labels if ok['round', l, v] and ok['flat', l, v]]
        d = np.array([flat[l][v]['links'] - rnd[l][v]['links'] for l in both])
        ratio = np.array([flat[l][v]['seconds'] / rnd[l][v]['seconds'] for l in labels])
        lines.append(f"| {v} | {sum(ok['round', l, v] for l in labels)} | {sum(ok['flat', l, v] for l in labels)} | {np.sum(d < -0.01)} "
                     f"| {np.sum(np.abs(d) <= 0.01)} | {np.sum(d > 0.01)} | {sum(rnd[l][v]['links'] for l in both):.2f} / "
                     f"{sum(flat[l][v]['links'] for l in both):.2f} | {np.median(ratio):.2f} ({ratio.max():.2f}) | "
                     f"{min(exact[(l, v)] for l in labels if ok['flat', l, v]):.1e} r |")
    lines += ["", "Link lengths (length only; then round / flat; ! invalid) and the exact smallest flat clearance of flat auto:", "",
              "| tree | length only | two-stage | direct | periodic | auto | flat auto: strategy, clearance | auto time (s) |",
              "|---|---|---|---|---|---|---|---|"]

    def cell(l, v):
        return ' / '.join(f"{d[l][v]['links']:.2f}{'' if ok[e, l, v] else '!'}" for e, d in (('round', rnd), ('flat', flat)))
    for l in labels:
        short = flat[l]['lengthOnly']
        lines.append(f"| {l} | {short['links']:.2f}{'' if valid(short) else '!'} | " + ' | '.join(cell(l, v) for v in VARIANTS)
                     + f" | {flat[l]['auto']['strategy']}, {exact[(l, 'auto')]:+.1e} r | {rnd[l]['auto']['seconds']:.0f} / {flat[l]['auto']['seconds']:.0f} |")
    gaveUp = {e: [l for l in labels if not d[l]['twoStage']['converged']] for e, d in (('round', rnd), ('flat', flat))}
    lines += ["", f"Two-stage gave up: round {len(gaveUp['round'])} ({', '.join(gaveUp['round'])}); "
              f"flat {len(gaveUp['flat'])} ({', '.join(gaveUp['flat'])})."]
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, 'endCaps.md'), 'w') as f:
        f.write('\n'.join(lines) + '\n')
    print('\n'.join(lines))

    fig, axes = plt.subplots(3, 1, figsize=(max(9, 0.5 * len(labels)), 10), sharex=True)
    x = np.arange(len(labels))
    for ax, v in zip(axes[:2], ('twoStage', 'auto')):
        ax.plot(x, [flat[l]['lengthOnly']['links'] for l in labels], '_', color='0.4', markersize=16, label='length only (may collide)')
        for e, d, dx, color in (('round', rnd, -0.13, 'C1'), ('flat', flat, 0.13, 'C0')):
            y = np.array([d[l][v]['links'] for l in labels])
            good = np.array([ok[e, l, v] for l in labels])
            ax.plot(x[good] + dx, y[good], 'o', color=color, markersize=6, label=f'{e} ends')
            ax.plot(x[~good] + dx, y[~good], 'x', color=color, markersize=7, label=f'{e} ends, invalid')
        ax.set(ylabel='link length', title=f'{v}: link length', ylim=(0, None))
        ax.legend(fontsize=8, ncol=5)
        ax.grid(axis='y', alpha=0.3)
    ax = axes[2]
    for e, d, dx, color in (('round', rnd, -0.2, 'C1'), ('flat', flat, 0.2, 'C0')):
        ax.bar(x + dx, [d[l]['auto']['seconds'] for l in labels], 0.4, color=color, label=f'{e} ends')
    ax.set(ylabel='seconds', title='auto: time', yscale='log')
    ax.legend(fontsize=8)
    ax.set_xticks(x, [l.replace('joints', '') for l in labels], rotation=60, ha='right', fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'endCaps.png'), dpi=120)
    print(f"Wrote {os.path.join(out, 'endCaps.png')} and endCaps.md")


if __name__ == '__main__':
    main()
