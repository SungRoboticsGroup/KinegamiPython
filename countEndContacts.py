"""How many of a benchmark's contacts would trueDistance=True relax?

On the saved trees of a flat-ended benchmark (benchmarkCollisionAvoidance.py),
in every configuration: the active pairs (flatEnds clearance within 0.005 r of
contact) and those near contact (-0.05 r to 0.1 r), and how many of each the
true distance puts more than 1e-3 r further apart.  Prints totals per
strategy and the trees with a relaxed active pair.

    python countEndContacts.py [save/flatEnds/benchmark] [--strategies twoStage always]

(always was direct before 2026-12-23; folders from then have *_direct.tree.)
"""
import argparse
import glob
import os
import warnings
from multiprocessing import get_context

import numpy as np

ACTIVE, NEAR, RELAXED = 0.005, (-0.05, 0.1), 1e-3        # in radii


def count(path):
    from plotFlatEndAccuracy import load
    from tubeClearance import buildTreeClearance
    warnings.simplefilter('ignore')
    tree, configurations = load(path, None)
    flat, true = (buildTreeClearance(tree, configurations, flatEnds=True, trueDistance=t)[0].evaluate().clearance / tree.r
                  for t in (False, True))
    measured = np.isfinite(flat)
    gain = np.where(measured, true, 0) - np.where(measured, flat, 0)
    active = np.abs(flat) < ACTIVE
    near = (flat > NEAR[0]) & (flat < NEAR[1])
    return (os.path.basename(path)[:-len('.tree')], int(active.sum()), int((active & (gain > RELAXED)).sum()),
            int(near.sum()), int((near & (gain > RELAXED)).sum()))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('directory', nargs='?', default='save/flatEnds/benchmark')
    parser.add_argument('--strategies', nargs='+', default=['twoStage', 'always'])
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    for strategy in args.strategies:
        paths = sorted(glob.glob(os.path.join(args.directory, 'trees', f"*_{strategy}.tree")))
        if not paths and strategy == 'always':      # saved before 2026-12-23
            paths = sorted(glob.glob(os.path.join(args.directory, 'trees', "*_direct.tree")))
        with get_context('fork').Pool(args.workers) as pool:
            rows = pool.map(count, paths, chunksize=1)
        active, relaxed, near, nearRelaxed = (sum(r[i] for r in rows) for i in range(1, 5))
        print(f"{strategy}: {len(rows)} trees; active pairs {active}, relaxed {relaxed}; near {near}, relaxed {nearRelaxed}")
        for r in rows:
            if r[2]:
                print(f"  {r[0]}: {r[2]} of {r[1]} active pairs relaxed")


if __name__ == '__main__':
    main()
