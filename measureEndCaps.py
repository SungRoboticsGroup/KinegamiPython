"""
How often round end caps decide the contacts of collision-avoiding results.

Usage:
    python measureEndCaps.py [directory ...]

For every <label>_<variant>.tree (variants other than never, or lengthOnly) with a
<label>_configs.json next to it (as compareCollisionAvoidance.py and
benchmarkCollisionAvoidance.py save them), finds the pairs at contact (round-ended
clearance below margin + 1e-3 r, margin 1e-3 r) in every configuration, and for each
whether a closest point lies at a physical end of its part (not where a path window
cuts it) with the other part beyond that end's plane (n . t_out > 1e-3, t_out the
outward tangent): there the clearance is set by the round cap, which a flat end does
not have, so treating ends as flat would loosen that contact.

Prints a table per tree and totals, and writes save/overnight/endCaps.json.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

import glob
import json
import sys

import numpy as np

from KinematicTree import loadKinematicTree
from tubeClearance import buildTreeClearance

CONTACT = 2e-3          # clearance below this (in r) counts as contact (margin 1e-3 r + 1e-3 r)


def capContacts(tree, configurations):
    clearance, model, pairs = buildTreeClearance(tree, configurations)
    result = clearance.evaluate()
    points = clearance.samplePoints(byObject=True)
    contacts, caps, labels = 0, 0, []
    for c in range(len(configurations)):
        for p in np.nonzero(result.clearance[c] < CONTACT * tree.r)[0]:
            contacts += 1
            a, b = clearance.pairs[p]
            pa, pb = result.pointsA[c, p], result.pointsB[c, p]
            n = pb - pa
            n /= max(np.linalg.norm(n), 1e-300)
            capped = False
            for obj, mine, towardOther in ((a, pa, n), (b, pb, -n)):
                line = points[c][obj]
                if len(line) < 2:
                    continue
                for end, inner in ((line[0], line[1]), (line[-1], line[-2])):
                    if np.linalg.norm(mine - end) < 1e-6:
                        out = end - inner
                        out /= max(np.linalg.norm(out), 1e-300)
                        if out @ towardOther > 1e-3:
                            capped = True
            if capped:
                caps += 1
                labels.append(f"config {c}: {clearance.pairLabels[p]} ({result.clearance[c, p]:+.1e})")
    return contacts, caps, labels


def main():
    directories = sys.argv[1:] or [os.path.join('save', 'collisionAvoidance', 'compare'),
                                   os.path.join('save', 'overnight', 'benchmark', 'trees')]
    rows, totals = [], [0, 0, 0]
    for directory in directories:
        for path in sorted(glob.glob(os.path.join(directory, '*.tree'))):
            name = os.path.basename(path)[:-5]
            label, variant = name.rsplit('_', 1)
            configsPath = os.path.join(directory, f"{label}_configs.json")
            if variant in ('never', 'lengthOnly') or not os.path.exists(configsPath):   # (lengthOnly before 2026-12-23)
                continue
            with open(configsPath) as f:
                configurations = json.load(f)
            tree = loadKinematicTree(path)
            contacts, caps, labels = capContacts(tree, configurations)
            rows.append(dict(tree=name, directory=directory, contacts=contacts, caps=caps, capPairs=labels))
            totals[0] += 1
            totals[1] += contacts
            totals[2] += caps
            print(f"{name:40s} contacts {contacts:3d}  set by a round cap {caps:3d}"
                  + (f"  e.g. {labels[0]}" if labels else ""), flush=True)
    print(f"\n{totals[0]} results: {totals[1]} contacts, {totals[2]} set by a round cap "
          f"({100 * totals[2] / max(totals[1], 1):.0f}%); results with any: "
          f"{sum(r['caps'] > 0 for r in rows)}")
    os.makedirs(os.path.join('save', 'overnight'), exist_ok=True)
    with open(os.path.join('save', 'overnight', 'endCaps.json'), 'w') as f:
        json.dump(rows, f, indent=1)


if __name__ == '__main__':
    main()
