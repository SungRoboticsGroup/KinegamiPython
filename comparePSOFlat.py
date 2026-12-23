"""
PSO against gradient descent with flat ends, both judged alike, on the six comparison
trees (compareCollisionAvoidance.py's; configurations current + 3 random, seed 7).

Usage:
    python comparePSOFlat.py [--extra GLOB ...] [--out DIR]

Loads the saved trees (nothing is optimized again):
    PSO               save/overnight/pso/<label>_pso.tree (comparePSO.py, 2026-12-22)
    gradient descent  save/flatEnds/compare/<label>_<strategy>.tree (flat ends, 2026-12-22;
                      strategies direct, search, periodic, twoStage; their names before
                      2026-12-23: always, binary, adaptive) and any tree matching --extra
                      (e.g. localMinimaStudy.py's best results), as '<file name>'

and measures each the same way: link length (the sum of the links' path lengths, as
both scripts report it), KinematicTree.detectCollisions per configuration, and the
smallest exact flat-ended clearance over every pair KinematicTree checks
(test_tubeClearance.smallestFlatClearances, KinematicTree's own measure).  Valid: no
collisions and flat clearance > -6e-4 r.  (PSO builds its trees with Kinegami's own
constructions, so their node conditions hold by construction; the gradient-descent
trees' conditions were checked when they were made.)

Writes DIR/psoFlat.md (the table) and DIR/psoFlat.png (link length per tree: PSO, each
gradient-descent result, valid filled, invalid hollow).
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

import argparse
import copy
import glob
import json
import warnings

import numpy as np

LABELS = ['seed0_4joints', 'seed1_5joints', 'seed3_7joints', 'seed11_6joints', 'seed5_6joints', 'seed8_7joints']
PSO = os.path.join('save', 'overnight', 'pso')
GD = os.path.join('save', 'flatEnds', 'compare')
GD_STRATEGIES = dict(direct='always', search='binary', periodic='adaptive', twoStage='twoStage')
OUT = os.path.join('save', 'overnight', '2026-12-23', 'psoFlat')
FLAT_TOL = 6e-4


def measureTree(path, configurations):
    from KinematicTree import loadKinematicTree
    from test_tubeClearance import smallestFlatClearances
    tree = loadKinematicTree(path)
    links = float(sum(link.path.length for link in tree.Links[1:] if link is not None))
    collisions = []
    for configuration in configurations:
        moved = copy.deepcopy(tree)
        moved.setConfiguration(list(configuration))
        collisions.append(int(moved.detectCollisions()))
    flat = float(smallestFlatClearances(tree, configurations).min())
    return dict(path=path, links=links, collisions=collisions, flat=flat,
                valid=sum(collisions) == 0 and flat > -FLAT_TOL * tree.r)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--extra', action='append', default=[],
                        help="glob of further gradient-descent trees named <label>_*.tree")
    parser.add_argument('--out', default=OUT)
    args = parser.parse_args()
    warnings.simplefilter('ignore')
    os.makedirs(args.out, exist_ok=True)
    with open(os.path.join(PSO, 'results.jsonl')) as f:
        psoRuns = {r['label']: r for r in map(json.loads, f) if 'label' in r}
    extras = sorted(p for g in args.extra for p in glob.glob(g))
    rows = {}
    for label in LABELS:
        with open(os.path.join(PSO, f"{label}_configs.json")) as f:
            configurations = json.load(f)
        row = dict(pso=measureTree(os.path.join(PSO, f"{label}_pso.tree"), configurations), gd={})
        row['pso']['seconds'] = psoRuns.get(label, {}).get('seconds')
        for old, new in GD_STRATEGIES.items():
            path = os.path.join(GD, f"{label}_{old}.tree")
            if os.path.exists(path):
                row['gd'][new] = measureTree(path, configurations)
        for path in extras:
            if os.path.basename(path).startswith(label + '_'):
                row['gd'][os.path.basename(path)[:-5]] = measureTree(path, configurations)
        rows[label] = row
        best = min((m for m in row['gd'].values() if m['valid']), key=lambda m: m['links'], default=None)
        print(f"{label}: PSO {row['pso']['links']:.3f} (flat {row['pso']['flat']:.1e}, {row['pso']['collisions']}); "
              f"GD best valid {best['links'] if best else float('nan'):.3f}", flush=True)

    lines = ["# PSO against gradient descent, both with flat ends", "",
             "Link length (sum of the links' path lengths); valid: no KinematicTree collision in any "
             f"configuration and exact flat-ended clearance > -{FLAT_TOL:g} r.  PSO wall time on ~12 cores; "
             "gradient descent takes seconds to minutes on one.", "",
             "| tree | PSO links | PSO flat clearance | PSO collisions | PSO wall | GD best valid (strategy) | "
             "GD flat clearance | GD / PSO |", "|---|---|---|---|---|---|---|---|"]
    for label, row in rows.items():
        p = row['pso']
        valid = {k: m for k, m in row['gd'].items() if m['valid']}
        k = min(valid, key=lambda k: valid[k]['links']) if valid else None
        g = valid.get(k)
        wall = f"{p['seconds'] / 60:.0f} min" if p.get('seconds') else '-'
        lines.append(f"| {label} | {p['links']:.3f}{'' if p['valid'] else ' ✗'} | {p['flat']:.1e} | "
                     f"{sum(p['collisions'])} | {wall} | "
                     + (f"{g['links']:.3f} ({k}) | {g['flat']:.1e} | {g['links'] / p['links']:.2f} |" if g else "- | - | - |"))
    lines += ["", "Every gradient-descent result:", "", "| tree | result | links | flat clearance | collisions | valid |",
              "|---|---|---|---|---|---|"]
    for label, row in rows.items():
        for k, m in sorted(row['gd'].items(), key=lambda kv: kv[1]['links']):
            lines.append(f"| {label} | {k} | {m['links']:.3f} | {m['flat']:.1e} | {m['collisions']} | {m['valid']} |")
    with open(os.path.join(args.out, 'psoFlat.md'), 'w') as f:
        f.write("\n".join(lines) + "\n")
    with open(os.path.join(args.out, 'psoFlat.json'), 'w') as f:
        json.dump(rows, f, indent=1)

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(9, 5))
    x = np.arange(len(rows))
    for i, (label, row) in enumerate(rows.items()):
        p = row['pso']
        ax.scatter(i - 0.15, p['links'], color='C3', marker='s', s=50, facecolors='C3' if p['valid'] else 'none',
                   label='PSO' if i == 0 else None)
        for j, (k, m) in enumerate(row['gd'].items()):
            ax.scatter(i + 0.1 + 0.04 * j, m['links'], color='C0', s=25, facecolors='C0' if m['valid'] else 'none',
                       label='gradient descent (each result)' if i == 0 and j == 0 else None)
    ax.set_xticks(x)
    ax.set_xticklabels(list(rows), rotation=20)
    ax.set_ylabel('link length')
    ax.set_title('PSO against gradient descent, flat ends (hollow: invalid)')
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(args.out, 'psoFlat.png'), dpi=120)
    print("\n".join(lines))
    print(f"Wrote {args.out}/psoFlat.md, psoFlat.png")


if __name__ == '__main__':
    main()
