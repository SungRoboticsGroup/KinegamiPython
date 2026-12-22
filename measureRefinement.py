"""
Accuracy and cost of the clearance (tubeClearance.TreeClearance) with and
without refinement onto the true arcs, over the center-line sample spacing.

Usage:
    python measureRefinement.py [--out DIR]

On test_tubeClearance.trees() (2 random configurations each): for spacings
r/20 (the default) to r/1, refine off and on, the error of every measured
pair clearance against the exact reference (test_tubeClearance.
referenceClearances), split into pairs near contact (exact clearance < 0.5 r)
and all, the largest optimistic error (measured above exact: the unsafe
side), and the evaluation time (median of 5), in full and with the
optimizer's cutoff (2r); for the variants compared in the table (chords at
r/20, as before refinement; refined at r/20, r/10, r/5), also the gradient
against central finite differences (one configuration of three trees, with
the cutoff).  Writes DIR/results.json, DIR/summary.md and DIR/refinement.png
(default save/refinement).
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

import argparse
import json
import time

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from test_tubeClearance import trees, randomConfigurations, referenceClearances
from tubeClearance import buildTreeClearance

DIVISORS = [20, 10, 5, 3, 2, 1]
TABLE = [(20, False), (20, True), (10, True), (5, True)]
GRADIENT_TREES = ['seed0_4joints', 'seed1_5joints', 'seed3_7joints']
NEAR = 0.5          # radii


def gradientCheck(tree, divisor, refine):
    """Largest relative error (|fd - g| / (1 + |g|)) of the clearance gradient
    against central differences (step 1e-6), in one configuration, with the
    cutoff, at a state 1e-3 off the tree."""
    configurations = randomConfigurations(tree, 1, seed=1)
    clearance, model, _ = buildTreeClearance(tree, configurations, spacing=tree.r / divisor, refine=refine)
    q0 = model.get_q() + 1e-3 * np.random.default_rng(5).standard_normal(model.n_total)
    base = clearance.evaluate(q0, cutoff=2 * tree.r)
    fd = np.zeros_like(base.gradient)
    for col in range(model.n_total):
        dq = np.zeros(model.n_total)
        dq[col] = 1e-6
        fd[:, :, col] = (clearance.evaluate(q0 + dq, cutoff=2 * tree.r).clearance
                         - clearance.evaluate(q0 - dq, cutoff=2 * tree.r).clearance) / 2e-6
    ok = np.isfinite(base.clearance) & np.all(np.isfinite(fd), axis=2)
    return float((np.abs(fd - base.gradient) / (1 + np.abs(base.gradient)))[ok].max())


def summarize(rows, out):
    lines = ["# Clearance: chords vs refinement onto the true center lines", "",
             f"Errors against the exact clearance (test_tubeClearance.referenceClearances), in radii, the largest "
             f"over {len({r['tree'] for r in rows})} trees x 2 configurations; near contact: exact < {NEAR} r; "
             "optimistic: measured above exact (the unsafe side).  Times: evaluate, summed over the trees "
             "(median of 5 each), all pairs and with the optimizer's cutoff (pairs within 2r).  Gradient: largest "
             "relative error against central differences on " + ", ".join(GRADIENT_TREES) + ".", "",
             "| variant | max error near contact | max error, all pairs | max optimistic error | evaluate (all pairs) | evaluate (cutoff 2r) | gradient error |",
             "|---|---|---|---|---|---|---|"]
    for divisor, refine in TABLE:
        sel = [r for r in rows if r['divisor'] == divisor and r['refine'] == refine]
        grads = [r['gradientError'] for r in sel if r['gradientError'] is not None]
        lines.append(f"| {'refined' if refine else 'chords'} r/{divisor} | {max(r['nearMax'] for r in sel):.1e} | "
                     f"{max(r['allMax'] for r in sel):.1e} | {max(r['optimisticMax'] for r in sel):+.1e} | "
                     f"{sum(r['seconds'] for r in sel) * 1e3:.0f} ms | {sum(r['cutSeconds'] for r in sel) * 1e3:.0f} ms | "
                     f"{max(grads):.1e} |")
    text = "\n".join(lines) + "\n"
    with open(os.path.join(out, 'summary.md'), 'w') as f:
        f.write(text)
    print(text)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--out', default=os.path.join('save', 'refinement'))
    args = parser.parse_args()
    os.makedirs(args.out, exist_ok=True)
    rows = []
    for label, tree in trees().items():
        configurations = randomConfigurations(tree, 2, seed=len(tree.Joints))
        reference = None
        for divisor in DIVISORS:
            for refine in (False, True):
                clearance, _, pairs = buildTreeClearance(tree, configurations, spacing=tree.r / divisor, refine=refine)
                if reference is None:
                    reference = referenceClearances(tree, configurations, pairs)
                times, cutTimes = [], []
                clearance.evaluate(cutoff=2 * tree.r)
                for _ in range(5):
                    start = time.perf_counter()
                    clearance.evaluate(cutoff=2 * tree.r)
                    cutTimes.append(time.perf_counter() - start)
                    start = time.perf_counter()
                    result = clearance.evaluate()
                    times.append(time.perf_counter() - start)
                ok = np.isfinite(reference) & np.isfinite(result.clearance)
                err = (result.clearance - reference)[ok]
                near = reference[ok] < NEAR * tree.r
                worst = np.argmax(np.abs(err))
                gradientError = None
                if (divisor, refine) in TABLE and label in GRADIENT_TREES:
                    gradientError = gradientCheck(tree, divisor, refine)
                rows.append(dict(tree=label, divisor=divisor, refine=refine, seconds=float(np.median(times)),
                                 cutSeconds=float(np.median(cutTimes)), gradientError=gradientError,
                                 nearMax=float(np.abs(err[near]).max()) if near.any() else 0.0,
                                 allMax=float(np.abs(err).max()), optimisticMax=float(err.max()),
                                 pairs=int(ok.sum()), near=int(near.sum()),
                                 worstPair=clearance.pairLabels[np.argwhere(ok)[worst][1]],
                                 worstExact=float(reference[ok][worst])))
                r = rows[-1]
                print(f"{label:28s} r/{divisor:<2d} refine={refine!s:5s} {r['seconds'] * 1e3:7.1f} ms  near max "
                      f"{r['nearMax']:.1e}  all max {r['allMax']:.1e}  optimistic {r['optimisticMax']:+.1e}", flush=True)
    with open(os.path.join(args.out, 'results.json'), 'w') as f:
        json.dump(rows, f, indent=1)
    summarize(rows, args.out)

    fig, axes = plt.subplots(1, 3, figsize=(16, 4.5))
    for refine, style in ((False, '--'), (True, '-')):
        sel = [r for r in rows if r['refine'] == refine]
        name = 'refined' if refine else 'chords'
        for key, ax in (('nearMax', axes[0]), ('optimisticMax', axes[1])):
            worst = [max(abs(r[key]) if key == 'nearMax' else r[key] for r in sel if r['divisor'] == d) for d in DIVISORS]
            ax.semilogy(DIVISORS, np.maximum(worst, 1e-13), style, marker='o', label=name)
        total = [sum(r['seconds'] for r in sel if r['divisor'] == d) for d in DIVISORS]
        axes[2].plot(DIVISORS, np.array(total) * 1e3, style, marker='o', label=name)
    axes[0].set_title(f'largest |error| near contact (exact < {NEAR} r)')
    axes[1].set_title('largest optimistic error (measured - exact), all pairs')
    axes[2].set_title('evaluate time, all pairs, all trees (ms)')
    for ax in axes:
        ax.set_xlabel('samples per radius (spacing = r / x)')
        ax.set_xscale('log')
        ax.set_xticks(DIVISORS)
        ax.set_xticklabels(DIVISORS)
        ax.grid(True, which='both', alpha=0.3)
        ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(args.out, 'refinement.png'), dpi=110)
    print(f"Wrote {args.out}/refinement.png")


if __name__ == '__main__':
    main()
