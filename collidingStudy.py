"""Trees that start colliding: how fast is the start repaired, what does
allSpots cost there, and why does seed202 stop short?

    .venv/bin/python collidingStudy.py DIR [--workers 10]
    .venv/bin/python collidingStudy.py DIR --stall [--seconds 100]

DIR: adaptiveSpeedStudy.py --suite allColliding --variants alwaysSpots.  Per
case: the given tree's length and worst clearance, the first feasible state
(state 0 is what the initial inner loop leaves), its inner iterations and
length, whether a later main-loop state left the feasible set, and the time of
a clearance evaluation with every contact spot over one per pair (first 6
states; 12 spread over the run).

--stall continues seed202 from two of its last states, with nearly opposed
contacts taken for duplicates below 0.1 of independence (NewGD before 2026-12-25)
and below 0.01 (since; _independent_rows' opposed_tol).
Runs and lengths of whole suites: defaultsBenchmark.py."""
import argparse
import sys
import time
import warnings
from multiprocessing import Pool

import numpy as np

from adaptiveSpeedStudy import SUITES, labelOf
from contactSpotStudy import stage
from dubinsGradientDescent import toPathTree


def cost(s, states):
    """Evaluation time with every spot / with one per pair, alternating the order."""
    c, o = s.clearance(), s.clearanceOptions
    total = {True: 0., False: 0.}
    for k in states:
        for order in ((True, False), (False, True)):
            for every in order:
                began = time.perf_counter()
                c.evaluate(s.q(int(k)), cutoff=o['cutoff'], spots=o['margin'] + o['cutoff'] if every else None)
                total[every] += time.perf_counter() - began
    return total[True] / total[False]


def repair(job):
    folder, label = job
    warnings.simplefilter('ignore')
    s = stage(f'{folder}/runs/{label}_alwaysSpots')
    h, n = s.histories, len(s.histories['alpha_history']) + 1
    ok = (np.array(h['constraint_error_history'][:n]) < 1e-4) & (np.array(h['inequality_min_history'][:n], float) >= -1e-4)
    k = int(np.argmax(ok))
    worst = np.nanmin(s.clearance().evaluate(s.model().get_q(), cutoff=None).clearance)
    given = toPathTree(s.startTree, s.rootOnAxis).edge_length()
    return (label, given, worst, k, int(h['cumulative_iter_history'][k]), h['path_length_history'][k], bool((~ok[k:]).any()),
            cost(s, range(min(6, n))), cost(s, np.linspace(0, n - 1, 12)))


class Out(BaseException):           # (an Exception would be rescued by keep_feasible)
    pass


def resume(job):
    folder, k, tol, seconds = job
    warnings.simplefilter('ignore')
    from dubins_gd import path_optimizer
    from dubins_gd.stopping import Custom
    path_optimizer._independent_rows.__defaults__ = (None, .1, tol)
    s = stage(f'{folder}/runs/seed202_10joints_alwaysSpots')
    inequality, L, began = s.inequality()[0], [], time.time()

    def limited(model):
        if time.time() - began > seconds:
            raise Out
        return inequality(model)

    def seen(state):
        L.append(state.L)
    try:
        path_optimizer.optimize_tree(toPathTree(s.startTree, s.rootOnAxis), q_initial=s.q(k), inequality=limited,
                                     max_inequality_violation=.01, keep_feasible=True, max_iter_before_final_pass=50000,
                                     stopping=(Custom(lambda: seen),))
    except Out:
        pass
    return k, tol, len(L), L[0], L[-1]


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('folder')
    p.add_argument('--workers', type=int, default=10)
    p.add_argument('--stall', action='store_true')
    p.add_argument('--seconds', type=float, default=100)
    args = p.parse_args()
    with Pool(args.workers) as pool:
        if args.stall:
            print('| from state | tolerance | states seen | length |\n|---|---|---|---|')
            for k, tol, n, a, b in pool.imap(resume, [(args.folder, k, t, args.seconds) for k in (870, 894) for t in (.1, .01)]):
                print(f'| {k} | {tol} | {n} | {a:.2f} -> {b:.2f} |')
            sys.exit()
        print('| case | length given | worst clearance (r) | first feasible state | inner iterations | length there | left it later | allSpots cost, first states | whole run |\n|' + '---|' * 9)
        R = []
        for r in pool.imap(repair, [(args.folder, labelOf(*c)) for c in SUITES['allColliding']]):
            R.append(r)
            print('| {} | {:.1f} | {:.2f} | {} | {} | {:.1f} | {} | {:.2f} | {:.2f} |'.format(*r))
    print(f"\nfeasible at state 0: {sum(r[3] == 0 for r in R)} of {len(R)}, latest {max(r[3] for r in R)}; left it later: {sum(r[6] for r in R)}; "
          f"allSpots cost {np.median([r[7] for r in R]):.2f} / {np.median([r[8] for r in R]):.2f} (median), at most {max(max(r[7:]) for r in R):.2f}")
