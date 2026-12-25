"""How early could the collision-avoiding stage stop, and what would that cost?

    .venv/bin/python toleranceStudy.py [--out save/toleranceStudy] [--folders DIR ...]

Replays looser stopping rules on the recorded 'always' and 'adaptive' runs of
the 2026-12-23 benchmark, without rerunning anything: up to the state where a
looser rule fires the run is the same, so each replay is exact (but for the
final enforcement pass).  Rules:
  ProjectedGradient(tol) for each of TOLERANCES (the runs used 3e-3), with
      Patience(200, 1e-6) as in the runs;
  Patience(200, rtol) for each of RTOLS, with ProjectedGradient(3e-3).
A rule sees grad_norm_history, NaN on the final pass's states.  Reported per
rule: steps kept (states up to the stop / all, in total and per run) and
length lost (length returned / length the run returned - 1; a run that Patience
stops returns its best feasible state, not its last).  Trees that start valid,
trees that start colliding, and chains are separate suites.  Runs that did
not converge are left out (counted).  twoStage's second stage is also recorded
as 'always'; results.jsonl names each variant's record, so it is not mixed in.

--folders: replay adaptiveSpeedStudy.py runs instead (each DIR's
results.jsonl), made with the later default ProjectedGradient(5e-3)
(TOLERANCES_LATER); 'returns above' counts the runs whose gradient rose above
the tolerance again after first meeting it (a saddle or a slow stretch).

Output: results.json, tolerance.png (steps kept and length lost per rule),
worst.png (length and gradient during the runs that lose the most, and the
runs that never finished)."""
import argparse, glob, json, os
from multiprocessing import Pool
import numpy as np

B = 'save/overnight/2026-12-23'
TOLERANCES = (3e-3, 5e-3, 1e-2, 2e-2, 3e-2)
TOLERANCES_LATER = (5e-3, 7e-3, 1e-2, 2e-2)
NOW = 3e-3                              # the runs' own tolerance
RTOLS = (1e-6, 1e-5, 1e-4)
SUITES = ('trees, valid starts', 'trees, colliding starts', 'chains')


def histories(folder):
    from dubins_gd import recording
    h = recording.histories(folder + '/steps.rec')
    g = np.asarray(h['grad_norm_history'], float)
    n = int(np.nonzero(np.isfinite(g))[0][-1]) + 1              # the final pass left out
    feasible = ((np.asarray(h['constraint_error_history'], float) < 1e-4) &
                ~(np.asarray(h['inequality_min_history'], float) < -1e-4))
    return np.asarray(h['path_length_history'], float)[:n], g[:n], feasible[:n]


def stop(L, g, feasible, tol, rtol, steps=200):
    """(states used, length returned) with these rules, as StoppingMonitor
    applies them (Patience first)."""
    best, count = (L[0] if feasible[0] else np.inf), 0
    for k in range(len(L)):
        if feasible[k] and (not np.isfinite(best) or L[k] < best - rtol * max(abs(best), 1.)):
            best, count = L[k], 0
        else:
            count += 1
            if count >= steps:
                return k + 1, best
        if feasible[k] and g[k] <= tol:
            return k + 1, L[k]
    return len(L), L[-1]


def rules():
    return ([(f'grad {t:g}', t, 1e-6) for t in TOLERANCES] +
            [(f'patience {r:g}', NOW, r) for r in RTOLS[1:]])


def study(job):
    suite, label, variant, folder = job
    L, g, f = histories(folder)
    n, length = stop(L, g, f, NOW, 1e-6)
    out = dict(suite=suite, label=label, variant=variant, folder=folder, states=len(L), length=length, stops={},
               exact=n == len(L), endsInfeasible=int(np.argmax(f[::-1])) if f.any() else len(f))
    for name, tol, rtol in rules():
        k, l = stop(L, g, f, tol, rtol)
        out['stops'][name] = (k, l / length - 1)
    met = {tol: np.nonzero(f & (g <= tol))[0] for tol in TOLERANCES}
    out['returns'] = {f'grad {tol:g}': bool(len(k) and (g[k[0]:] > 2 * tol).any()) for tol, k in met.items()}
    return out


def jobs():
    out, skipped = [], []
    for kind in ('Trees', 'Chains'):
        base = f'{B}/benchmark{kind}'
        starts = json.load(open(base + '/starts.json'))
        for r in map(json.loads, open(base + '/results.jsonl')):
            suite = SUITES[2] if kind == 'Chains' else SUITES[int(sum(starts[str(r['seed'])]) > 0)]
            for variant in ('always', 'adaptive'):
                record = r[variant]['record']
                if not r[variant]['converged']:
                    skipped.append((suite, r['label'], variant))
                    continue
                stage = json.load(open(record + '/done.json'))['strategy']
                out.append((suite, r['label'], variant, f'{record}/{stage}'))
    return out, skipped


def laterJobs(folders):
    from adaptiveSpeedStudy import COLLIDING, isChain
    out, skipped = [], []
    for r in (json.loads(l) for f in folders for l in open(f + '/results.jsonl')):
        if 'error' in r:
            continue
        suite = SUITES[2 if isChain(r['seed']) else int(r['seed'] in COLLIDING)]
        variant = 'always' if r['variant'].startswith('always') else 'adaptive' if r['variant'] == 'spots' else r['variant']
        if 'timeout' in r or not r['converged']:
            skipped.append((suite, r['label'], variant))
        else:
            out.append((suite, r['label'], variant, f"{r['record']}/{r['strategy']}"))
    return out, skipped


def unfinished():
    seeds = {12: 'seed202', 17: 'seed215', 18: 'seed265'}       # by joint count, waypoints included
    out = []
    for call in sorted(glob.glob(f'{B}/benchmarkTrees/runs/*/call.json')):
        d = os.path.dirname(call)
        if not os.path.exists(d + '/done.json'):
            stage = [s for s in ('adaptive', 'always') if os.path.isdir(f'{d}/{s}')]
            out.append((f"{seeds[json.load(open(call))['joints']]} (unfinished)", f'{d}/{stage[0]}'))
    return out


def report(R, skipped):
    for suite in SUITES:
        for variant in ('always', 'adaptive'):
            S = [r for r in R if r['suite'] == suite and r['variant'] == variant]
            if not S:
                continue
            print(f'== {suite}, {variant}: {len(S)} runs '
                  f'({sum(s[0] == suite and s[2] == variant for s in skipped)} not converged, left out)')
            n = np.array([r['states'] for r in S])
            print(f"  replay with the runs' own rules stops where they did: {sum(r['exact'] for r in S)}/{len(S)}")
            stuck = [r['label'] for r in S if r['endsInfeasible'] >= 100]
            print(f"  ended with 100+ infeasible states (returned an earlier state): {len(stuck)} {' '.join(stuck)}")
            for name, _, _ in rules():
                k, d = np.array([r['stops'][name] for r in S]).T
                w = int(np.argmax(d))
                print(f'  {name:15s} steps {k.sum() / n.sum():.2f} in total, {np.median(k / n):.2f} per run (median); '
                      f'longer by median {np.median(d):.3%}, 90% {np.percentile(d, 90):.3%}, max {d[w]:.2%} '
                      f"({S[w]['label']}); > 0.1%: {(d > 1e-3).sum()}, > 1%: {(d > 1e-2).sum()}"
                      + (f"; returns above: {sum(r['returns'][name] for r in S)}" if name in S[0]['returns'] else ''))


def plots(R, out, stopped):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    names = [n for n, _, _ in rules()][1:]
    fig, axes = plt.subplots(2, 3, figsize=(13, 7), sharex=True, sharey='row')
    for ax, suite in zip(axes.T, SUITES):
        for i, name in enumerate(names):
            for variant, dx, color in (('always', -.18, 'C1'), ('adaptive', .18, 'C2')):
                S = [r for r in R if r['suite'] == suite and r['variant'] == variant]
                if not S:
                    continue
                k = np.array([r['stops'][name][0] / r['states'] for r in S])
                d = np.array([r['stops'][name][1] for r in S])
                x = i + dx + np.linspace(-.12, .12, len(S))
                ax[0].plot(x, k, '.', ms=4, alpha=.5, color=color, label=variant if i == 0 else None)
                total = sum(r['stops'][name][0] for r in S) / sum(r['states'] for r in S)
                ax[0].plot([i + dx - .15, i + dx + .15], [total] * 2, color='k')
                ax[1].plot(x, np.maximum(100 * d, 1e-4), '.', ms=4, alpha=.6, color=color)
        ax[0].set_title(suite)
        ax[0].set_ylim(0, 1.05)
        ax[1].set_yscale('log')
        ax[1].axhline(1, color='0.6', ls=':')
        ax[1].set_xticks(range(len(names)), [n.replace(' ', '\n') for n in names])
    axes[0, 0].set_ylabel('steps kept (black: total)')
    axes[1, 0].set_ylabel('longer than now (%), at least 1e-4')
    axes[0, 0].legend(fontsize=8)
    fig.suptitle(f'Looser stopping rules replayed on recorded runs (now: grad {NOW:g}, patience 1e-6)')
    fig.tight_layout()
    fig.savefig(f'{out}/tolerance.png', dpi=130)
    plt.close(fig)

    worst = sorted((r for r in R if r['suite'] != SUITES[1]), key=lambda r: -r['stops']['grad 0.01'][1])[:3]
    show = [(f"{r['label']} {r['variant']}", r['folder']) for r in worst] + stopped
    fig, axes = plt.subplots(2, len(show), figsize=(3.6 * len(show), 6.5), sharex='col', squeeze=False)
    for ax, (label, folder) in zip(axes.T, show):
        L, g, f = histories(folder)
        ax[0].semilogy(np.where(f, L / L[f].min() - 1 + 1e-6, np.nan))
        ax[1].semilogy(g, lw=.6)
        for tol, color in zip(TOLERANCES, ('k', 'C1', 'C2')):
            k = stop(L, g, f, tol, 1e-6)[0] - 1
            ax[1].axhline(tol, color=color, lw=.7, ls=':')
            for a in ax:
                a.axvline(k, color=color, lw=.8, label=f'{tol:g}')
        ax[0].set_title(label, fontsize=9)
        ax[1].set_xlabel('outer step')
    axes[0, 0].set_ylabel('length / shortest - 1 (feasible states)')
    axes[1, 0].set_ylabel('projected gradient')
    axes[0, 0].legend(fontsize=7, title='stops at', title_fontsize=7)
    fig.tight_layout()
    fig.savefig(f'{out}/worst.png', dpi=130)
    print(f'Wrote {out}/results.json, tolerance.png, worst.png')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--out', default='save/toleranceStudy')
    p.add_argument('--workers', type=int, default=10)
    p.add_argument('--folders', nargs='+', help="adaptiveSpeedStudy.py outputs to replay instead of the 2026-12-23 benchmark")
    args = p.parse_args()
    os.makedirs(args.out, exist_ok=True)
    if args.folders:
        NOW, TOLERANCES = TOLERANCES_LATER[0], TOLERANCES_LATER     # (before the pool forks)
    J, skipped = laterJobs(args.folders) if args.folders else jobs()
    stopped = [] if args.folders else unfinished()
    with Pool(args.workers) as pool:
        R = pool.map(study, J, chunksize=2)
    json.dump(R, open(f'{args.out}/results.json', 'w'))
    report(R, skipped)
    for label, folder in stopped:
        L, g, f = histories(folder)
        print(f'{label} ({folder}): {len(L)} states, last length {L[-1]:.4f}, gradient over the last 100 '
              f'{g[-100:].min():.4f}-{g[-100:].max():.4f}; ' +
              ', '.join(f'grad {t:g} at {k} ({l / L[-1] - 1:+.2%})' for t in TOLERANCES
                        for k, l in [stop(L, g, f, t, 1e-6)]))
    plots(R, args.out, stopped)
