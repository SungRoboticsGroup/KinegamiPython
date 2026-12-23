"""
The adaptive collision-check schedule against fixed N, on random trees and gimbal chains.

Usage:
    python scheduleStudy.py [--workers 8] [--out DIR] [--all]
    python scheduleStudy.py --plot [--out DIR]

For each case (the benchmark's sets: trees seeds 200-299 with 4 + seed % 7 joints, of
which those with 4-7 joints unless --all, and gimbal chains seeds 300-339 with
4 + seed % 5 real joints; configurations current + 3 random, seed 7):

1. One length-only optimize_tree run to the end, every state recorded, as
   optimizeTreeLength's length-only stage runs it (test_collisionAvoidance.
   testStopAtCollision: walking the whole run finds the same state, with the same
   checks, as stopping the run at the collision).
2. The profile of the whole descent: at every recorded state that meets the node
   conditions, the smallest clearance - margin (the inequality optimizeTreeLength
   uses: flat ends, margin 0, its default sample spacing) and the largest motion of
   any sample point since the previous one (TreeClearance.samplePoints, as the
   adaptive schedule measures it).
3. searchCollisionFree along the run with search='periodic' for checkEvery='auto'
   (adaptive: a check before any point has moved 2r) and N = 1, 5, 20, 100, and with
   search='binary'.  N = 1 checks every state, so its state is the descent's first
   collision exactly (the ground truth; the profile must agree).
4. Where a method's state differs from N = 1's: the colliding stretches of the
   descent that lie wholly between two of its checks (pass-throughs it missed),
   their depth and the motion between those checks; and the collision-avoiding
   optimization (collisionCheck='always', q_initial = the state) from both states,
   with each result's length and validity (benchmarkCollisionAvoidance.measure).

Writes DIR/results.jsonl (one line per case, so an interrupted run keeps what it
finished; rerunning skips cases already there), DIR/profiles/<label>.npz (the
profile), DIR/trees/ (trees, configurations and the results of step 4, for
viewConfigurations.py / inspectOverlaps.py) and DIR/runs/ (run records).  --plot
writes DIR/schedule.png and DIR/schedule.md.

--unguarded (after a run): inside every single step that moves a point more than 2r
(no schedule can guard those, and N = 1 sees only the recorded states that meet the
node conditions), the smallest clearance at 40 states interpolated linearly in q and at
the recorded states the step passes over (those missing the node conditions), to find
collisions that come and go within one step; to DIR/unguarded.jsonl, summarized by
--plot.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

import argparse
import json
import time
import traceback
import warnings

import numpy as np

OUT = os.path.join('save', 'overnight', '2026-12-23', 'schedule')
FIXED = [1, 5, 20, 100]
METHODS = ['N1', 'N5', 'N20', 'N100', 'adaptive', 'binary']
TOL = 1e-4                  # inequality_tol and constraint_tol, optimize_tree's defaults


def cases(everything=False):
    """(kind, seed, real joints) of every case, smallest first."""
    from benchmarkCollisionAvoidance import spec
    out = []
    for seed in range(200, 300):
        kind, n, _ = spec(seed, (4, 10))
        if everything or n <= 7:
            out.append((kind, seed, n))
    out += [spec(seed, (4, 8), chains=True)[:1] + (seed, spec(seed, (4, 8), chains=True)[1])
            for seed in range(300, 340)]
    return sorted(out, key=lambda c: (c[2], c[0] == 'chain', c[1]))


def label(kind, seed, n):
    """The benchmark's label for this case."""
    return f"{'chain' if kind == 'chain' else 'seed'}{seed}_{n}joints"


def build(kind, seed, n):
    from benchmarkCollisionAvoidance import spec
    from test_dubinsGradientDescent import randomChain, randomTree
    if kind == 'chain':
        return randomChain(seed, n), label(kind, seed, n)
    return randomTree(seed, n, spec(seed, (4, 10))[2]), label(kind, seed, n)


def avoidingInequality(tree, configurations):
    """The inequality and TreeClearance optimizeTreeLength's collision-avoiding
    stages use by default (flat ends, margin 0, the default sample spacing)."""
    from dubinsGradientDescent import DEFAULT_MARGIN_RADII, clearanceInequality, defaultSpacing
    margin = DEFAULT_MARGIN_RADII * tree.r
    spacing = defaultSpacing(r=tree.r, inequalityTol=TOL, margin=margin,
                             contactTolerance=tree.CONTACT_TOLERANCE * tree.r, finalTol=1e-5) or tree.r / 20
    return clearanceInequality(tree, configurations, margin, spacing=spacing)


def missedStretches(free, checked):
    """Colliding stretches [a, b] of the descent (positions in `free`, the
    per-candidate collision-free flags) lying wholly between two consecutive
    checks that were both collision-free."""
    out = []
    for c0, c1 in zip(checked, checked[1:]):
        if free[c0] and free[c1] and not free[c0:c1 + 1].all():
            colliding = np.flatnonzero(~free[c0:c1 + 1]) + c0
            out.append((int(colliding[0]), int(colliding[-1]), int(c0), int(c1)))
    return out


def runCase(kind, seed, n, out):
    from dubinsGradientDescent import (PeriodicSchedule, _QModel, optimizeTreeLength, optimize_tree,
                                       searchCollisionFree, toPathTree)
    from benchmarkCollisionAvoidance import measure
    from test_tubeClearance import randomConfigurations
    warnings.simplefilter('ignore')
    tree, name = build(kind, seed, n)
    record = dict(kind=kind, seed=seed, joints=n, label=name, treeJoints=len(tree.Joints))
    try:
        configurations = randomConfigurations(tree, 3, seed=7)
        trees = os.path.join(out, 'trees')
        os.makedirs(trees, exist_ok=True)
        with open(os.path.join(trees, f"{name}_configs.json"), 'w') as f:
            json.dump([list(map(float, c)) for c in configurations], f)
        tree.save(os.path.join(trees, f"{name}_start.tree"), saveDir=False)
        inequality, clearance = avoidingInequality(tree, configurations)

        began = time.time()
        full = optimize_tree(toPathTree(tree), max_iter_before_final_pass=50000)
        r = full.result
        record.update(lengthSeconds=time.time() - began, states=len(r.q_history),
                      lengthMessage=r.message, initialLength=float(r.path_length_history[0]),
                      finalLength=float(r.path_length_history[-1]))
        candidates = [k for k, e in enumerate(r.constraint_error_history) if e < TOL]
        record['candidates'] = len(candidates)

        # the profile: smallest clearance and the step's largest motion, per candidate
        began = time.time()
        model = _QModel(len(r.q_final))
        minG = np.full(len(candidates), np.inf)
        step = np.zeros(len(candidates))
        points = None
        for i, k in enumerate(candidates):
            model.q = np.array(r.q_history[k], dtype=float)
            g, _ = inequality(model)
            minG[i] = g.min() if len(g) else np.inf
            p = clearance.samplePoints(model.q)
            if points is not None:
                step[i] = float(np.linalg.norm(p - points, axis=1).max())
            points = p
        free = minG >= -TOL
        record['profileSeconds'] = time.time() - began
        os.makedirs(os.path.join(out, 'profiles'), exist_ok=True)
        np.savez(os.path.join(out, 'profiles', f"{name}.npz"), candidates=np.array(candidates), minG=minG,
                 step=step, length=np.array(r.path_length_history)[candidates])
        radius = max(obj.radius for obj in clearance.objects)
        record.update(startCollides=bool(not free[0]) if len(free) else None,
                      endCollides=bool(not free[-1]) if len(free) else None,
                      collidingStates=int((~free).sum()), deepest=float(minG.min()) if len(minG) else None,
                      largestStep=float(step.max()) if len(step) else 0.0,
                      stepsOver2r=int((step > 2 * radius).sum()), radius=float(radius))
        # the profile's first collision (after the first collision-free state)
        truth = None
        firstFree = np.flatnonzero(free)
        if firstFree.size:
            after = np.flatnonzero(~free[firstFree[0]:]) + firstFree[0]
            truth = candidates[after[0] - 1] if after.size else candidates[-1]
        record['profileFirst'] = truth
        record['collides'] = bool(after.size) if firstFree.size else True

        position = {k: i for i, k in enumerate(candidates)}
        methods = {}
        for name in METHODS:
            began = time.time()
            if name == 'binary':
                found = searchCollisionFree(full, inequality, TOL, 'binary', clearance)
            else:
                checkEvery = 'auto' if name == 'adaptive' else int(name[1:])
                found = searchCollisionFree(full, inequality, TOL, 'periodic', clearance, checkEvery)
            m = dict(index=found.index, evaluations=found.evaluations, unguardedSteps=found.unguardedSteps,
                     checks=len(found.checked), seconds=time.time() - began,
                     length=None if found.index is None else float(found.length))
            if name != 'binary' and found.checked:
                checkedPos = [position[k] for k in found.checked]
                m['missed'] = missedStretches(free, checkedPos)
            methods[name] = m
            methods[name]['_q'] = found.q
        truthIndex = methods['N1']['index']
        record['agreeProfile'] = truthIndex == truth

        # where a method differs from N = 1: the collision-avoiding run from both states
        avoided = {}

        def avoid(index, q, tag):
            if index in avoided:
                return avoided[index]
            began = time.time()
            if q is None:
                result, run = optimizeTreeLength(tree, collisionCheck='always', configurations=configurations)
            else:
                result, run = optimizeTreeLength(tree, collisionCheck='always', configurations=configurations,
                                                 q_initial=q)
            seconds = time.time() - began - run.recordingSeconds - run.verifySeconds
            result.save(os.path.join(trees, f"{name}_from{index}.tree"), saveDir=False)
            m = measure(result, run, configurations, seconds)
            avoided[index] = dict(tag=tag, index=index, **{k: m[k] for k in (
                'links', 'seconds', 'converged', 'message', 'condition', 'minFlatClearance', 'collisions',
                'record')})
            return avoided[index]

        for method, m in methods.items():           # (not `name`: avoid() saves under it)
            q = m.pop('_q')
            m['agrees'] = m['index'] == truthIndex
            if not m['agrees']:
                m['avoided'] = avoid(m['index'], q, method)['links']
                truthQ = None if truthIndex is None else np.array(r.q_history[truthIndex])
                m['truthAvoided'] = avoid(truthIndex, truthQ, 'N1')['links']
        record['methods'] = methods
        record['avoided'] = list(avoided.values())
    except Exception:
        record['error'] = traceback.format_exc()
    return record


def _runCase(args):
    return runCase(*args)


INTERPOLATE = 40


def unguardedCase(kind, seed, n, out):
    """Inside each step of the walk that moves a point more than 2r (which no
    schedule can guard; a step of the walk joins consecutive recorded states
    that meet the node conditions, and can pass over recorded states that
    miss them): the smallest clearance at INTERPOLATE states linearly
    interpolated in q between its ends, and at the recorded states it passes
    over (whose node conditions are off by more than 1e-4), to see whether a
    collision appears and vanishes within it."""
    from dubinsGradientDescent import _QModel, optimize_tree, toPathTree
    from test_tubeClearance import randomConfigurations
    warnings.simplefilter('ignore')
    tree, name = build(kind, seed, n)
    record = dict(kind=kind, seed=seed, joints=n, label=name, steps=[])
    try:
        prof = np.load(os.path.join(out, 'profiles', f"{name}.npz"))
        radius = 1.0 * tree.r
        big = np.flatnonzero(prof['step'] > 2 * radius)
        if not big.size:
            return record
        configurations = randomConfigurations(tree, 3, seed=7)
        inequality, _ = avoidingInequality(tree, configurations)
        r = optimize_tree(toPathTree(tree), max_iter_before_final_pass=50000).result
        candidates = list(prof['candidates'])
        model = _QModel(len(r.q_final))
        for i in big:
            k0, k1 = int(candidates[i - 1]), int(candidates[i])
            q0, q1 = np.array(r.q_history[k0], dtype=float), np.array(r.q_history[k1], dtype=float)
            values = []
            for t in np.linspace(0, 1, INTERPOLATE + 2)[1:-1]:
                model.q = (1 - t) * q0 + t * q1
                g, _ = inequality(model)
                values.append(float(g.min()) if len(g) else np.inf)
            values = np.array(values)
            between = []                            # recorded states that miss the node conditions
            for k in range(k0 + 1, k1):
                model.q = np.array(r.q_history[k], dtype=float)
                g, _ = inequality(model)
                between.append(float(g.min()) if len(g) else np.inf)
            ends = (float(prof['minG'][i - 1]), float(prof['minG'][i]))
            inside = min([values.min()] + between)
            free = ends[0] >= -TOL and ends[1] >= -TOL
            record['steps'].append(dict(
                position=int(i), states=(k0, k1), motion=float(prof['step'][i]), ends=ends,
                insideLinear=float(values.min()), skipped=k1 - k0 - 1,
                insideRecorded=float(min(between)) if between else None,
                skippedError=float(max(r.constraint_error_history[k0 + 1:k1])) if k1 > k0 + 1 else None,
                inside=float(inside), hidden=bool(free and inside < -TOL),
                hiddenRecorded=bool(free and between and min(between) < -TOL)))
    except Exception:
        record['error'] = traceback.format_exc()
    return record


def rebuildTrees(args):
    """--rebuild-trees: the collision-avoiding results as trees,
    DIR/trees/<label>_from<state>.tree, rebuilt from their run records
    (runs before 2026-12-23 04:30 saved them under the wrong name)."""
    from dubinsGradientDescent import fromPathTree
    from runRecord import loadRun
    with open(os.path.join(args.out, 'results.jsonl')) as f:
        records = [r for r in map(json.loads, f) if 'error' not in r]
    for r in records:
        for a in r.get('avoided', []):
            stage = loadRun(a['record']).stages['always']
            tree = fromPathTree(stage.startTree, stage.run().tree_after)
            path = os.path.join(args.out, 'trees', f"{r['label']}_from{a['index']}.tree")
            tree.save(path, saveDir=False)
            links = sum(link.path.length for link in tree.Links[1:] if link is not None)
            print(f"{path}: {links:.3f} (recorded {a['links']:.3f})", flush=True)


def _unguardedCase(args):
    return unguardedCase(*args)


def unguarded(args):
    """--unguarded: unguardedCase for every case run so far, to DIR/unguarded.jsonl."""
    import multiprocessing
    with open(os.path.join(args.out, 'results.jsonl')) as f:
        ran = [r for r in map(json.loads, f) if 'error' not in r and r['stepsOver2r'] > 0]
    path = os.path.join(args.out, 'unguarded.jsonl')
    done = set()
    if os.path.exists(path):
        with open(path) as f:
            done = {json.loads(line)['label'] for line in f if line.strip()}
    todo = [(r['kind'], r['seed'], r['joints'], args.out) for r in ran if r['label'] not in done]
    print(f"{len(todo)} cases with steps over 2r", flush=True)
    with multiprocessing.get_context('fork').Pool(args.workers) as pool:
        for record in pool.imap_unordered(_unguardedCase, todo):
            with open(path, 'a') as f:
                f.write(json.dumps(record, default=float) + '\n')
            print(record['label'], 'ERROR' if 'error' in record else
                  ' '.join(f"[{s['position']}: {s['motion']:.1f}, ends {s['ends'][0]:.2f}/{s['ends'][1]:.2f}, "
                           f"inside {s['inside']:.2f}{' HIDDEN' if s['hidden'] else ''}]" for s in record['steps']),
                  flush=True)


def run(args):
    import multiprocessing
    os.makedirs(args.out, exist_ok=True)
    os.environ.setdefault('KINEGAMI_RUN_DIR', os.path.join(args.out, 'runs'))
    path = os.path.join(args.out, 'results.jsonl')
    done = set()
    if os.path.exists(path):
        with open(path) as f:
            done = {json.loads(line)['label'] for line in f if line.strip()}
    todo = [c for c in cases(args.all) if label(*c) not in done]
    print(f"{len(todo)} cases to run ({len(done)} already in {path}), {args.workers} workers", flush=True)
    with multiprocessing.get_context('fork').Pool(args.workers) as pool:
        for record in pool.imap_unordered(_runCase, [c + (args.out,) for c in todo]):
            with open(path, 'a') as f:
                f.write(json.dumps(record, default=float) + '\n')
            if 'error' in record:
                status = 'ERROR ' + record['error'].strip().splitlines()[-1]
            else:
                status = f"{record['states']} states, first collision {record['methods']['N1']['index']}; " + ' '.join(
                    f"{k} {m['index']}{'' if m['agrees'] else '!'}({m['evaluations']})"
                    for k, m in record['methods'].items())
            print(f"{record['label']}: {status}", flush=True)


def plot(args):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    with open(os.path.join(args.out, 'results.jsonl')) as f:
        records = [json.loads(line) for line in f if line.strip()]
    errors = [r for r in records if 'error' in r]
    records = sorted((r for r in records if 'error' not in r), key=lambda r: (r['kind'], r['joints'], r['seed']))
    kinds = ['tree', 'chain']
    colors = dict(tree='C0', chain='C1')

    fig, axes = plt.subplots(1, 3, figsize=(16, 5))
    ax = axes[0]
    for i, kind in enumerate(kinds):
        group = [r for r in records if r['kind'] == kind]
        for j, name in enumerate(METHODS):
            e = [r['methods'][name]['evaluations'] / max(r['candidates'], 1) for r in group]
            ax.scatter(np.full(len(e), j) + (i - 0.5) * 0.25 + np.random.default_rng(j).uniform(-0.08, 0.08, len(e)),
                       e, s=8, color=colors[kind], alpha=0.5, label=kind if j == 0 else None)
    ax.set_xticks(range(len(METHODS)))
    ax.set_xticklabels(METHODS)
    ax.set_yscale('log')
    ax.set_ylabel('clearance evaluations / recorded states')
    ax.set_title('Cost of each schedule (walking to the first collision)')
    ax.legend(fontsize=8)

    ax = axes[1]
    width = 0.35
    for i, kind in enumerate(kinds):
        group = [r for r in records if r['kind'] == kind]
        if not group:
            continue
        agree = [np.mean([r['methods'][name]['agrees'] for r in group]) for name in METHODS]
        ax.bar(np.arange(len(METHODS)) + (i - 0.5) * width, agree, width, color=colors[kind],
               label=f"{kind}s ({len(group)})")
    ax.set_xticks(range(len(METHODS)))
    ax.set_xticklabels(METHODS)
    ax.set_ylim(0, 1.05)
    ax.set_ylabel('fraction finding N = 1\'s state (the first collision)')
    ax.set_title('Agreement with N = 1')
    ax.legend(fontsize=8)

    ax = axes[2]
    for i, kind in enumerate(kinds):
        group = [r for r in records if r['kind'] == kind]
        x = [r['joints'] + (i - 0.5) * 0.2 for r in group]
        ax.scatter(x, [r['largestStep'] / (2 * r['radius']) for r in group], s=10, color=colors[kind], label=kind)
    ax.axhline(1, color='0.5', linestyle=':')
    ax.set_yscale('log')
    ax.set_xlabel('real joints')
    ax.set_ylabel('largest walk step / 2r')
    ax.set_title('Largest motion between consecutive states meeting\nthe node conditions (above 1: "unguarded")', fontsize=10)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(args.out, 'schedule.png'), dpi=120)

    lines = [f"# Adaptive schedule against fixed N ({len(records)} cases, {len(errors)} errors)", "",
             "Evaluations: clearance evaluations of the search, which stops at the first collision (median, and median per "
             "recorded state).  Agrees: finds N = 1's state, the descent's first collision.", "",
             "| kind | method | agrees | median evaluations | per state | cases with unguarded steps | missed stretches |",
             "|---|---|---|---|---|---|---|"]
    for kind in kinds:
        group = [r for r in records if r['kind'] == kind]
        if not group:
            continue
        for name in METHODS:
            ms = [r['methods'][name] for r in group]
            lines.append(f"| {kind} | {name} | {sum(m['agrees'] for m in ms)}/{len(ms)} | "
                         f"{np.median([m['evaluations'] for m in ms]):.0f} | "
                         f"{np.median([m['evaluations'] / max(r['candidates'], 1) for m, r in zip(ms, group)]):.3f} | "
                         f"{sum(m['unguardedSteps'] > 0 for m in ms)} | "
                         f"{sum(len(m.get('missed', [])) for m in ms)} |")
    lines += ["", "## Descents", "",
              f"- Length-only descent collides at all (after its first collision-free state): "
              + ", ".join(f"{kind}s {sum(r['collides'] for r in records if r['kind'] == kind)}/"
                          f"{sum(r['kind'] == kind for r in records)}" for kind in kinds),
              f"- Start collides: " + ", ".join(f"{kind}s {sum(bool(r['startCollides']) for r in records if r['kind'] == kind)}"
                                                for kind in kinds),
              f"- Profile agrees with N = 1 on {sum(r['agreeProfile'] for r in records)}/{len(records)}",
              "", "## Disagreements with N = 1", "",
              "| case | method | its state | N = 1's | missed stretches (first..last colliding, between checks; depth) | "
              "after 'always' from its state | from N = 1's |", "|---|---|---|---|---|---|---|"]
    for r in records:
        prof = None
        for name in METHODS:
            m = r['methods'][name]
            if m['agrees']:
                continue
            if prof is None:
                prof = np.load(os.path.join(args.out, 'profiles', f"{r['label']}.npz"))
            missed = '; '.join(f"{a}..{b} in {c0}..{c1} ({prof['minG'][a:b + 1].min():.3f})"
                               for a, b, c0, c1 in m.get('missed', [])) or '-'
            lines.append(f"| {r['label']} | {name} | {m['index']} | {r['methods']['N1']['index']} | {missed} | "
                         f"{m.get('avoided', float('nan')):.3f} | {m.get('truthAvoided', float('nan')):.3f} |")
    upath = os.path.join(args.out, 'unguarded.jsonl')
    if os.path.exists(upath):
        with open(upath) as f:
            ug = [u for u in map(json.loads, f) if 'error' not in u]
        steps = [s for u in ug for s in u['steps']]
        hidden = [(u['label'], s) for u in ug for s in u['steps'] if s['hidden']]
        lines += ["", "## Inside the unguarded steps (over 2r)", "",
                  f"{len(steps)} steps over 2r in {len(ug)} cases (largest {max((s['motion'] for s in steps), default=0):.1f} r); "
                  f"positions: median {np.median([s['position'] for s in steps]) if steps else float('nan'):.0f}, "
                  f"{sum(s['position'] <= 5 for s in steps)} within the first 5 states; "
                  f"{sum(s['skipped'] > 0 for s in steps)} pass over recorded states that miss the node conditions "
                  f"(median {np.median([s['skipped'] for s in steps]) if steps else 0:.0f} states).  Collisions "
                  f"hidden inside a step (both ends collision-free, a state inside colliding): {len(hidden)} "
                  f"({sum(s['hiddenRecorded'] for _, s in hidden)} of them at recorded states).", ""]
        for label, s in hidden:
            lines.append(f"- {label}: step {s['states'][0]}->{s['states'][1]} ({s['skipped']} states passed over, "
                         f"node error up to {s['skippedError'] or 0:.1e}) moves {s['motion']:.1f} r; ends "
                         f"{s['ends'][0]:.3f} / {s['ends'][1]:.3f}, smallest inside: linear "
                         f"{s['insideLinear']:.3f}, recorded {s['insideRecorded'] if s['insideRecorded'] is not None else float('nan'):.3f}")
    lines += ["", "Positions in 'missed' count states that meet the node conditions; depth is the smallest "
              "clearance - margin in the stretch (in r = 1)."]
    lines += ["", "## Validity of the 'always' runs", "",
              "| case | from | links | converged | condition | min flat clearance | collisions |", "|---|---|---|---|---|---|---|"]
    for r in records:
        for a in r.get('avoided', []):
            lines.append(f"| {r['label']} | {a['tag']} state {a['index']} | {a['links']:.3f} | {a['converged']} | "
                         f"{a['condition']:.1e} | {a['minFlatClearance']:.1e} | {a['collisions']} |")
    for r in errors:
        lines += ["", f"Error in {r['label']}:", "```", r['error'], "```"]
    with open(os.path.join(args.out, 'schedule.md'), 'w') as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines[:6 + 2 * len(METHODS) + 6]))
    print(f"Wrote {args.out}/schedule.png, schedule.md")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--workers', type=int, default=8)
    parser.add_argument('--out', default=OUT)
    parser.add_argument('--all', action='store_true', help="trees of 8-10 joints too")
    parser.add_argument('--only', help="run only this label (for a quick check)")
    parser.add_argument('--plot', action='store_true')
    parser.add_argument('--unguarded', action='store_true',
                        help="look inside the steps over 2r of the cases run (DIR/unguarded.jsonl)")
    parser.add_argument('--rebuild-trees', action='store_true',
                        help="rebuild DIR/trees/<label>_from<state>.tree from the run records")
    args = parser.parse_args()
    if args.rebuild_trees:
        rebuildTrees(args)
    elif args.unguarded:
        unguarded(args)
    elif args.plot:
        plot(args)
    elif args.only:
        os.makedirs(args.out, exist_ok=True)
        os.environ.setdefault('KINEGAMI_RUN_DIR', os.path.join(args.out, 'runs'))
        c = next(c for c in cases(True) if label(*c) == args.only)
        record = runCase(*c, args.out)
        with open(os.path.join(args.out, 'results.jsonl'), 'a') as f:
            f.write(json.dumps(record, default=float) + '\n')
        print(json.dumps(record, default=float, indent=1)[:3000])
    else:
        run(args)


if __name__ == '__main__':
    main()
