"""
Do false contacts beside the flat ends inside a tree still keep finished designs from
contracting?

    .venv/bin/python internalEndStudy.py BENCH [--out DIR] [--workers 10] [--limit 1200]

BENCH holds adaptiveSpeedStudy.py outputs, one folder per test category.  The clearance
of a pair, max(d1, d2), can be below the true distance beside a flat end, so a contact
may be reported where there is still room.
1. In each finished design, the active contacts (clearance within 0.005 r of 0), and
   those with over 1e-3 r more room by the true distance (trueDistance=True), for pairs
   along one path and others.
2. Each design with such a contact is continued from its end with the true distance, and
   for comparison without it (what restarting alone gives); so are as many designs without
   one (the first of each category), with the true distance.  A result counts if
   KinematicTree finds no collision, its node conditions hold and its true clearance is over
   -6e-4 r.
Writes DIR/results.jsonl (resumable) and DIR/internalEnds.png."""
import argparse
import glob
import json
import os
import time
import warnings
from multiprocessing import Pool

os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

import numpy as np

ACTIVE, ROOM = 0.005, 1e-3
VALID = ('gimbalChain', 'randomChain', 'wafrNeutral', 'wafrTree', 'randomTree')


def designs(bench):
    """[(category, name, tree file, configurations file)] of the finished runs."""
    out = []
    for category in VALID:
        for path in sorted(glob.glob(os.path.join(bench, category, 'trees', '*_spots.tree'))):
            stem = path[:-len('_spots.tree')]
            out.append((category, os.path.basename(stem), path, stem + '_configs.json'))
    return out


def load(path, configs):
    """As plotFlatEndAccuracy.load (links whose turn is below LinkCSC.EPSILON lose it when saved, so they
    are rebuilt with a finer one), but a link that fails LinkCSC's checks at the finer one stays as saved."""
    from KinematicTree import loadKinematicTree
    from LinkCSC import LinkCSC
    from dubinsGradientDescent import EXACT_LINK_EPSILON
    tree = loadKinematicTree(path)
    for i, link in enumerate(tree.Links):
        if any(EXACT_LINK_EPSILON < turn <= link.EPSILON for turn in (link.path.theta1, link.path.theta2)):
            try:
                tree.Links[i] = LinkCSC(link.r, link.StartDubinsPose, link.EndDubinsPose, link.maxAnglePerElbow, link.path,
                                        EPSILON=EXACT_LINK_EPSILON)
            except AssertionError:
                print(f'{os.path.basename(path)}: link {i} as saved', flush=True)
    with open(configs) as f:
        return tree, json.load(f)


def count(job):
    warnings.simplefilter('ignore')
    from tubeClearance import buildTreeClearance
    category, name, path, configs = job
    tree, configurations = load(path, configs)
    flat, true = (buildTreeClearance(tree, configurations, flatEnds=True, trueDistance=t)[0] for t in (False, True))
    f, t = (c.evaluate(cutoff=0.5 * tree.r).clearance / tree.r for c in (flat, true))
    structure = tree.buildCollisionMatrices()
    contacts = []
    for c, p in zip(*np.nonzero(np.abs(f) < ACTIVE)):
        a, b = flat.pairs[p]
        contacts.append(dict(pair=flat.pairLabels[p], configuration=int(c), onePath=bool(structure.before(a, b) or structure.before(b, a)),
                             room=float(t[c, p] - f[c, p])))
    return dict(category=category, name=name, contacts=contacts)


def proceed(job):
    warnings.simplefilter('ignore')
    import signal
    from dubinsGradientDescent import optimizeTreeLength
    from benchmarkCollisionAvoidance import measure
    from testCases import length
    (category, name, path, configs), true, group, limit = job
    out = dict(category=category, name=name, true=true, group=group)

    class Stopped(BaseException):
        pass

    def stop(*_):
        raise Stopped
    tree, configurations = load(path, configs)
    out['before'] = length(tree)
    signal.signal(signal.SIGALRM, stop)
    signal.alarm(limit)
    start = time.time()
    try:
        new, run = optimizeTreeLength(tree, configurations=configurations, trueDistance=true, record=False)
        signal.alarm(0)
        out.update(measure(new, run, configurations, time.time() - start), after=length(new))
        if out['after'] < out['before'] * 0.999:
            folder = os.environ['INTERNAL_OUT']
            new.save(os.path.join(folder, f"{name}_{'true' if true else 'flat'}.tree"), saveDir=False)
    except Stopped:
        out['timeout'] = True
    except Exception as error:
        out['error'] = f'{type(error).__name__}: {error}'[:300]
    finally:
        signal.alarm(0)
    out['seconds'] = time.time() - start
    return out


def valid(r):
    return 'after' in r and not any(r['collisions']) and r['minTrueClearance'] > -6e-4 and r['condition'] < 1e-4


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('bench')
    p.add_argument('--out', default='save/internalEnds')
    p.add_argument('--workers', type=int, default=10)
    p.add_argument('--limit', type=int, default=1200)
    args = p.parse_args()
    os.makedirs(args.out, exist_ok=True)
    os.environ['INTERNAL_OUT'] = args.out
    jobs = designs(args.bench)
    with Pool(args.workers) as pool:
        counted = pool.map(count, jobs, chunksize=1)
        with open(os.path.join(args.out, 'contacts.json'), 'w') as f:
            json.dump(counted, f, indent=1)
        print('| category | designs | contacts along one path | with room | other contacts | with room | designs with any |\n|' + '---|' * 7)
        for category in VALID:
            C = [c for c in counted if c['category'] == category]
            n = {(path, room): sum(k['onePath'] == path and (not room or k['room'] > ROOM) for c in C for k in c['contacts'])
                 for path in (True, False) for room in (False, True)}
            print(f"| {category} | {len(C)} | {n[True, False]} | {n[True, True]} | {n[False, False]} | {n[False, True]} | "
                  f"{sum(any(k['room'] > ROOM for k in c['contacts']) for c in C)} |", flush=True)
        affected = {c['name'] for c in counted if any(k['room'] > ROOM for k in c['contacts'])}
        chosen = [j for j in jobs if j[1] in affected]
        per = {category: sum(j[0] == category for j in chosen) for category in VALID}
        others = [j for category in VALID for j in [j for j in jobs if j[0] == category and j[1] not in affected][:per[category]]]
        work = ([(j, True, 'with room', args.limit) for j in chosen] + [(j, False, 'with room', args.limit) for j in chosen]
                + [(j, True, 'without', args.limit) for j in others])
        path = os.path.join(args.out, 'results.jsonl')
        done = [json.loads(line) for line in open(path)] if os.path.exists(path) else []
        finished = {(r['name'], r['true'], r['group']) for r in done}
        work = [w for w in work if (w[0][1], w[1], w[2]) not in finished]
        np.random.default_rng(0).shuffle(work)
        with open(path, 'a') as f:
            for r in pool.imap_unordered(proceed, work, chunksize=1):
                done.append(r)
                f.write(json.dumps(r) + '\n')
                f.flush()
    report(done, args.out)


def report(done, out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    groups = [('with room', True, 'with room: true distance'), ('with room', False, 'the same, only restarted'), ('without', True, 'without: true distance')]
    fig, ax = plt.subplots(figsize=(8, 4.5))
    print('\n| continued | runs | valid | shorter by over 0.1% | over 1% | median change | largest | not valid, or stopped |\n|' + '---|' * 8)
    for i, (group, true, label) in enumerate(groups):
        R = [r for r in done if r['group'] == group and r['true'] == true]
        good = [r for r in R if valid(r)]
        change = np.array([100 * (r['after'] / r['before'] - 1) for r in good])
        bad = [f"{r['name']} ({'time' if 'timeout' in r else r.get('error', 'invalid')})" for r in R if not valid(r)]
        if len(change):
            print(f"| {label} | {len(R)} | {len(good)} | {(change < -.1).sum()} | {(change < -1).sum()} | {np.median(change):.3f}% | {change.min():.2f}% | {', '.join(bad)} |")
        for r, c in zip(good, change):
            ax.plot(i + np.random.default_rng(len(r['name']) + int(1e3 * r['before'])).uniform(-.25, .25), max(-c, 1e-4), 'o', ms=5,
                    color=f"C{VALID.index(r['category'])}")
    for k, category in enumerate(VALID):
        ax.plot([], [], 'o', color=f'C{k}', label=category)
    ax.set(yscale='log', ylabel='shortened by (%; at 1e-4: not at all)', title='Finished designs continued from their end')
    ax.set_xticks(range(3), [g[2] for g in groups])
    ax.grid(axis='y', color='0.92')
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'internalEnds.png'), dpi=130)
    for r in sorted((r for r in done if valid(r)), key=lambda r: r['after'] / r['before'])[:8]:
        print(f"{r['name']}, {'true' if r['true'] else 'flat'}: {r['before']:.3f} -> {r['after']:.3f}")


if __name__ == '__main__':
    main()
