"""The hexapod and the PUMA arm (robotCases.py) optimized with 'adaptive' and 'staged'.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python robotStudy.py hexapod|layouts|progressive|configurations
        [--workers 10] [--out DIR] [--sizes 1 3 10] [--start gimbal|progressive] [--layouts ...] [--limit SECONDS]

hexapod         neutral only
layouts         the PUMA with each of its 64 joint layouts, neutral only
progressive     the layouts again, from progressiveLayouts.py's designs (DIR/progressive.json), which may
                collide: startCollisions says which do
configurations  the PUMA layouts of DIR/configurations.json (pumaWorkspace.py --layouts), collision-free
                in neutral and the first n configurations of each of its sequences, n in --sizes;
                each result is also checked in the layout's held-out configurations

One process per run, 6 GB at most, shuffled (within a size for configurations, smallest first).
Every result is checked on the rebuilt tree (benchmarkCollisionAvoidance.measure).
DIR/<what>.jsonl gets a line per run (finished runs are skipped on a rerun), DIR/trees/ the starts and
results with their configurations: viewConfigurations.py DIR/trees/X.tree --configs DIR/trees/X_configs.json"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')
import argparse, json, multiprocessing, resource, shutil, signal, time, traceback, warnings
import numpy as np

STRATEGIES = ('adaptive', 'staged')
MEMORY = 6 * 10**9


class Timeout(BaseException):       # (an Exception would be taken for a failure and rescued by keepValid)
    pass


def load(path):
    return [json.loads(l) for l in open(path) if l.strip()] if os.path.exists(path) else []


def valid(r):
    return ('error' not in r and 'timeout' not in r and sum(r['collisions']) == 0 and r['condition'] < 1e-4
            and r['minFlatClearance'] > -6e-4)


def startOf(job, out):
    """(start tree, configurations, held-out configurations)"""
    from robotCases import configurationOf, hexapodTree, pumaChain
    if job['design'] == 'hexapod':
        tree = hexapodTree()
        return tree, [[0.] * len(tree.Joints)], []
    if job.get('progressive'):
        from progressiveLayouts import designFrom
        with open(os.path.join(out, 'progressive.json')) as f:
            d = json.load(f)[job['design']]
        tree = designFrom(job['design'], d['centers'], d['directions'])
    else:
        tree = pumaChain(job['design'])
    configurations, heldOut = [[0.] * len(tree.Joints)], []
    if job.get('n'):
        with open(os.path.join(out, 'configurations.json')) as f:
            q = json.load(f)[job['design']]
        configurations += [configurationOf(tree, x) for x in q['sequences'][job['sequence']][:job['n']]]
        heldOut = [configurationOf(tree, x) for x in q['heldOut']]
    return tree, configurations, heldOut


def runJob(args):
    job, out, limit = args
    warnings.simplefilter('ignore')
    resource.setrlimit(resource.RLIMIT_AS, (MEMORY, MEMORY))
    from benchmarkCollisionAvoidance import measure, startCollisions
    from dubinsGradientDescent import optimizeTreeLength
    from testCases import largestTurn, length
    record = dict(job)
    folder = os.path.join(out, 'runs', job['label'])
    trees = os.path.join(out, 'trees')

    def expired(*_):
        raise Timeout
    signal.signal(signal.SIGALRM, expired)
    try:
        tree, configurations, heldOut = startOf(job, out)
        record.update(start=length(tree), startCollisions=startCollisions(tree, configurations), startTurn=largestTurn(tree))
        os.makedirs(trees, exist_ok=True)
        with open(os.path.join(trees, f"{job['label']}_configs.json"), 'w') as f:
            json.dump(configurations, f)
        tree.save(os.path.join(trees, job['label'].rsplit('_', 1)[0] + '_start.tree'), saveDir=False)
        if os.path.isdir(folder):           # a run of this study cut off: resuming it would mistime it
            shutil.rmtree(folder)
        signal.alarm(limit)
        began = time.time()
        result, run = optimizeTreeLength(tree, configurations=configurations, record=folder, collisionCheck=job['strategy'])
        signal.alarm(0)
        seconds = time.time() - began - run.recordingSeconds - run.verifySeconds
        record.update(measure(result, run, configurations, seconds), used=run.strategy, fallback=run.fallback,
                      attempts=[list(map(str, a)) for a in (run.attempts or [])], largestTurn=largestTurn(result),
                      peakGB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6)
        g = run.result.inequality_min_history
        record['worstOverlap'] = float(np.nanmin(g)) if len(g) else None
        result.save(os.path.join(trees, f"{job['label']}.tree"), saveDir=False)
        if heldOut:
            record['heldOut'] = startCollisions(result, heldOut)
    except Timeout:
        record['timeout'] = limit
    except Exception:
        signal.alarm(0)
        record['error'] = traceback.format_exc()
    return record


def jobsFor(args):
    from robotCases import LAYOUTS
    if args.what == 'configurations':
        with open(os.path.join(args.out, 'configurations.json')) as f:
            chosen = json.load(f)
        jobs = [dict(design=d, n=n, sequence=k, strategy=s, label=f'{d}_{n}configs_seq{k}_{s}')
                for d in (args.layouts or chosen) for n in args.sizes
                for k in range(len(chosen[d]['sequences'])) for s in STRATEGIES]
        if args.start == 'progressive':
            jobs = [dict(j, progressive=True, label=f"{j['design']}_progressive_{j['n']}configs_seq{j['sequence']}_{j['strategy']}") for j in jobs]
    else:
        designs = ['hexapod'] if args.what == 'hexapod' else (args.layouts or LAYOUTS)
        jobs = [dict(design=d, strategy=s, label=f'{d}_{s}') for d in designs for s in STRATEGIES]
        if args.what == 'progressive':
            jobs = [dict(j, progressive=True, label=f"{j['design']}_progressive_{j['strategy']}") for j in jobs]
    order = np.random.default_rng(0).permutation(len(jobs))
    return sorted((jobs[i] for i in order), key=lambda j: j.get('n', 0))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('what', choices=['hexapod', 'layouts', 'progressive', 'configurations'])
    p.add_argument('--out', default='save/overnight/2026-12-27/robots')
    p.add_argument('--workers', type=int, default=10)
    p.add_argument('--limit', type=int, default=3600)
    p.add_argument('--layouts', nargs='+')
    p.add_argument('--start', choices=['gimbal', 'progressive'], default='gimbal', help='configurations: the design to start from')
    p.add_argument('--sizes', nargs='+', type=int, default=[1, 3, 10])
    args = p.parse_args()
    args.out = os.path.abspath(args.out)
    os.makedirs(args.out, exist_ok=True)
    path = os.path.join(args.out, args.what + '.jsonl')
    done = {r['label'] for r in load(path) if 'error' not in r}
    jobs = [j for j in jobsFor(args) if j['label'] not in done]
    print(f'{len(jobs)} runs, {args.workers} workers', flush=True)
    with multiprocessing.get_context('fork').Pool(args.workers, maxtasksperchild=1) as pool:
        for r in pool.imap_unordered(runJob, [(j, args.out, args.limit) for j in jobs]):
            with open(path, 'a') as f:
                f.write(json.dumps(r) + '\n')
            print(r['label'], 'ERROR ' + r['error'][-300:] if 'error' in r else 'timeout' if 'timeout' in r else
                  f"{r['start']:.1f} -> {r['links']:.3f} {'valid' if valid(r) else 'INVALID'} {r['used']} {r['seconds']:.0f} s {r['message'][:50]}",
                  flush=True)
