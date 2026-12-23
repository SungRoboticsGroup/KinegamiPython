"""
The cost of recording runs (runRecord.py): the same optimizeTreeLength calls
with recording off, with only the per-step history (the light log; a
checkpoint only at step 0), and with checkpoints (the heavy log) every 1, 10
and 100 steps.

Usage:
    python measureRecordingOverhead.py [--out DIR] [--workers N]

Trees: the comparison trees seed0 (4 joints), seed1 (5), seed11 (6), seed3
(7), configurations current + 3 random (seed 7), collisionCheck='staged'; plus
the length-only optimization alone ('never': cheap steps, so the worst case
relatively).  (Before 2026-12-23 the modes were auto and lengthOnly.)
For each call: process CPU time of the whole call, the recording time it
reports (run.recordingCpuSeconds, wall run.recordingSeconds), the record's
size, and whether the result equals the unrecorded one.  Each variant runs
in its own process (in parallel), so CPU times are per call.  Writes
DIR/results.jsonl and DIR/summary.md (default save/recordingOverhead).
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

import argparse
import json
import multiprocessing
import time

import numpy as np

OUT = os.path.join('save', 'recordingOverhead')
TREES = {'seed0_4joints': (0, 4, 0.0), 'seed1_5joints': (1, 5, 0.5), 'seed11_6joints': (11, 6, 0.5),
         'seed3_7joints': (3, 7, 0.7)}
VARIANTS = {'off': dict(record=False), 'light': dict(checkpointEvery=10 ** 9),
            'every1': dict(checkpointEvery=1), 'every10': dict(checkpointEvery=10),
            'every100': dict(checkpointEvery=100)}
MODES = ('never', 'staged')   # collisionCheck


def folderSize(path):
    return sum(os.path.getsize(os.path.join(d, f)) for d, _, fs in os.walk(path) for f in fs)


def runOne(job):
    label, mode, variant, out = job
    import warnings
    warnings.simplefilter('ignore')
    os.environ['KINEGAMI_RUN_DIR'] = os.path.join(out, 'records')
    from dubinsGradientDescent import optimizeTreeLength
    from test_dubinsGradientDescent import randomTree
    from test_tubeClearance import randomConfigurations
    seed, n, branching = TREES[label]
    tree = randomTree(seed, n, branching)
    configurations = randomConfigurations(tree, 3, seed=7)
    kwargs = dict(configurations=configurations, collisionCheck=mode, verifyFinal=False, **VARIANTS[variant])
    wall, cpu = time.perf_counter(), time.process_time()
    result, run = optimizeTreeLength(tree, **kwargs)
    wall, cpu = time.perf_counter() - wall, time.process_time() - cpu
    return dict(label=label, mode=mode, variant=variant, cpu=cpu, wall=wall,
                recordingCpu=run.recordingCpuSeconds, recordingWall=run.recordingSeconds,
                steps=len(run.result.q_history), bytes=folderSize(run.record) if run.record else 0,
                qFinal=run.result.q_final.tolist(), links=run.tree_after.edge_length())


def summarize(records, out):
    by = {(r['label'], r['mode'], r['variant']): r for r in records}
    lines = ["# Recording overhead", "",
             "CPU of the whole call (s); recording CPU as % of the call's CPU without it "
             "(call CPU - recording CPU); 'excl.' = call CPU less recording CPU, as % of the unrecorded "
             "call's CPU (100% = recording fully excluded); size of the record.", "",
             "| tree | mode | variant | call CPU | recording CPU | overhead | excl. vs off | wall overhead | record size | same result |",
             "|---|---|---|---|---|---|---|---|---|---|"]
    for label in TREES:
        for mode in MODES:
            off = by.get((label, mode, 'off'))
            for variant in VARIANTS:
                r = by.get((label, mode, variant))
                if r is None or off is None:
                    continue
                net = r['cpu'] - r['recordingCpu']
                same = np.array_equal(np.array(r['qFinal']), np.array(off['qFinal']))
                lines.append(f"| {label} | {mode} | {variant} | {r['cpu']:.2f} | {r['recordingCpu']:.3f} | "
                             f"{100 * r['recordingCpu'] / net:.2f}% | {100 * net / off['cpu']:.1f}% | "
                             f"{100 * r['recordingWall'] / max(r['wall'] - r['recordingWall'], 1e-9):.2f}% | "
                             f"{r['bytes'] / 1e6:.2f} MB | {'yes' if same else 'NO'} |")
    text = "\n".join(lines) + "\n"
    with open(os.path.join(out, 'summary.md'), 'w') as f:
        f.write(text)
    print(text)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--out', default=OUT)
    parser.add_argument('--workers', type=int, default=10)
    args = parser.parse_args()
    os.makedirs(args.out, exist_ok=True)
    jobs = [(label, mode, variant, args.out) for label in TREES for mode in MODES for variant in VARIANTS]
    records = []
    with open(os.path.join(args.out, 'results.jsonl'), 'w') as f, \
            multiprocessing.get_context('spawn').Pool(args.workers) as pool:
        for record in pool.imap_unordered(runOne, jobs):
            records.append(record)
            f.write(json.dumps(record) + '\n')
            f.flush()
            print(record['label'], record['mode'], record['variant'], f"{record['cpu']:.1f} s", flush=True)
    summarize(records, args.out)


if __name__ == '__main__':
    main()
