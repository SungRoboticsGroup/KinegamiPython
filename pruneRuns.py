"""
Prune optimizeTreeLength run records (runRecord.py), which accumulate: one directory per
call under save/runs (or $KINEGAMI_RUN_DIR, or a script's DIR/runs).

Usage:
    python pruneRuns.py [--root save/runs ...] [--older-than DAYS] [--max-total GB] [--delete]

A run record is a directory directly under a root that holds call.pkl; anything else
(other files, directories without call.pkl) is never touched.  A record's age is that
of its latest change (the newest modification time of anything in it).

Chosen for removal, oldest first:
    --older-than DAYS   records last changed more than DAYS days ago
    --max-total GB      the oldest records, until the rest fit in GB (over all roots)
(both: the union.)  Records changed within the last --keep-recent hours (default 1)
are never chosen: they may belong to a run still going.

Without --delete this only lists what would go and the space it frees (a dry run).
With neither --older-than nor --max-total it lists every record and the total.
"""
import argparse
import os
import shutil
import sys
import time


def isRecord(path: str) -> bool:
    return os.path.isdir(path) and os.path.isfile(os.path.join(path, 'call.pkl'))


def recordStats(path: str):
    """(size in bytes, latest modification time) of everything in the record."""
    size, latest = 0, os.path.getmtime(path)
    for folder, _, files in os.walk(path):
        latest = max(latest, os.path.getmtime(folder))
        for name in files:
            try:
                st = os.lstat(os.path.join(folder, name))
            except OSError:
                continue
            size += st.st_size
            latest = max(latest, st.st_mtime)
    return size, latest


def findRecords(roots):
    """[(path, size, latest)] of the run records directly under each root, oldest first."""
    records = []
    for root in roots:
        if not os.path.isdir(root):
            continue
        for name in os.listdir(root):
            path = os.path.join(root, name)
            if isRecord(path):
                records.append((path,) + recordStats(path))
    return sorted(records, key=lambda r: r[2])


def choose(records, olderThanDays=None, maxTotalBytes=None, keepRecentHours=1.0, now=None):
    """The records to remove (a sublist of records, oldest first)."""
    now = time.time() if now is None else now
    removable = [r for r in records if now - r[2] > keepRecentHours * 3600]
    chosen = set()
    if olderThanDays is not None:
        chosen |= {r[0] for r in removable if now - r[2] > olderThanDays * 86400}
    if maxTotalBytes is not None:
        total = sum(r[1] for r in records) - sum(r[1] for r in records if r[0] in chosen)
        for r in removable:
            if total <= maxTotalBytes:
                break
            if r[0] not in chosen:
                chosen.add(r[0])
                total -= r[1]
    return [r for r in records if r[0] in chosen]


def prune(roots, olderThanDays=None, maxTotalBytes=None, delete=False, keepRecentHours=1.0, out=sys.stdout):
    """List (and with delete, remove) the chosen records; returns them."""
    records = findRecords(roots)
    total = sum(r[1] for r in records)
    if olderThanDays is None and maxTotalBytes is None:
        for path, size, latest in records:
            print(f"{time.strftime('%Y-%m-%d %H:%M', time.localtime(latest))}  {size / 1e6:9.1f} MB  {path}", file=out)
        print(f"{len(records)} records, {total / 1e9:.3f} GB", file=out)
        return []
    chosen = choose(records, olderThanDays, maxTotalBytes, keepRecentHours)
    for path, size, latest in chosen:
        print(f"{'removing' if delete else 'would remove'}  "
              f"{time.strftime('%Y-%m-%d %H:%M', time.localtime(latest))}  {size / 1e6:9.1f} MB  {path}", file=out)
        if delete:
            shutil.rmtree(path)
    freed = sum(r[1] for r in chosen)
    print(f"{len(chosen)} of {len(records)} records, {freed / 1e9:.3f} of {total / 1e9:.3f} GB"
          f"{' freed' if delete else ' would be freed (dry run; --delete to remove)'}", file=out)
    return chosen


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--root', action='append',
                        help="directory holding run records (repeatable; default save/runs or $KINEGAMI_RUN_DIR)")
    parser.add_argument('--older-than', type=float, metavar='DAYS')
    parser.add_argument('--max-total', type=float, metavar='GB')
    parser.add_argument('--keep-recent', type=float, default=1.0, metavar='HOURS')
    parser.add_argument('--delete', action='store_true')
    args = parser.parse_args()
    roots = args.root or [os.environ.get('KINEGAMI_RUN_DIR', os.path.join('save', 'runs'))]
    prune(roots, args.older_than, None if args.max_total is None else args.max_total * 1e9, args.delete,
          args.keep_recent)


if __name__ == '__main__':
    main()
