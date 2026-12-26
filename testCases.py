"""Test cases for the link-length optimizer, by category.

    .venv/bin/python testCases.py --build [--count 40] [--workers 10]   (re)write testCases/manifest.json
    .venv/bin/python testCases.py --check [--workers 10]                rebuild every case and compare with it
    .venv/bin/python testCases.py --plot                                testCases/categories.png
    .venv/bin/python testCases.py --show randomTree201 [--save FILE]    a case's data; save it for viewConfigurations.py

Valid categories.  "Valid": no KinematicTree collision in any of the case's
configurations, and no link turning by pi or more.
- gimbalChain   serial chains built by the gimbal algorithm (KinematicChain.
                appendGeneralizedGimbal) from random joint axes.
- randomChain   serial chains whose joints are placed at random poses.
- wafrNeutral   trees built by the WAFR 2024 algorithm (makeKinematicTree) from
                random joint axes, with the neutral configuration (every state 0)
                only: the one the construction guarantees.
- wafrTree      the same, with 3 random configurations as well: kept only if
                the tree happens to be valid in them.  The same seed is the same
                tree in both.
- randomTree    trees whose joints are placed at random poses.
The other categories have the chain or tree as given plus 3 random configurations
(as given, a gimbal chain's prismatic joints are fully extended).

Random poses: uniform in a cube of side 10 r.  Filtering whole designs would leave
nearly none (0 of 60 chains of 7 joints), so joints are placed one at a time, and
one that makes the design so far invalid is drawn again, up to TRIES times, before
the design is started over (and a seed given up after DRAWS).  So later joints lie more toward the outside than
independent poses would.  The joints are kept in testCases/placed/ (delete to draw anew).

invalid: what the optimizer does not have to handle, kept for testing and to find
ways it could fail.  Never pool them with the others.  Each has labels:
- 'collides in neutral', 'collides in other configurations';
- 'only in an outward round end': and all those collisions are with the hemisphere past the
  root's or a leaf's end (KinematicTree.isOutward), none if that end were flat;
- 'turn of pi or more': cannot be built as a KinematicTree at all (tree is None);
- 'joints off their axes': a state (q_initial, for optimizeTreeLength) from the
  middle of a descent that misses the node conditions;
- 'tubes pass through each other': a length-only result no descent can untangle.

manifest.json lists the cases with each one's length as built.  load() rebuilds a case
from its seed and refuses it if the length differs: a change to a construction
silently changes every case (as the changes of 2026-12-25 and 2026-12-26 did to WAFR trees)."""
import argparse
import json
import os
import sys
import warnings
from dataclasses import dataclass, field
from multiprocessing import Pool
from typing import Optional

import numpy as np

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'testCases')
MANIFEST = os.path.join(HERE, 'manifest.json')
VALID = ('gimbalChain', 'randomChain', 'wafrNeutral', 'wafrTree', 'randomTree')
CHAINS = ('gimbalChain', 'randomChain')
FIRST_SEED = {'gimbalChain': 300, 'randomChain': 600, 'wafrNeutral': 200, 'wafrTree': 200, 'randomTree': 700}
CUBE = 10                   # random poses: side of the cube (r = 1)
TRIES = 60                  # ... draws of one joint before starting over
DRAWS = 300                 # ... and in all, before giving the seed up
BRANCHING = 0.5             # randomTree: probability of branching (as randomTree.py)


@dataclass
class Case:
    name: str
    category: str
    tree: object                        # KinematicTree (None: cannot be built)
    configurations: list
    labels: list = field(default_factory=list)      # what is wrong with it (invalid cases)
    note: str = ''
    q_initial: Optional[np.ndarray] = None          # start from this state instead of the tree's own


def jointCount(category, seed):
    """4-8 real joints for chains, 4-10 for trees."""
    return 4 + seed % (5 if category in CHAINS else 7)


def nameOf(category, seed):
    return f'{category}{seed}_{jointCount(category, seed)}joints'


def _draw(rng):
    """(type, 4x4 pose) of a random joint."""
    from spatialmath import SE3
    bounds = (-CUBE / 2, CUBE / 2)
    pose = SE3.Rand(xrange=bounds, yrange=bounds, zrange=bounds)
    return int(rng.integers(3)), pose.A.tolist()


def _joint(kind, pose):
    from spatialmath import SE3
    from KinematicTree import CoaxialRevolute, Prismatic, TransverseRevolute
    pose = SE3(np.array(pose), check=False)     # (the joint types of test_dubinsGradientDescent.randomTree)
    if kind == 0:
        return TransverseRevolute(r=1., Pose=pose, minAngle=-np.pi / 2, maxAngle=np.pi / 2)
    if kind == 1:
        return CoaxialRevolute(r=1., Pose=pose, neutralLength=2, minAngle=-np.pi / 2, maxAngle=np.pi / 2)
    return Prismatic(r=1., neutralLength=3, minLength=1, maxLength=5, Pose=pose)


def collisions(tree, configurations):
    from benchmarkCollisionAvoidance import startCollisions
    return startCollisions(tree, configurations)


ONLY_ROUND = 'only in an outward round end'


def collisionLabels(tree, configurations):
    """What the tree's collisions make it (see the module docstring)."""
    from KinematicTree import KinematicTree
    counts = collisions(tree, configurations)
    labels = ['collides in neutral'] * bool(counts[0]) + ['collides in other configurations'] * any(counts[1:])
    if labels:
        isOutward = KinematicTree.isOutward
        KinematicTree.isOutward = lambda self, node, which: False
        try:
            if not any(collisions(tree, configurations)):
                labels.append(ONLY_ROUND)
        finally:
            KinematicTree.isOutward = isOutward
    return labels


def _newJointCollides(tree, columns):
    """Whether the last joint or its link collides in any configuration (columns:
    each joint's states); the rest was checked when it was placed."""
    import copy
    for configuration in zip(*columns):
        moved = copy.deepcopy(tree)
        moved.setConfiguration(list(configuration))
        if moved.detectCollisions(specificJointIndex=len(tree.Joints) - 1):
            return True
    return False


def largestTurn(tree):
    return max(max(link.path.theta1, link.path.theta2) for link in tree.Links[1:])


def randomPlacement(seed, n, branching, checked=True):
    """(tree, configurations, [(parent, type, pose)]): joints at random poses, joined by their shortest
    links; checked: each joint drawn again until the design so far is valid
    (else a link that cannot be built raises ValueError)."""
    import copy
    from KinematicTree import KinematicTree
    rng = np.random.default_rng(seed)
    np.random.seed(seed)                # SE3.Rand uses numpy's global generator

    def states(joint):
        return [0.] + [float(rng.uniform(*joint.stateRange())) for _ in range(3)]
    draws = 0
    while draws < DRAWS:
        drawn = [(-1, *_draw(rng))]
        root = _joint(*drawn[0][1:])
        tree, columns = KinematicTree(root, maxAnglePerElbow=np.pi / 10), [states(root)]
        while len(tree.Joints) < n:
            i = len(tree.Joints)
            leaves = [k for k in range(i) if not tree.Children[k]]
            inner = [k for k in range(i) if tree.Children[k]]
            choices = inner if branching and i > 1 and rng.random() < branching else leaves
            parent = int(choices[rng.integers(len(choices))])
            for _ in range(TRIES if checked else 1):
                draws += 1
                new = _draw(rng)
                joint, trial = _joint(*new), copy.deepcopy(tree)
                column = states(joint)
                try:
                    trial.addJoint(parent, joint, relative=False, fixedPosition=True, fixedOrientation=True, safe=False)
                except ValueError:
                    if not checked:
                        raise
                    continue
                if not checked or not _newJointCollides(trial, columns + [column]):
                    tree, columns = trial, columns + [column]
                    drawn.append((parent, *new))
                    break
            else:
                break                   # start over
        else:
            configurations = [list(row) for row in zip(*columns)]
            if not checked or not any(collisions(tree, configurations)):        # (the whole design once more)
                return tree, configurations, drawn
    raise RuntimeError(f'seed {seed}: no valid placement of {n} joints')


def placed(drawn):
    """randomPlacement's tree, from the joints it ended with."""
    from KinematicTree import KinematicTree
    tree = KinematicTree(_joint(*drawn[0][1:]), maxAnglePerElbow=np.pi / 10)
    for parent, kind, pose in drawn[1:]:
        tree.addJoint(parent, _joint(kind, pose), relative=False, fixedPosition=True, fixedOrientation=True, safe=False)
    return tree


def build(category, seed):
    """The case of this seed, valid or not (labels says); a random placement
    from its file if there is one (drawing takes a minute)."""
    from test_dubinsGradientDescent import randomChain, randomTree
    from test_tubeClearance import randomConfigurations
    n = jointCount(category, seed)
    if category == 'gimbalChain':
        tree = randomChain(seed, n)
        configurations = randomConfigurations(tree, 3, seed=7)
    elif category in ('wafrNeutral', 'wafrTree'):
        from benchmarkCollisionAvoidance import spec
        tree = randomTree(seed, n, spec(seed, (4, 10))[2])
        configurations = [[0.] * len(tree.Joints)]
        if category == 'wafrTree':
            configurations += randomConfigurations(tree, 3, seed=7)[1:]
    else:
        path = os.path.join(HERE, 'placed', f'{nameOf(category, seed)}.json')
        if os.path.exists(path):
            with open(path) as f:
                d = json.load(f)
            tree, configurations = placed(d['joints']), d['configurations']
        else:
            tree, configurations, drawn = randomPlacement(seed, n, BRANCHING if category == 'randomTree' else 0.)
            os.makedirs(os.path.dirname(path), exist_ok=True)
            with open(path, 'w') as f:
                json.dump(dict(joints=drawn, configurations=configurations), f)
    return Case(nameOf(category, seed), category, tree, configurations, collisionLabels(tree, configurations))


def manifest():
    with open(MANIFEST) as f:
        return json.load(f)


def length(tree):
    from dubinsGradientDescent import toPathTree
    return toPathTree(tree).edge_length()


def _entry(name):
    for category, entries in manifest().items():
        for e in entries:
            if name in (e['name'], e['name'].split('_')[0]):
                return category, e
    raise KeyError(f'no test case {name}')


def names(category):
    return [e['name'] for e in manifest()[category]]


def load(name) -> Case:
    """The case of this name ('randomTree201_5joints' or 'randomTree201')."""
    category, e = _entry(name)
    if category == 'invalid':
        case = _loadInvalid(e)
    else:
        case = build(category, e['seed'])
        if case.labels:
            raise ValueError(f"{e['name']} is no longer valid: {case.labels}")
    if case.tree is not None and abs(length(case.tree) - e['length']) > 1e-4 * max(1., e['length']):
        raise ValueError(f"{e['name']} is now built {length(case.tree):.4f} long, {e['length']:.4f} in the manifest: "
                         "its construction has changed (testCases.py --build makes a new manifest; old results do not compare)")
    return case


def _state(e):
    """The saved q_initial of an invalid case, if it has one."""
    if 'q' not in e:
        return None
    with open(os.path.join(HERE, 'invalid', e['q'])) as f:
        return np.array(json.load(f))


def _loadInvalid(e):
    from KinematicTree import loadKinematicTree
    from test_tubeClearance import randomConfigurations
    q, tree, configurations = None, None, []
    if e['from'] == 'file':
        tree = loadKinematicTree(os.path.join(HERE, 'invalid', e['file']))
        configurations = randomConfigurations(tree, 3, seed=7)
        q = _state(e)
    elif e['from'] == 'placement':
        try:
            tree, configurations, _ = randomPlacement(e['seed'], e['joints'], e['branching'], checked=False)
        except ValueError:              # (a turn of pi or more)
            pass
    else:
        case = build(e['from'], e['seed'])
        tree, configurations = case.tree, case.configurations
        q = _state(e)
    return Case(e['name'], 'invalid', tree, configurations, e['labels'], e.get('note', ''), q)


# ---------------------------------------------------------------------------
# Building the manifest
# ---------------------------------------------------------------------------

def _try(job):
    category, seed = job
    warnings.simplefilter('ignore')
    try:
        case = build(category, seed)
    except Exception as error:
        return category, seed, None, [f'{type(error).__name__}: {error}'.split('\n')[0][:100]], None
    return category, seed, length(case.tree), case.labels, float(np.degrees(largestTurn(case.tree)))


def _placed(job):
    seed, joints, branching = job
    warnings.simplefilter('ignore')
    try:
        tree, configurations, _ = randomPlacement(seed, joints, branching, checked=False)
    except ValueError as error:
        return job, None, ['turn of pi or more'] if '>= pi' in str(error) else [str(error).split('\n')[0]]
    return job, length(tree), collisionLabels(tree, configurations)


def buildManifest(count, workers):
    out, invalid = {}, []
    with Pool(workers) as pool:
        for category in VALID:
            entries, seed = [], FIRST_SEED[category]
            while len(entries) < count:
                more = count - len(entries)
                for _, s, l, labels, turn in pool.imap(_try, [(category, seed + i) for i in range(more)], chunksize=1):
                    if l is not None and not labels:
                        entries.append(dict(name=nameOf(category, s), seed=s, length=l, largestTurn=round(turn, 1)))
                    else:
                        print(f'  {nameOf(category, s)}: {labels}', flush=True)
                        alike = [e for e in invalid if e['from'] == category and (ONLY_ROUND in e['labels']) == (ONLY_ROUND in labels)]
                        if l is not None and len(alike) < (3 if ONLY_ROUND in labels else 10):
                            invalid.append({'name': 'invalid-' + nameOf(category, s), 'from': category, 'seed': s,
                                            'length': l, 'labels': labels})
                seed += more
            out[category] = entries
            print(f'{category}: {count} of {seed - FIRST_SEED[category]} seeds', flush=True)
        for e in invalid:                   # (of the seeds that failed)
            e['name'] = e['name'].replace('invalid-', 'invalid-roundEnd-') if ONLY_ROUND in e['labels'] else e['name']
        for kind, branching in (('chain', 0.), ('tree', BRANCHING)):       # random placement without the filter
            kept = {}
            for (s, n, _), l, labels in pool.imap(_placed, [(s, 4 + s % 4, branching) for s in range(800, 840)]):
                key = tuple(labels)
                if labels and kept.get(key, 0) < 3:
                    kept[key] = kept.get(key, 0) + 1
                    invalid.append({'name': f'invalid-{kind}{s}_{n}joints', 'from': 'placement', 'seed': s, 'joints': n,
                                    'branching': branching, 'length': l, 'labels': labels})
    with open(os.path.join(HERE, 'invalid', 'saved.json')) as f:         # those that cannot be made again
        invalid += json.load(f)
    out['invalid'] = invalid
    with open(MANIFEST, 'w') as f:
        json.dump(out, f, indent=1)
    print(f'invalid: {len(invalid)}\nWrote {MANIFEST}')


def _check(name):
    warnings.simplefilter('ignore')
    try:
        case = load(name)
        if case.category == 'invalid' and case.tree is not None and case.q_initial is None and 'tubes pass through each other' not in case.labels:
            c = collisions(case.tree, case.configurations)
            assert bool(c[0]) == ('collides in neutral' in case.labels), (name, c)
            assert any(c[1:]) == ('collides in other configurations' in case.labels), (name, c)
            assert (ONLY_ROUND in case.labels) == (ONLY_ROUND in collisionLabels(case.tree, case.configurations)), name
        return name, None
    except Exception as error:
        return name, f'{type(error).__name__}: {error}'


def plot(path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from dubinsGradientDescent import toPathTree
    M = manifest()
    fig = plt.figure(figsize=(17, 8.5))
    rows = list(VALID) + ['invalid']
    for i, category in enumerate(rows):
        entries = [e for e in M[category] if e['length'] is not None]
        e = min(entries, key=lambda e: abs(int(e['name'].split('_')[1][:-6]) - 6)) if category != 'invalid' else next(
            e for e in entries if e['from'] == 'placement' and 'collides in neutral' in e['labels'])
        case = load(e['name'])
        ax = fig.add_subplot(2, 6, i + 1, projection='3d')
        case.tree.setConfiguration(list(case.configurations[0]))
        for link in case.tree.Links[1:]:
            points = np.array(link.interpolate(40))
            ax.plot(*points.T, color='0.45', lw=3, solid_capstyle='round')
        for joint in case.tree.Joints:
            if type(joint).__name__ != 'Waypoint':
                a, b = joint.ProximalFrame().t, joint.DistalFrame().t
                ax.plot(*np.array([a, b]).T, color='C3', lw=6, solid_capstyle='butt')
        ax.set_aspect('equal')
        ax.set_title(f"{category}\n{e['name'].replace('invalid-', '')}" + ('\n' + '\n'.join(e['labels']) if category == 'invalid' else ''), fontsize=9)
        ax.tick_params(labelsize=6)
        ax = fig.add_subplot(2, 6, i + 7)
        n = np.array([int(x['name'].split('_')[1][:-6]) for x in entries if x['name'].endswith('joints')])
        l = np.array([x['length'] for x in entries if x['name'].endswith('joints')])
        ax.plot(n + np.linspace(-.2, .2, len(n)), l, 'o', ms=4, color='C3' if category == 'invalid' else 'C0')
        ax.set(xlabel='joints', yscale='log', ylim=(8, 3000), xlim=(3, 11), title=f'{len(M[category])} cases')
        ax.grid(color='0.92')
        ax.set_axisbelow(True)
        if i == 0:
            ax.set_ylabel('total link length as built (r)')
    fig.suptitle('Test cases by category: an example in its first configuration (joints red), and the lengths', y=.99)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    print(f'Wrote {path}')


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--build', action='store_true')
    p.add_argument('--check', action='store_true')
    p.add_argument('--plot', action='store_true')
    p.add_argument('--show')
    p.add_argument('--save', help='with --show: write FILE.tree and FILE_configs.json')
    p.add_argument('--count', type=int, default=40, help='cases per valid category')
    p.add_argument('--workers', type=int, default=10)
    args = p.parse_args()
    if args.build:
        buildManifest(args.count, args.workers)
    if args.check:
        with Pool(args.workers) as pool:
            R = list(pool.imap_unordered(_check, [e['name'] for c in manifest().values() for e in c]))
        bad = [r for r in R if r[1]]
        print('\n'.join(f'{n}: {e}' for n, e in bad) or f'all {len(R)} cases as in the manifest')
        sys.exit(bool(bad))
    if args.plot:
        plot(os.path.join(HERE, 'categories.png'))
    if args.show:
        case = load(args.show)
        print(f'{case.name} ({case.category}): {case.labels or "valid"} {case.note}')
        if case.tree is not None:
            print(f'{len(case.tree.Joints)} joints (waypoints included), {len(case.configurations)} configurations, length {length(case.tree):.2f}')
            if args.save:
                case.tree.save(args.save + '.tree', saveDir=False)
                with open(args.save + '_configs.json', 'w') as f:
                    json.dump([list(map(float, c)) for c in case.configurations], f)
                print(f'.venv/bin/python viewConfigurations.py {args.save}.tree --configs {args.save}_configs.json')


if __name__ == '__main__':
    main()
