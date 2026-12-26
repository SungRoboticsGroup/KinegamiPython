"""testCases.py: .venv/bin/python test_testCases.py  (all cases: testCases.py --check)"""
import warnings

import numpy as np

import testCases


def testValidCategories():
    """The first two cases of each valid category are rebuilt as in the
    manifest, without collisions, with turns below pi and as many joints as
    their names say; wafrNeutral has the neutral configuration alone."""
    for category in testCases.VALID:
        for name in testCases.names(category)[:2]:
            case = testCases.load(name)             # (raises if invalid or of another length)
            assert case.category == category and not case.labels
            assert not any(testCases.collisions(case.tree, case.configurations)), name
            assert testCases.largestTurn(case.tree) < np.pi, name
            assert len(case.configurations) == (1 if category == 'wafrNeutral' else 4)
            real = sum(type(j).__name__ != 'Waypoint' for j in case.tree.Joints)
            assert name.endswith(f'_{real}joints'), (name, real)
            if category in testCases.CHAINS:
                assert all(len(c) <= 1 for c in case.tree.Children), name
    return f'{len(testCases.VALID)} categories'


def testInvalidCases():
    """Every kind of label has a case, and what the label says is so."""
    from dubinsGradientDescent import optimizeTreeLength
    entries = testCases.manifest()['invalid']
    labels = sorted({l for e in entries for l in e['labels']})
    assert all(e['labels'] for e in entries) and len(labels) == 6, labels
    for label in labels:
        e = min((e for e in entries if label in e['labels']), key=lambda e: e['length'] or 0)
        case = testCases.load(e['name'])
        if label == 'turn of pi or more':
            assert case.tree is None
        elif label == 'joints off their axes':
            r = optimizeTreeLength(case.tree, collisionCheck='never', q_initial=case.q_initial, record=False,
                                   max_iter_before_final_pass=1)[1].result
            assert r.constraint_error_history[0] > 1e-4
        elif label == testCases.ONLY_ROUND:
            assert label in testCases.collisionLabels(case.tree, case.configurations), e['name']
        elif label.startswith('collides'):
            counts = testCases.collisions(case.tree, case.configurations)
            assert counts[0] if 'neutral' in label else any(counts[1:]), (e['name'], counts)
    return ', '.join(labels)


def testChangedConstructionRefused():
    """A case built to another length than the manifest's is refused."""
    name = testCases.names('gimbalChain')[0]
    kept = testCases.manifest
    changed = kept()
    changed['gimbalChain'][0]['length'] *= 1.001
    testCases.manifest = lambda: changed
    try:
        testCases.load(name)
    except ValueError as e:
        assert 'construction has changed' in str(e)
        return 'refused'
    finally:
        testCases.manifest = kept
    raise AssertionError('not noticed')


if __name__ == '__main__':
    warnings.simplefilter('ignore')
    tests = [testValidCategories, testInvalidCases, testChangedConstructionRefused]
    failed = 0
    for test in tests:
        try:
            print(f'PASS {test.__name__}  {test()}')
        except Exception as e:
            failed += 1
            print(f'FAIL {test.__name__}: {type(e).__name__}: {e}')
    print(f'{len(tests) - failed}/{len(tests)} passed')
    raise SystemExit(bool(failed))
