"""NewGD's inner loop repairing contacts together: seed251 (10 joints) with
each of the 2026-12-24/25 changes, and inner iterations on all the runs.

    .venv/bin/python repairStudy.py

Reads the 'spots' runs of adaptiveSpeedStudy.py (suites valid, stalled,
stalledAlways) before (BEFORE) and after (AFTER) the change, and seed251 with
one contact spot per pair.  Writes AFTER/repair.png."""
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from contactSpotStudy import stage

BEFORE, AFTER = 'save/overnight/2026-12-24/keepvalid/spots', 'save/overnight/2026-12-25/repair'
fig, (ax, bx) = plt.subplots(1, 2, figsize=(13, 5))
for folder, variant, color, name in ((BEFORE, 'kept', '0.6', 'one contact spot per pair'), (BEFORE, 'spots', 'C1', 'every contact spot'),
                                     (AFTER, 'spots', 'C0', 'every spot, repaired together')):
    h = stage(f'{folder}/stalled/runs/seed251_10joints_{variant}').histories
    ax.plot(h['cumulative_iter_history'], h['path_length_history'], color=color, label=f"{name}: {h['path_length_history'][-1]:.1f}")
ax.set(yscale='log', xlabel='inner-loop iterations', ylabel='total link length (r)', title='seed251_10joints')
ax.legend()
for i, suite in enumerate(('valid', 'stalled', 'stalledAlways')):
    A, B = ({r['label']: r for r in map(json.loads, open(f'{f}/{suite}/results.jsonl')) if r['variant'].lower().endswith('spots')}
            for f in (BEFORE, AFTER))
    x, y = ([R[l]['iterations'] for l in A] for R in (A, B))
    bx.plot(x, y, 'o', ms=5, color=f'C{i}', label=suite)
lim = [400, 2e4]
bx.plot(lim, lim, color='0.6', lw=.8)
bx.set(xscale='log', yscale='log', xlabel='inner-loop iterations before', ylabel='after', title='all runs (below the line: fewer)')
bx.legend()
fig.tight_layout()
fig.savefig(f'{AFTER}/repair.png', dpi=130)
print(f'Wrote {AFTER}/repair.png')
