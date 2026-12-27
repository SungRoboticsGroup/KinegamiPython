# Handoff: integrating the NewGD Dubins path optimizer

Notes carried over from Claude Code sessions in the NewGD repository, for
bringing its optimizer (or its core ideas) into KinegamiPython.  Written
2026-12-21; updated the same day once the submodule was set up, and again
with collision avoidance; on 2026-12-22 with run records, the clearance's
error budget and the new defaults (margin 0, contact tolerance 6e-4 r).
Open problems: "Known issues" and "Next steps" at the end.

## Where the source is
- Repository: https://github.com/SungRoboticsGroup/DubinsPathOptimization
- **Here it is the git submodule `external/DubinsPathOptimization`**
  (pinned at `9575dbd`, not pushed yet, the NewGD branch `inequality-constraints`:
  inequality constraints, giving up on unreachable feasible sets, starting
  from a recorded state, recording and resuming, the `Custom` stopping
  rule, `keep_feasible`; pushed up to `f1cfe17`, not
  merged into NewGD's `main`; push it before pushing a KinegamiPython commit
  that pins a newer commit of it), installed into `.venv` in editable mode as the
  package `dubins_gd` (`requirements.txt` has
  `-e ./external/DubinsPathOptimization`).  After `git pull` in the
  submodule, commit the new pin here.
- NewGD changes are made and committed in the submodule checkout itself
  (on `inequality-constraints`).  Other checkouts: a WSL clone at
  `/home/daniel/collisions/DubinsPathOptimization` (on `main`; its `.venv`
  holds NewGD's pinned versions and pytest: run NewGD's tests in the
  submodule with that interpreter), and the user's Windows checkout on OneDrive,
  reachable from WSL at
  `/mnt/c/Users/danie/OneDrive - PennO365/sunglab/sunglab/kinegami/Gradients/NewGD`.
  Git from WSL is very slow there and reports every file as modified (CRLF
  line endings only); prefer the WSL clone.
- NewGD's `main` (last commit `b28fd66`) has everything except region
  constraints and the `inequality-constraints` work above.
  Its `README.md` is the up-to-date description of the model, math and
  algorithm, including the tree design (sections "Tree-Shaped Paths",
  "Trees: shared node variables", "Rows and Jacobian in a tree", and the
  open questions).  Read it rather than older design docs
  (`DubinsOptimizationDesign.md` is out of date; `BRANCHING_PLAN.md` was
  folded into the README and deleted).
- **Package layout (since `b28fd66`):** the optimizer is the package
  `dubins_gd/` (`dubins_chain`, `kinematics`, `constraints`, `path_tree`,
  `stopping`, `path_optimizer`, with relative imports); its `__init__.py`
  re-exports the API for building and optimizing a path or tree
  (`from dubins_gd import PathTree, OnAxis, optimize_tree, ...`).  It
  depends only on numpy, scipy and spatialmath-python.  Examples, plotting,
  experiments, logging and tests stay at the NewGD repository root.  The
  move was made because the flat top-level modules clashed with this repo
  (`kinematics.py` vs `Kinematics.py` on case-insensitive file systems,
  `examples.py` vs `examples/`).  NewGD's `algorithm_hash` was kept
  unchanged across the move (`c52dc150f278`), and a sweep run matched the
  pre-move code bit for bit.
- Region constraints are only on the NewGD branch `region_constraints`
  (`bccd477`), which predates the package move and would need rebasing onto
  it.  **Not needed here for now** (the user may return to them).  They keep
  a node's position in a sphere or convex polytope, orientation free; the
  branch's `REGION_CONSTRAINTS_PLAN.md` lists open problems.

## The model in brief
- A 3D Dubins path is a virtual serial manipulator of 1-DOF segments:
  `RxSegment` (roll about the forward axis), `ArcYSegment` (arc of fixed
  radius curving toward local +y, angle in [0, pi]) and `TxSegment`
  (straight, length > 0).  A CSC section is Rx, ArcY, Tx, Rx, ArcY, Rx.
- Minimize total length subject to node conditions and joint bounds.  The
  path is split into sections at its constrained nodes: a Gauss-Newton inner
  loop enforces the conditions, and an outer null-space projected gradient
  step (active-set bounds) shortens the path.  The README's "Why the path is
  split" explains why it is not one chain.
- Trees: `dubins_gd.PathTree` is a directed tree of paths.  Nodes carry a
  condition: `Pinned`, `OnAxis`, `Free` (6 DOF) or `PinnedToParent`; edges
  are Dubins sections.  Entry points: `dubins_gd.optimize_tree(tree)` and
  `dubins_gd.optimize_path(chain, constraints)` (a single path, run as a
  tree).  See the README's Quick Start and Code Layout.

## Design decisions to keep (made with the user, 2026-11-17)
- Nodes are frames that are axis-constrained and/or branch points.  Frames
  match in all 6 DOF at nodes; roll matters.  When roll freedom is wanted,
  it comes from an Rx joint on the edge.
- A node can be both a branch point and axis-constrained.  An unconstrained
  branch point is free (6 DOF).
- Joint modules have static geometry: incoming edges meet the module's
  proximal pose and outgoing edges start from its distal pose (modelled as
  fixed segments around the node frame).  In examples, module segments are
  1-4x the turning radius.
- Terminology: a **waypoint** is a node with no fixed segments, where edges
  join directly (proximal = node = distal frame).
- Leaves are pinned in world coordinates by default; alternatively pinned
  relative to the parent node, or axis-constrained.
- Trees only: no joins (several incoming edges) or cycles unless asked for.
- Objective: total length, summed equally over all edges.

## Frame conventions (important at the boundary)
- **Dubins frames** describe link and joint *shapes*: x = forward/tangent.
  NewGD works entirely in these, and **KinegamiPython uses the same
  convention** (`LinkCSC` takes the path direction from column 0 of its
  start and end Dubins poses), so nothing needed changing in NewGD.
- **Joint frames** describe the linkage's actual kinematics: z = axis of
  motion.
- In KinegamiPython a joint's Dubins frames (`DubinsFrame`,
  `ProximalDubinsFrame`, `DistalDubinsFrame`) are its joint frames with the
  columns cycled so that the path direction, column `pathIndex()`, comes
  first (`dubinsColumnOrder`).  So the joint's z axis is Dubins z, y or x
  for `pathIndex()` 0, 1 or 2.  With the node frame set to the joint's
  `DubinsFrame()`, the matching `OnAxis` axis is `'zyx'[pathIndex()]`.
- The proximal and distal frames are the joint pose moved back and forward
  by `neutralLength/2` along the path direction (the distal one also moved
  by the joint state), which corresponds to fixed `TxSegment`s of that
  length on the node, at the neutral state.
- Keep the optimizer's *virtual* joints (path segments) clearly separate
  from the linkage's *actual* joints and links.  Constraint axes support x
  (Dubins frame), z (joint frame) or any axis, not one hard-coded
  convention (`AxisConstraint` and `OnAxis` take `axis=`).

## Mapping KinegamiPython to NewGD
| KinegamiPython | NewGD |
|---|---|
| `KinematicTree`: joints (nodes), links from parent distal to child proximal Dubins frames | `PathTree`: nodes, edges from D_u to P_v |
| Joint, free to slide along and rotate about its z axis (as PSO does) | `OnAxis` node (2 variables), with the joint's fixed geometry as `proximal` / `distal` segments |
| Tip with `fixedToParent=True` (a tool bolted onto the joint before it) | `PinnedToParent` node: its pose relative to that joint never changes |
| Waypoint (6-DOF in PSO) | internal `Free` node |
| `LinkCSC` / `PathCSC` (from `shortestCSC`; roll absorbed by twist angles) | an edge's CSC section Rx, ArcY, Tx, Rx, ArcY, Rx |

Differences still to settle:
- **Collisions:** NewGD minimizes length only.  The PSO optimizer here
  requires collision freedom in every listed configuration.
- **Objective:** PSO's `linkLoss` uses squared link lengths by default
  (`power=2`); NewGD sums lengths.
- **Discrete choices:** PSO also tries each joint with its z axis reversed,
  which gradient descent cannot do.
- **Overlap at branch points:** sibling edges leave a node with the same
  tangent (a NewGD open question).

## Repository roles
- NewGD stays about general Dubins paths: abstract example names, no
  linkage-specific shapes or terms.  Application framing (linkages, joints,
  modules) belongs here in KinegamiPython.  The user's preference is to keep
  NewGD a self-contained, general submodule, integrating more closely (or
  porting ideas into this repo's data structures) only if that proves
  necessary.

## Adapter (`dubinsGradientDescent.py`)
`toPathTree(tree)`, `fromPathTree(tree, pathTree)` and
`optimizeTreeLength(tree, ...)`; tests in `test_dubinsGradientDescent.py`
(`python test_dubinsGradientDescent.py`).  Its module docstring gives the
mapping and the node conditions.  Points worth knowing:
- Links are rebuilt from each edge's own CSC section (`pathFromEdge`), not
  with `shortestCSC`, which could pick a different CSC.
- A joint's proximal and distal parts become the node's fixed segments: a
  `TxSegment` of `neutralLength/2` at the neutral state, otherwise one fixed
  joint with the exact transform (so trees with nonzero states work, and are
  optimized in that configuration).  Setting the states back to 0 afterwards
  puts every real joint on its original neutral axis.  For length alone the
  configuration makes no difference (each link's ends move together with the
  joint states; the tests check the lengths agree); it will matter once
  collisions are part of the objective.
- Arc upper bounds are `pi - 1e-6`, since `LinkCSC` rejects turns of pi.
- A turn's circle direction (`w1`/`w2`) is arbitrary when the turn angle is
  zero, and the round trip does not keep it; Kinegami uses it only for turns
  above `LinkCSC.EPSILON`.
- `optimizeTreeLength` defaults to NewGD's sweep budget of 50000 iterations;
  `optimize_tree`'s own default of 500 stops random 5-7 joint trees early
  (and, capped at 300, its final pass left a condition error of 2e-3).
- On random 4-7 joint trees (length only, no collisions), runs converge in
  0.5-7 s and shorten the links by 59-94%.  Waypoint (`Free`) nodes turned
  up to 129 deg, past the Euler-angle singularity NewGD warns about at 90 deg
  (README open question "Free node rotation"); the runs still converged.

## Clearance (`tubeClearance.py`)
The first step toward collision handling: the clearance (center-line distance
minus radii) of every pair KinematicTree checks (`collisionCandidates`, same
windows, recomputed from the current link lengths at every evaluation: see
"Stale windows" below), in any number of configurations, with its gradient in the
optimizer's global q (`buildTreeClearance(tree, configurations)` returns a
`TreeClearance`; `.evaluate(q)`).  Validated in `test_tubeClearance.py`
against exact distances computed independently from Kinegami's own geometry,
against finite differences, against `KinematicTree.collision`'s verdicts, and
at the optimizer's result.  Points worth knowing:
- Configurations are fixed rigid motions per body (`bodyTransforms`):
  confirmed numerically, unchanged to 7e-9 after the joints moved along
  their axes.
- Tubes are treated as round-ended, so the clearance is conservative next to
  flat ends: 36 of ~3900 pair verdicts overlapped only for that reason.
- The `PathTree` root has no proximal segments, so the root's proximal part
  is passed separately (`TreeClearance(proximal=...)`).
- Arcs are sampled for an angle of pi, so the chord error (spacing^2/(8r),
  3e-4 r at the default spacing r/20) holds for any q.  Sampling and the
  accuracy it gives: see "Clearance accuracy" below.
- Speed: the closest samples come from k-d trees, Jacobians are computed only
  for the few points around each closest pair, and `evaluate(q, cutoff=...)`
  skips pairs farther apart than the cutoff (bounding boxes, then the k-d
  query's distance bound), measuring the rest exactly as without it.
  `evaluate` runs in three phases: one k-d query per pair for its closest
  samples, then one vectorized closest-point call over every pair in every
  configuration, then the derivatives grouped by object (an edge sample's is
  computed once and rotated per configuration).  On 5-7 joint trees in 4
  configurations: 0.03-0.25 s exact (0.56-2.36 s at first), 0.017-0.049 s
  with a cutoff of 2r.  What is left is the per-pair k-d queries and
  preparing each object per configuration, about a third each.  With every
  structure pair and live windows (51-291 pairs on 4-7 joint trees): 24-349
  ms exact, 19-78 ms with a cutoff of 2r (single-threaded BLAS).  Later
  speed-ups with identical output: see "Clearance speed-ups" below.

## Collision avoidance (`optimizeTreeLength(..., collisionCheck=...)`)
**The API (2026-12-23, user):** one parameter, `collisionCheck`, replaces
`avoidCollisions`, `start`, `search`, `checkEvery` and `stopAtCollision`;
`verifyFinal` replaces `checkCollisions`.  The notes below this paragraph
use the names of their time.

| `collisionCheck` | what it does | before 2026-12-23 |
|---|---|---|
| `'adaptive'` (default) | length-only, checking before any point could have moved 2r since the last check; stops at the first colliding check, bisects back, runs from the state before the first collision | `avoidCollisions=True, start='search', search='periodic'` (`stopAtCollision` on) |
| int N | the same, checking every N-th state | the same with `checkEvery=N` |
| `'always'` | the collision-avoiding run from the tree | `avoidCollisions=True` (`start='tree'`) |
| `'staged'` | length-only to the end; two-stage; if it gives up, the adaptive search and the run from there | `start='auto'` |
| `'binary'` | length-only to the end, binary search for a boundary, run from it | `start='search', search='binary'` |
| `'never'` | length only, may collide | `avoidCollisions=False` (the old default) |

Dropped: `search='linear'` (also from `searchCollisionFree`), and the
periodic search over a finished length-only run (`stopAtCollision=False`;
it found the same state, slower).  A search that finds no collision-free
state falls back to `'always'`.  Names follow: `run.strategy` and the record's
stage folders are `adaptive`, `everyN`, `binary`, `twoStage`, `always` or
`never` (plus `lengthOnly` for the length-only run; formerly `search`,
`direct`, `single`); `run.collisionCheck` is the value asked for.  The
benchmark's variants are `never`, `twoStage`, `always`, `adaptive`,
`staged` (formerly lengthOnly, direct, periodic, auto); the scripts read
old results.jsonl files and tree names (`benchmarkCollisionAvoidance.legacyNames`).
`loadRun` reads old records (`view.collisionCheck` translated by
`legacyCollisionCheck`); `resumeRun` refuses them.

`verifyFinal` (default on except for `'never'`): `KinematicTree.detectCollisions`
once per configuration on the final result (`run.collisions`), an
independent check, never during the run.  It takes 0.2-0.4 s per
configuration; its time is `run.verifySeconds` and every script now leaves
it out of timings, as it does recording.  **Times reported before
2026-12-23 include it** (about 0.5-1.5 s per call at 4 configurations, both
stages of two-stage included), which matters only for the quick runs.

NewGD now takes inequality constraints g(q) >= 0 (its README: "Inequality
constraints"); `clearanceInequality` passes it the clearances of every
pair, in every configuration, within `cutoff` (default 0.5r; 2r before
2026-12-24) of
`margin`.  `demoCollisionAvoidance.py` runs length-only and collision-
avoiding optimization on a test tree and checks the results (node
conditions on the returned tree, exact clearances, `detectCollisions` in
every configuration); `inspectOverlaps.py` draws each overlapping pair
close up with KinematicTree's verdict on it.  What was found:
- **Stall at contacts (fixed in NewGD):** the first outer step stacked
  crossed clearance rows as equalities; a run on `seed1_5joints` cycled
  between three states (Patience, 123.2, 187 s).  With the exact
  projected step it converges by the gradient rule (123.14, 28 s, every
  state feasible, exact clearance >= -3.4e-5, no collisions).
- **Long direct runs were mostly stale windows:** with the windows frozen
  from the sprawling random tree, parts adjacent along the path stayed
  measured against each other as links shortened, and direct runs ended long
  (seed1: 123 against 20.8 length-only; seed0 15.5 against 10.1; seed11 70
  against 17.6; seed5 147 against 39) and slow (11-18 min on 6-7 joints).
  With live windows (below) direct runs on seed0 and seed1 end at 10.095 and
  20.848, collision-free, in 11 and 44 s.  **Two-stage** (length-only
  first, then avoid collisions from its result) gave seed1 20.53; before the
  fixes it failed when the length-only result overlapped deeply (tubes
  through each other, clearances -1.5 to -2 r: seed5 no feasible state in
  10 min, seed8 diverged).  See "Comparison" below for the current results.
- **Infeasible starts (fixed in NewGD):** Patience used to take the initial
  state as its best; from an overlapping start shorter than every feasible
  tree it restored that start (seed3 two-stage: node condition error 0.4).
- **Stale windows (fixed):** which stretch of each pair KinematicTree checks
  depends on the path window (parts less than pi r apart along the path are
  cut back or left out), so on the current link lengths and, for prismatic
  joints, the configuration; `buildTreeClearance` used to freeze it from the
  starting tree (the seed3 two-stage result had 8 pairs a fresh build
  checked and the frozen one did not).  Now `TreeClearance` holds every pair
  of the collision structure (which pairs is a matter of structure only) and
  a window function, recomputed at every `evaluate` in each configuration
  exactly as `collisionCandidates` computes it; windowed pairs measure a
  clipped view of their cut part, its ends interpolated between samples, and
  the gradient includes the ends' motion (the cut point slides as links
  change length: without that term a pair measured at the cut had gradient
  0 against a finite difference of -1).  A pair enters the window at path
  distance pi r, where curvature <= 1/r guarantees a chord >= 2r, so the
  clearance does not jump.  Parts shorter than 1e-5 are not measured, as
  KinematicTree.collision skips them.  Checked in `test_tubeClearance.py`:
  the same pairs measured as KinematicTree in every configuration; built on
  a tree and evaluated after length-only optimization (241 -> 21), equal to
  a fresh build to 4e-9; gradients to 1.4e-8.  `buildTreeClearance` now
  returns the structure pairs; `checkedPairs(tree, pairs)` gives
  KinematicTree's candidate for each in a configuration.
- **Round end caps -> `flatEnds=True` (the default since 2026-12-22):**
  - Measured first (`measureEndCaps.py`): of 317 contacts on the 22
    collision-avoiding results of the six-tree comparison, 250 (79%) were
    set by a round end cap (a closest point at a physical end with the
    other part beyond its end plane); on seed1 and seed3 every contact.
  - What KinematicTree.collision measures is not the true flat-ended
    distance: for a pair without a window, max(d1, d2), d1 the distance
    from part A's center line to part B's flat-ended solid less r_A (A round,
    B flat), d2 the other way round; for a windowed pair d2 alone (the cut
    part round); then it lets parts touch end to end (closest points within
    r of an end of each) unless their end discs cross.
  - `TreeClearance(flatEnds=True)` computes that max(d1, d2) in closed form
    (`flatEndDistance.py`, rewritten 2026-12-22): the signed distance from a
    point to the true flat-ended tube (its arcs, straight and end discs, no
    polylines), minimized over the whole of the other center line, for all
    pairs at once.  Computed for pairs within 2r where it can differ from the
    round clearance (a closest point at a physical end with the other part
    beyond its plane, or a center line inside the other solid); elsewhere the
    round value is used.  max(round, flat), so never below round.  Inside a
    solid it is minus the depth to the nearest surface, end discs included,
    so it is continuous as a center line passes through an end disc.
    Gradient by the envelope theorem, with disc points (and the tube's own
    end points) rigid on the end frames.
  - It replaces a version measured on the polylines, which searched only near
    the round contact (a closer place elsewhere along the tubes could have
    been missed), jumped by r where a center line passed through an end
    disc, and took 15x the round evaluation (median over the 25 benchmark
    two-stage results; now 2.0x, at most 3.1x).
  - Validated (`test_tubeClearance.py`, `plotFlatEndAccuracy.py`,
    `save/flatEnds/accuracy.png`): the distance against an independent
    closed form to 7e-15 (`testFlatDistance`); 515 pairs of the test trees
    within -2.4e-6..+4.5e-5 r of KinematicTree's measure with exact
    flat-ended distances, inside the budget's chord + parallel (4.7e-4 r);
    208/209 verdicts agree with KinematicTree (the 1 is its end-to-end
    exemption); gradients to 1.5e-6; continuity along lines in q
    (`plotFlatEndsContinuity.py`, `save/flatEnds/continuity.png`).
  - **The -5.7e-3..+3.6e-3 r error reported before was the test's, not
    `flatEnds`'s:** the sampled reference took its end tangents from
    first-order differences, which tilted its end discs by half a sample
    angle (up to 6e-3 r).  With second-order ones it is never below the exact
    value and converges to it.  The "arc-end limit" (~2e-3 r near the end of
    an arc of radius r) was the same artefact.  Against the exact measure the
    old polyline version was optimistic by at most 2.7e-4 r on 10392
    separated pairs of the benchmark trees.
  - **Whole joints (tips, end effectors) are capsules** in both the
    clearance (`FrameObject.capsule`) and KinematicTree (`Tip.sdf`,
    `EndEffector.sdf`), a deliberate overapproximation (user, 2026-12-22).
    Before, KinematicTree cut a tip flat at its closed end only and an end
    effector at both, while `flatEnds` cut both ends of either, so it could
    accept a contact KinematicTree reported.  `testWholeJoints`: 84 near
    tips and grippers match to 1.5e-8 r.  Effect on KinematicTree: 4 more
    collisions among 1572 pairs with a tip or gripper placed close to other
    parts, none fewer, none against their own link.  (The benchmark trees
    have neither.)
  - What still differs from KinematicTree: its link sdf underestimates
    outside bends (stricter); turns dropped below `LinkCSC.EPSILON` (below);
    the end-to-end exemption (looser); and the tolerances (error budget).
  - **The end-to-end exemption is not modelled, and need not be:** on the 100
    saved trees of the first flat benchmark (length-only, two-stage, direct,
    periodic) KinematicTree exempts 39 of 532 overlapping pairs, and no tree
    has only exempt overlaps, so modelling it would not have changed the
    validity of any result.  It is also a yes/no rule (a jump), unsuited to
    a gradient.
  - **`trueDistance=True` (an option, off by default; needs `flatEnds`):**
    max(d1, d2) can be below the true distance beside a flat end.  This
    uses D instead: the smallest signed distance from either part's side
    surface (rims included), or an end disc's center, to the other
    flat-ended solid; the distance when apart, minus the deepest such
    point's depth (at most r) when overlapping.  D >= max(d1, d2) always.
    No closed form: `flatEndDistance.minimizeOverSurfaces` searches
    numerically, only for pairs near contact whose flat value is not
    already certified as D.  Blended back to max(d1, d2) away from contact
    (`TRUE_REACH_RADII`) and in deep overlap (`TRUE_DEPTH_RADII`).  Pairs
    with a tip or end effector keep max(d1, d2).  Checked by
    `testSurfaceDistance`, `testTrueDistance` (67 pairs: distances to
    2.6e-4 r and depths to 5.6e-3 r of brute force, 67/67 verdicts as
    KinematicTree's) and `plotTrueDistance.py`
    (`save/flatEnds/trueDistance.png`).  Benchmark: "True distance against
    flat ends".
  - Comparing with KinematicTree on saved trees: links with a turn below
    `LinkCSC`'s `EPSILON` lose it, which shifts KinematicTree's windows (up
    to 8.5e-3 r in a windowed pair's clearance, conservative in all 125
    pairs seen); rebuild such links with `EXACT_LINK_EPSILON` first.
  - **Kinegami finding:** its link sdf (`LinkCSC.sdf`,
    `sdf_torus_section_flat_ended`) underestimates distances outside a bend:
    seed11_6joints_shortened, config 1, Link 9's end point vs Link 6: true
    distance to Link 6's flat solid 2.1465 (360-spoke surface sampling),
    LinkCSC.sdf 1.8685.  Its collision check is therefore conservative
    there, and a result exactly at contact by the true geometry could be
    flagged by it.
- **Small turns in rebuilt links (fixed in the adapter):** `LinkCSC` builds
  no elbow for a turn below its `EPSILON` (0.01 rad by default) and goes
  straight on; after a small turn and a long straight its own consistency
  check fails (seed3 two-stage: theta1 0.0042 before a straight of 4.2, off
  by 0.018).  `fromPathTree` then rebuilds that link with `EPSILON = 1e-6`
  (`EXACT_LINK_EPSILON`), so it follows the optimized path exactly.
- **Margin, giving up, safety net:** (the margin and contact tolerance
  below were superseded on 2026-12-22: margin 0, `CONTACT_TOLERANCE` 6e-4 r,
  spacing from the error budget; see "Clearance accuracy")  `optimizeTreeLength` with
  `avoidCollisions` defaulted to `margin = 1e-3 r` (the optimizer accepts
  -1e-4 on sampled center lines within 3e-4 r of the true ones, and
  KinematicTree counts beyond -1e-4 r as a collision: with margin 0 seed8
  direct ended at -1.1e-4 r, one collision; with the margin every result has
  exact clearance >= +8e-4 r), stops a run that has no feasible state after
  20 outer steps (NewGD's `FeasibleWithin`; a failed two-stage run took 10
  min before), and runs `detectCollisions` on its result in every
  configuration (`run.collisions`, with a warning).  A run that gives up
  returns its start with the node conditions intact (NewGD's final pass no
  longer trades them for the clearances it cannot fix).
- **Search along the descent (`start='search'`):** the user's idea.
  `searchCollisionFree` binary-searches (or, `search='linear'`, scans back
  from the end of) a length-only run's recorded states for a collision-free
  one, and the collision-avoiding run starts from it (NewGD's
  `optimize_tree(q_initial=...)`).  It finds the boundary in 10-11
  clearance evaluations; binary and linear agreed where compared.
- **Periodic search (`search='periodic'`):** the user's refinement: go
  forward along the descent checking only some states, and at the first
  colliding check binary-search back to the previous (collision-free)
  check, for the *first* collision.  `checkEvery=N`, or `'auto'`: check
  before any point could have moved 2r since the last check (two tubes of
  radius r must move 4r relative to each other to pass through each other
  from collision-free to collision-free, so no pass-through goes unseen).
  The motion is measured (`TreeClearance.samplePoints`, 4-15 ms a state:
  the largest motion of any sample point, any configuration, summed per
  step); a bound from the change in q alone (|dq| for sliding variables,
  |dq| times the tree's extent for turning ones) was 33-98 times the
  measured motion and checked almost every state.  Measured: 4-18
  evaluations (0.3-3 s) on the six trees, the same states as the binary
  search, 0-4 single steps per descent moving a point more than 2r on
  their own (counted, `unguardedSteps`; no schedule can guard those).  A
  colliding start (the random tree itself) is passed over: the schedule
  continues to the first collision-free check.  On seed5 that finds state
  59 (collision-free between a colliding start and later collisions),
  which only the linear scan found before (540 evaluations, 37 s).
- **Periodic search during the length-only run (`stopAtCollision`,
  2026-12-22, user):** `search='periodic'` is now the default for
  `start='search'`, and by default the length-only run stops at its first
  collision instead of finishing first.  The walk is a `PeriodicSchedule`
  fed one recorded state at a time; `stopAtFirstCollision` wraps it in a
  NewGD `Custom` stopping rule (first in the tuple, so it sees every
  state), whose checkpointed state lets a killed run resume and stop at the
  same step.  `searchCollisionFree(..., schedule=)` continues the same walk
  after the run (the binary search between the last two checks needs the
  recorded states), so no state is checked twice, and the state found is
  the one the walk over the whole run finds (`testStopAtCollision`: same
  state, checks and evaluation count; a fresh walk over the stopped run, as
  when its stage is loaded from a record, agrees too).  seed5: the
  length-only run stops after 67 of 909 states (4.3 s instead of 17 s),
  state 59 either way.  `start='auto'` still runs the whole length-only
  run (two-stage starts from its optimum) and searches it afterwards;
  `stopAtCollision=True` is refused there and with the other searches.
  `run.search.lengthRun` is then the shortened run (not converged, its
  message says where it stopped).
- **Combined strategy (`start='auto'`, not the default):** one length-only
  run; two-stage from its result rebuilt as a tree (with a clearance built
  on that tree); if that gives up, the periodic search along the same
  length-only run and the run from its state; if none, direct.
  `run.strategy`, `run.attempts`.  Two-stage from the length-only run's final
  *state* (`q_initial`) instead of the rebuilt tree ended elsewhere (seed1:
  20.853 against 20.533): rebuilding re-parameterizes edges and node
  anchors, and the optimizer takes another path.  The overnight benchmark
  (`benchmarkCollisionAvoidance.py`) compares it with the single strategies.
- **BLAS threads:** on this machine (22 threads) complete QR and SVD of
  ~60x100 matrices are 50-400x slower with multithreaded OpenBLAS; the
  projected step's QR then takes 12 ms instead of 0.7 ms.  The clearance
  and the plain optimizer are barely affected.  The scripts set
  `OPENBLAS_NUM_THREADS=1`.

## The adaptive schedule against fixed N (`scheduleStudy.py`, 2026-12-23)
96 cases: random trees seeds 200-299 with 4-7 joints (56; `--all` adds
8-10) and gimbal chains seeds 300-339 with 4-8 real joints (40), the
benchmark's sets.  Per case: the full length-only descent, its profile
(smallest clearance and motion at every recorded state meeting the node
conditions), then `searchCollisionFree` with `checkEvery='auto'`
(adaptive), N = 1, 5, 20, 100, and `search='binary'`.  N = 1 checks every
such state: the ground truth.  Where a method's state differed, the
collision-avoiding run (`'always'`, `q_initial` = the state) from both.
Output `save/overnight/2026-12-23/schedule/` (schedule.md, schedule.png,
results.jsonl, profiles/, trees/ with `<label>_from<state>.tree`).

| kind | method | finds N = 1's state | median evaluations |
|---|---|---|---|
| trees (56) | N = 1 | 56 | 80 |
| | N = 5 | 56 | 20 |
| | N = 20 | 55 | 10 |
| | N = 100 | 49 | 9 |
| | **adaptive** | **56** | 15 |
| | binary | 43 | 10 |
| chains (40) | N = 1 | 40 | 244 |
| | N = 5 / 20 | 40 / 40 | 52 / 18 |
| | N = 100 | 39 | 10 |
| | **adaptive** | **40** | 26 |
| | binary | 37 | 12 |

- **Adaptive never missed the first collision**; fixed N did, through
  real pass-throughs between two collision-free checks, as deep as 2 r
  (seed294: states 24-40 at -2.0 between N = 100's checks 0 and 100;
  seed210: 1-12 at -0.47 between N = 20's checks 0 and 20).
- The length-only descent collides at all on 46/56 trees and 28/40 chains;
  8 trees (no chain) start colliding.
- **The first collision is not always the best start.**  From a later
  state: seed297 (start collides) 41.80 from N = 100's state 508 against
  68.96 from N = 1's state 164; seed210 16.97 against 17.63; seed252
  (binary) 20.92 against 22.35.  Earlier is better elsewhere, and where a
  method finds no state (seed283: start collides and N = 100 never checks
  a collision-free state) the fallback, `'always'` from the tree, gave up
  at 271.05 with 4 collisions, against a valid 28.51 from N = 1's state.
  Every other collision-avoiding run was valid.
- **"Unguarded steps" are not single steps** (`--unguarded`, 85 cases): all
  193 walk steps moving a point more than 2r (up to 62 r) pass over recorded
  states whose node conditions are off by more than 1e-4 (median 26
  states, errors up to 2.3e-2), which the walk skips.  No single optimizer
  step moved a point 2r.  On chains, the first 30-190 states of every
  descent miss the node conditions.  At those skipped states, one
  collision was hidden: seed283, states 54-167 reach -0.34 (node error up
  to 2.3e-3) between collision-free ends, missed by every method, N = 1
  included.  States linearly interpolated in q collide in 23 more steps,
  but the descent does not pass there.  A schedule that also measured
  motion at, and checked, the states missing the node conditions would see
  such a pass-through; whether to do that is open.

## Comparison (`compareCollisionAvoidance.py`, 2026-12-22)
Six random trees, 4 configurations each (current + 3 random, seed 7); link
lengths, all checked on the rebuilt KinematicTree (every converged
collision-avoiding result: 0 collisions, exact clearance >= +8e-4 r, node
conditions <= 1e-6):

| tree | length only | two-stage | direct | search |
|---|---|---|---|---|
| seed0, 4 joints | 10.094 (1 collision) | **10.095**, 1 s | 10.095, 9 s | 10.095, 1 s |
| seed1, 5 joints | 20.818 | **20.533**, 7 s | 20.848, 45 s | 20.848, 43 s |
| seed3, 7 joints | 24.021 (16) | **28.909**, 111 s | 30.250, 61 s | 29.281, 67 s |
| seed11, 6 joints | 17.630 (53) | **19.724**, 19 s | 20.888, 30 s | = direct |
| seed5, 6 joints | 39.227 (9) | gave up, 57 s | **63.992**, 215 s | = direct |
| seed8, 7 joints | 27.318 (67) | gave up, 10 s | 64.112, 224 s | **64.112**, 208 s |

- Two-stage is best whenever it works, and now fails fast and safely.
- The search falls back to direct where the random tree itself collides
  (seed11, seed5: no collision-free state to search from); elsewhere the
  length-only descent stops being collision-free early (states 31-62 of
  ~450, lengths 134-365), so it gains little except time on seed0.
- Fragility: seed5 direct gave 40.1 with margin 0 and 64.0 with margin
  1e-3 r; the local minimum reached depends strongly on the path taken.
- The periodic search (added later) matched the binary search on every tree
  and gave the same final lengths (seed5: from state 59, 63.99, as direct).

### Rerun with the current defaults (2026-12-22, evening)
Margin 0, contact tolerance 6e-4 r, derived spacing, the sampling fixes,
max_inequality_violation 0.01 r; `save/compare/` (one log per tree, trees,
configs, run records in `runs/`).  Times are not comparable with the table
above: the six trees ran in parallel alongside the fragility runs (18
processes on 22 logical cores), the table above one at a time.

| tree | length only | two-stage | direct | search | periodic |
|---|---|---|---|---|---|
| seed0, 4 joints | 10.094 (1 collision) | **10.095**, 3 s | 10.095, 23 s | 10.095, 4 s | 10.095, 10 s |
| seed1, 5 joints | 20.818 | **20.533**, 19 s | 20.848, 124 s | 20.848, 109 s | 20.848, 84 s |
| seed3, 7 joints | 24.021 (16) | **29.140**, 48 s | 30.247, 168 s | 29.278, 124 s | 29.278, 120 s |
| seed11, 6 joints | 17.630 (53) | **19.483**, 35 s | 20.886, 85 s | = direct | = direct |
| seed5, 6 joints | 39.227 (9) | gave up, 181 s | **40.106**, 204 s | = direct | 40.106, 116 s |
| seed8, 7 joints | 27.318 (66) | gave up, 100 s | **64.092**, 448 s | 64.092, 310 s | 64.092, 303 s |

- Every converged collision-avoiding result is valid: 0 KinematicTree
  collisions, exact clearance >= -1.7e-4 r, node conditions <= 1e-6.
- Against margin 1e-3 r: seed5 63.99 -> 40.106 (every strategy that
  converges), seed11 two-stage 19.724 -> 19.483, seed8 64.112 -> 64.092;
  seed3 two-stage 28.909 -> 29.140 (longer: margin 0 leads it into another
  minimum; the 10-tree end-to-end run saw the same).  seed0 and seed1
  unchanged.
- Two-stage is still the best whenever it converges and still gives up on
  seed5 and seed8 (seed8 now through the divergence guard), where
  start='auto' falls back to the periodic search: 40.106 and 64.092.  PSO
  reached 21.95 and 27.03 on those two (old defaults): the local-minimum
  gap remains.
- The periodic search finds a collision-free state on seed5 (state 59)
  where the binary search finds none; both end at 40.106.

## Benchmark (`benchmarkCollisionAvoidance.py`, 2026-12-22)
25 random trees (seeds 100-124, 4-8 joints), 4 configurations each;
`save/overnight/benchmark/` has `summary.md` (per-tree table),
`lengths.png`, `times.png`, `results.jsonl` and the trees (`trees/`, with
configs, for viewConfigurations.py / inspectOverlaps.py).
- Every converged collision-avoiding result is valid: exact clearance >=
  8.2e-4 r, node conditions <= 9e-6, 0 KinematicTree collisions.
- valid / median length relative to length-only / shortest valid on /
  median time: two-stage 21/25, 1.002, 18, 26 s (gave up on 4); direct
  25/25, 1.034, 15, 70 s; periodic 25/25, 1.044, 14, 48 s; **auto 25/25,
  1.005, shortest on 22, 26 s** (fell back on the 4).
- Spread between strategies can be large: seed101 two-stage 32.3 vs direct
  20.9 (auto takes two-stage); seed100 and seed104 direct 48.8 and 54.1 vs
  two-stage 31.3 and 28.5.  Running two-stage *and* direct and keeping the
  shorter would be best on every tree here, at about 3x auto's time.
- On 4 trees a collision-avoiding result is shorter than the length-only
  optimum (down to 0.76x, seed107): the length-only runs stop at local
  minima that a restart from the rebuilt tree escapes (rebuilding
  re-parameterizes edges and node anchors); worth investigating for plain
  length optimization too.

### Rerun with the new defaults (2026-12-22, evening)
The same 25 trees with margin 0, contact tolerance 6e-4 r, the derived
spacing and the sampling fixes, recording on: `save/benchmark_margin0/`
(`summary.md`, `lengths.png`, `times.png`, `results.jsonl`, the run records
in `runs/`; `compareOld.py` there compares tree by tree with the run
above).  21.7 min wall on 12 workers.
- Every converged collision-avoiding result is valid: exact clearance >=
  -1.8e-4 r (inside the 6e-4 r tolerance), node conditions <= 8e-6, 0
  KinematicTree collisions.  auto 25/25 valid, median 1.005 x length-only,
  median 18.2 s (26 s before); two-stage 22/25 (gives up on seed103, 113,
  124), direct and periodic 25/25.  Total time 0.8-0.9x the old run's per
  variant (auto 0.81x).
- Lengths are mostly the old ones less 1e-3 to 1e-2 (the margin).
  seed115: two-stage now converges (38.03; it was 38.04 with a collision),
  so auto goes from 38.21 to 38.03.  auto is shortest (ties within 0.01) on
  23 of 25; the exceptions are unchanged: seed101 (two-stage 32.29 vs direct
  20.87) and seed109 (33.82 vs 30.37).
- **Regression, seed108 direct and periodic: 11.85 -> 18.78** (auto
  unaffected: two-stage 11.85).  The run record
  (`save/benchmark_margin0/seed108/history.py`, `history.png`) shows the
  length flat at 18.8 from step ~180 to 502 while q drifts 1.6 and the
  smallest clearance flickers between -1e-5 and -1e-4 r; the projected
  gradient stays ~0.7, so the run is not at a minimum, and stops on 'no
  improvement for 200 iterations'.

### seed108: the outer step overshoots a curved contact (2026-12-22)
- Cause (`save/benchmark_margin0/seed108/stepAnatomy.py`, `scan.py`,
  `scan.png`): at the plateau the projected step keeps configuration 3's
  contact 'Joint 0 (proximal half) vs Link 1' tangent (Jg s = 0), but the
  clearance is strongly curved along it: a smooth hump with its top at 0,
  about -0.036 t^2 along the full step (|s| ~ 0.43, step_size 0.5).  Each
  step predicts -0.35 to -0.45 in length, cuts 0.015-0.036 r into the tube,
  and the inner loop's repair gives the length back (next states differ by
  +-0.08).  The clearance gradient is right (matches finite differences
  along the line); the margin-1e-3 run reached 11.85 by another route.
- Restarts from plateau state 300 (`smallerSteps.py`, `restarts.png`):
  step_size 0.5 stays at 18.78; 0.25 and 0.1 reach 11.773 (309 and 542
  states); line_search=True 11.773 (132 states; it shrinks the first
  steps because the node-condition error also grows there);
  max_inequality_violation 0.01, 0.003 or 0.001 r: 11.773 in 112-126
  states, 5-6 s (27 s for the stall).
- Benchmark with max_inequality_violation = 0.01 r (default r/2;
  `benchmarkCollisionAvoidance.py --max-violation 0.01`,
  `save/benchmark_maxviol0.01/`): 65 of 75 collision-avoiding runs
  identical; seed108 direct and periodic 18.78 -> 11.853 (107 -> 19 s, 123
  -> 27 s); seed104 direct and periodic the same 54.12 in 231 and 145 s
  instead of 510 and 378 (a slower creep of the same kind); 6 runs differ
  by <= 2e-6.  Validity unchanged (all converged results valid, exact
  clearance >= -1.8e-4 r).  Total time: direct 0.87x, periodic 0.84x,
  two-stage and auto 1.00x.
- Made the default (`DEFAULT_MAX_VIOLATION_RADII = 0.01`, user,
  2026-12-22): well above inequality_tol (1e-4 r), so ordinary steps onto
  a contact are not halved; each halving costs one clearance evaluation.

## Fragility (`fragilityCollisionAvoidance.py`, 2026-12-22)
Direct runs with margins 0, 1e-4, 5e-4, 1e-3, 2e-3 r and four starts
perturbed by noise 1e-3 (at margin 1e-3 r), on seed5, seed3, seed11 and
seed100 (`save/overnight/fragility/fragility.png`, `results.jsonl`):
- seed3, seed11, seed100: every run ends within 0.02 of the others.
- seed5 is bistable rather than chaotic: margins 0 and 1e-4 r give 40.1,
  5e-4 and 1e-3 r give 64.0 (2e-3 r: 65.6); the perturbed starts all give
  64.0.  A tube squeezes through a gap of a few 1e-4 r that the larger
  margins close.  The margin-0 result is valid by KinematicTree's check
  (exact clearance -3.9e-5 r, within its 1e-4 r tolerance), so the default
  margin of 1e-3 r costs 60% of the length here; flat end caps (which loosen
  most contacts) may matter more than the margin.

### Rerun with the current defaults (2026-12-22, evening)
`save/fragility/` (`fragility_tree.png`, `results.jsonl`, run records in
`runs/`); the perturbed starts now run at the default margin, 0.  All 36
runs converged and are valid (exact clearance >= -6.8e-5 r).
- seed5 is still bistable in the margin: 0 and 1e-4 r give 40.106/40.107,
  5e-4, 1e-3 and 2e-3 r give 63.98, 63.99 and 65.63.  The four perturbed
  starts at margin 0 all give 40.106 (at margin 1e-3 r they all gave 64.0),
  so at the default margin the 40.1 minimum is robust to the start.
- seed3, seed11, seed100: every run within 0.01 (30.247-30.252,
  20.886-20.890, 48.815-48.825); length rises slightly with the margin.
- The first attempt at the perturbed starts failed: `optimizeTreeLength`
  passed a caller's `q_initial` to `optimize_tree` twice (fixed; see "Run
  records").

### With `collisionCheck='adaptive'` and flat ends (2026-12-23)
`fragilityCollisionAvoidance.py --collision-check adaptive` (same 36 jobs,
current defaults: flat ends, margin 0; records beside the others in
`save/fragility/`, plot `fragility_adaptive.png`; the earlier runs are
plotted as `fragility_always.png`).  All 36 converged and are valid
(no collisions, node condition error <= 9e-6, exact flat clearance >=
-9.4e-5 r).
- seed5: 39.266 at margins 0 and 1e-4 r and from all four perturbed
  starts; 63.79 at 5e-4 r, but 39.71 and 39.63 at 1e-3 and 2e-3 r (with
  'always' and round ends, all three gave 64-66).  Still bistable, but the
  short minimum survives the larger margins.
- seed3: 28.84 at every margin (28.84-28.85), but two of the four
  perturbed starts end at 29.83: the only start sensitivity in this set.
- seed11 20.80 and seed100 48.81-48.83 everywhere.
- **Caveat:** the 'always' records are from before flat ends became the
  default (seed5 40.106, the round-ended value), so the two plots differ in
  end caps as well as strategy; a flat-ended 'always' rerun (into its own
  folder, `--out`) would separate them.  Times are not comparable either
  (adaptive ran beside 14 other processes): seed5 474-905 s, seed3
  566-764 s.

## PSO on the comparison trees (`comparePSO.py`, 2026-12-22)
optimizationFunctions.optimizeTree at its defaults (power 1, DFS outward,
one pass per joint as parameterSweep.py, parallel), same trees and
configurations; results in `save/overnight/pso/` (trees + configs).  All six
PSO results are collision-free by KinematicTree; their round-ended
clearances are negative (round-cap overlaps that KinematicTree's flat ends
accept), so the fair comparison is with `flatEnds=True` (running).

| tree | PSO links | PSO wall | gradient descent, best round-ended |
|---|---|---|---|
| seed0, 4 joints | 15.61 | 1 min | **10.095** |
| seed1, 5 joints | 20.545 | 18 min | **20.533** |
| seed3, 7 joints | **25.33** | 26 min | 28.91 |
| seed11, 6 joints | **19.10** | 12 min | 19.72 |
| seed5, 6 joints | **21.95** | 12 min | 63.99 (40.1 at margin 0) |
| seed8, 7 joints | **27.03** | 34 min | 64.11 |

PSO (~12 cores) is shorter on 4 of 6, much shorter on seed5 and seed8, where
every gradient-descent strategy ends in a poor local minimum; gradient
descent takes seconds to minutes on one core.  (seed1's PSO run overlapped
the end of the flat-ends benchmark; times slightly affected.)

### PSO against gradient descent, both with flat ends (`comparePSOFlat.py`, 2026-12-23)
The same saved trees measured alike (no new optimization): link length,
detectCollisions in every configuration, and the exact flat-ended clearance
(`test_tubeClearance.smallestFlatClearances`); gradient descent's results are
the flat-ended ones of `save/flatEnds/compare/` (strategies by their current
names).  Output `save/overnight/2026-12-23/psoFlat/` (psoFlat.md, psoFlat.png).

| tree | PSO links | PSO flat clearance | GD best valid (strategy) | GD flat clearance | GD / PSO |
|---|---|---|---|---|---|
| seed0, 4 joints | 15.609 | 8.1e-01 | **10.095** (binary, adaptive) | -9.3e-06 | 0.65 |
| seed1, 5 joints | 20.545 | -7.7e-05 | **20.474** (twoStage) | -6.2e-06 | 1.00 |
| seed3, 7 joints | **25.328** | 2.6e-02 | 28.839 (binary, adaptive) | -1.0e-06 | 1.14 |
| seed11, 6 joints | 19.096 | 2.9e-02 | **18.971** (twoStage) | 9.5e-06 | 0.99 |
| seed5, 6 joints | **21.949** | 4.1e-02 | 39.266 (all three) | -3.0e-05 | 1.79 |
| seed8, 7 joints | **27.029** | 1.9e-03 | 63.327 (all three) | -1.0e-04 | 2.34 |

- All six PSO trees are valid by the flat measure too (their negative
  round-ended clearances were round-cap overlaps only); seed1's touches
  (-7.7e-5 r, within the 6e-4 r tolerance).
- With flat ends, gradient descent is shorter on 3 of 6 (seed0 clearly,
  seed1 and seed11 by under 1%), PSO on 3 (seed3 by 14%, seed5 and seed8 by
  1.8x and 2.3x, where every gradient-descent strategy ends in a poor
  local minimum).
- The local-minima study's starts improve seed5 only to 39.175 (0.2%);
  seed8 stays 63.327.
- On seed8 the invalid two-stage result (27.32, gave up with tubes through
  each other) is within 1% of PSO's length: the length-only result lies
  near PSO's basin, and it is the collision-avoiding descent from the start
  that ends far from it.

## Flat against round end caps on the current defaults (2026-12-22, evening)
`benchmarkCollisionAvoidance.py --flat-ends` (`save/flatEnds/benchmark/`, 25
trees) against the round benchmark (`save/benchmark_maxviol0.01/`), by
`compareEndCaps.py` (`save/flatEnds/endCaps.md`, `endCaps.png`):

| strategy | valid, round / flat | flat shorter, same, longer (0.01) | total length where both valid, round / flat | time, median (max) |
|---|---|---|---|---|
| two-stage | 22 / 23 | 12, 10, 0 | 487.23 / 465.53 | 1.36x (3.5x) |
| direct | 25 / 25 | 14, 11, 0 | 670.82 / 661.79 | 1.97x (2.9x) |
| periodic | 25 / 25 | 14, 11, 0 | 676.88 / 667.75 | 1.76x (2.3x) |
| auto | 25 / 25 | 15, 10, 0 | 634.88 / 591.52 | 1.52x (3.5x) |

- Valid: node condition error < 1e-4, no KinematicTree collision in any
  configuration, and exact flat-ended clearance (on the rebuilt tree) above
  -6e-4 r; the smallest was -1.5e-4 r.
- Most of auto's 6.8% comes from three trees where round caps blocked the
  better minimum: seed103 48.61 -> 31.47, seed101 32.29 -> 19.99, seed109
  33.82 -> 27.17.  seed123's length-only result (9.91) is now accepted.
- **Two-stage does not give up more often with flat ends:** flat on seed113
  and seed124, round on those and seed103.  The many give-ups of the
  overnight run came with its older settings (margin 1e-3 r, r/2 violation
  limit, sparser sampling, the polyline flat clearance); which of them was
  responsible was not separated.  Where both give up, the length-only start
  has tubes passing through each other (clearances to -1.9 r).
- Six comparison trees (`save/flatEnds/compare/`): direct, search and
  periodic all valid; shortest valid result, round / flat: seed0 10.095 /
  10.095, seed1 20.533 / 20.474, seed3 29.140 / 28.839, seed5 40.106 /
  39.266, seed8 64.092 / 63.327, seed11 19.483 / 18.971.  Two-stage gives up
  on seed3 with flat ends only, and on seed5 and seed8 with either.  Flat
  ends do not escape the local minima PSO avoids (seed5, seed8).
- Flat ends became the default after these runs: the scripts' `--flat-ends`
  flag is now the default, and `--round-ends` gives the old behaviour.
- The runs used the flat clearance as of commit 1ac3961c; the later change
  (tips and end effectors as capsules) does not affect these trees.  Other
  jobs shared the machine, so the times are approximate.

## True distance against flat ends (2026-12-22, night)
`benchmarkCollisionAvoidance.py --true-distance`
(`save/flatEnds/benchmarkTrue/`, the same 25 trees) against the flat
benchmark, by `compareEndCaps.py save/flatEnds/benchmark
save/flatEnds/benchmarkTrue --names flat true --name trueBenchmark`
(`save/flatEnds/trueBenchmark.md`, `trueBenchmark.png`):

| strategy | valid, flat / true | true shorter, same, longer (0.01) | total length where both valid, flat / true | time, median (max) |
|---|---|---|---|---|
| two-stage | 23 / 22 | 1, 19, 2 | 468.64 / 487.08 | 4.95x (31x) |
| direct | 25 / 25 | 0, 25, 0 | 661.79 / 661.79 | 2.59x (5.5x) |
| periodic | 25 / 25 | 0, 25, 0 | 667.75 / 667.75 | 2.24x (4.1x) |
| auto | 25 / 25 | 1, 21, 3 | 591.52 / 635.35 | 4.90x (34x) |

- **`flatEnds` alone stays the default:** the true distance gains nothing
  here and costs 2-5x the time.  (Tests ran alongside the first few trees,
  so their times are inflated.)
- Why nothing is gained (`countEndContacts.py`, on the flat results): it
  would relax 0 of direct's 123 active contacts and 1 of two-stage's 112
  (on seed124, which gave up).
- auto's loss is two trees: seed103 (31.47 -> 49.99) and seed104 (28.36 ->
  53.75; two-stage gave up).  Both start two-stage from deep overlaps.
  Using D only in shallow overlap (`TRUE_DEPTH_RADII = (-0.25, -0.5)`
  instead of (-1, -1.5)) gave the flat lengths on both, so the depth
  measure appears to be the cause; tried on these two trees only, and not
  adopted.

## Flat end caps in optimization (2026-12-22, overnight; superseded by the section above)
`benchmarkCollisionAvoidance.py --flat-ends` on the benchmark trees (24 of
25 finished; `save/overnight/benchmarkFlat/summary.md`, `lengths.png`) and
`compareCollisionAvoidance.py --flat-ends` on the six comparison trees
(`save/overnight/compareFlat*`; some runs still going at the time of
writing):
- `start='auto'` with flat ends vs round ends, 23 trees valid in both:
  shorter on 11 (down to 0.62x, seed101 32.3 -> 20.0), the same on 11,
  longer on 1 (seed104, 1.89x: flat two-stage gave up and the fallback
  ended long); median time 7.5x (up to 95x): flatEnds' per-pair Python work
  dominates optimization (direct runs ~1000-4500 s vs 30-250 s).
- Two-stage gives up much more often with flat ends (seed3, seed5, seed8,
  seed11, seed104, seed113, seed115), so the fallback runs more.
- Six comparison trees, flat (round, PSO): seed1 two-stage 20.474 (20.533,
  20.545); seed3 direct 29.83 (30.25 direct, 25.33); seed11 direct 20.798
  (20.888, 19.10); seed8 direct 63.35 (64.11, 27.03).  Flat ends help a
  little but do not escape the local minima PSO avoids.
- **seed103 (resolved 2026-12-22):** the flat two-stage converged as
  feasible, yet its rebuilt result had flat clearance -0.0102 r for Link 5
  vs Link 8 in configuration 1, one KinematicTree collision.  Link 8 had
  length 0 in the start tree (the length-only result) and grew to 2.28
  during the run, keeping its 2 samples: the near-parallel search miss at a
  spacing of over r (see "Clearance accuracy").  On the sampling fixes
  (straights resampled as they grow; `save/seed103/rerunNew.py`, record
  `save/seed103/record_new`), with the new defaults: 31.47 (was 50.18 with
  the overlap; the best valid result before, flat direct, 48.27), 405 s,
  converged, no KinematicTree collision in any configuration, smallest flat
  clearance -3.9e-5 r, the budget met at the final spacing r/20.

## Run records: inspect any state, resume a stopped run (`runRecord.py`, 2026-12-22)
- `optimizeTreeLength` records every call by default (`record=True`; `False`
  turns it off) in a new directory under `save/runs/` (or
  `$KINEGAMI_RUN_DIR`; the test scripts, run as main, send theirs to a
  temporary directory deleted at exit (`runRecord.temporaryRecordRoot`),
  and the benchmark to `DIR/runs/`): `call.pkl` (tree and arguments), `done.json`, and one folder
  per `optimize_tree` run (`lengthOnly`, `twoStage`, `adaptive`/`everyN`/`binary`,
  `always`, `never`; before 2026-12-23 `search`, `direct`, `single`) with its start tree, configurations, clearance options,
  `q_initial`, code versions, `steps.rec` and the finished `run.pkl`.
- `steps.rec` is NewGD's `RunRecorder` (branch `inequality-constraints`,
  `dubins_gd/recording.py`): every outer step's history entries (q
  included) as the run goes (flushed at least every 2 s), and every
  `checkpointEvery` steps (default 10) a checkpoint of the optimizer's whole
  state (step size, stopping-rule counters and best states, divergence
  guard, iteration counts, CPU so far).
- Inspect: `view = runRecord.loadRun(dir)`; `stage = view.stages['twoStage']`;
  `stage.q(k)`, `stage.tree(k)` (KinematicTree at state k),
  `stage.inequality()` / `stage.clearance()` (rebuilt exactly as the
  optimizer had them: g at a recorded state matches the record bit for
  bit), `stage.evaluate(k)`.
- Resume: `runRecord.resumeRun(dir)` (or the same call with `record=dir`):
  finished stages load from `run.pkl`, a stopped one continues from its last
  checkpoint and ends bit for bit as the uninterrupted run would have
  (`run.result.resumed_from_step`).  A directory recording another call is
  refused (fingerprints of the inputs).
- Time spent recording is measured and left out: `TreeRun.cpu_seconds`
  excludes it, and the scripts subtract `run.recordingSeconds` from their
  wall-clock timings.  `measureRecordingOverhead.py`
  (`save/recordingOverhead/summary.md`), 4 trees x 2 modes x 5 variants, all
  results identical to unrecorded ones: 0.2-0.3% of a collision-avoiding
  call (minutes long), about 1% of a length-only call (20-50 s), 4-7% of a
  3 s call (mostly a fixed 0.1-0.2 s per call: git versions, pickling).
  Checkpoints every step cost about the same CPU as every 10 but double
  the record (seed3 auto: 8.3 vs 4.5 MB), hence the default 10.  (Total
  CPU per call varied up to 2x between processes on the loaded machine, so
  the exclusion is checked by construction, not by totals.)
- Tests: `test_runRecord.py` (7), NewGD `tests/test_recording.py` (12).
- A `q_initial` passed to `optimizeTreeLength` (through `optimize_tree`'s
  keyword arguments) starts the stages that start from the given tree
  (lengthOnly, direct, single); until 2026-12-22 evening it reached
  `optimize_tree` twice (a TypeError, with or without recording;
  `test_runRecord.testGivenStart`).
- A `Custom` stopping rule (a closure) in a stage's arguments is recorded
  by its label (`('Custom', name)`) in `start.pkl` and the fingerprint;
  `resumeRun` rebuilds it by rerunning the call
  (`test_runRecord.testKilledSearchResumes`).

## Clearance accuracy: geometry, sampling, end caps and the error budget (2026-12-22)
Written to be reusable as a paper appendix.  Code: `tubeClearance.py`
(`buildTreeClearance`, `TreeClearance`), `dubinsGradientDescent.py`
(`clearanceErrorBudget`, `largestValidSpacing`, the checks in
`optimizeTreeLength`).

**Geometry.**  Every part KinematicTree checks for collisions is a tube of
radius r around a center line: a link's center line is its Dubins CSC path
(two arcs of radius R = r, the Dubins radius equal to the tube radius, and a
straight between them); a joint's parts (its proximal and distal halves, or
the whole joint) are polylines through frame origins.  The clearance of a
pair is the distance between their center lines minus the sum of their
radii (round-ended tubes); a negative clearance is an overlap.  The pairs
are KinematicTree's: every structural pair, with pairs along one path from
the root cut back by its path window (the part within pi r along the path is
not compared), recomputed from the current link lengths at every
evaluation; parts shorter than 1e-5 are skipped, as KinematicTree does.

**End caps.**  KinematicTree's tubes have flat ends (end discs), except the outward ends of the
tree (the root's and the leaves', round since 2026-12-26): its
collision test measures max(d1, d2), d1 the distance from one part's center
line to the other part as a flat-ended solid, less the first part's radius
(and d2 the other way round), and lets two parts touch end to end unless
their end discs cross.  `flatEnds=True` (`optimizeTreeLength`'s default since
2026-12-22) measures the same, with closed-form distances to the true
flat-ended solids (`flatEndDistance.py`), except that the end-to-end
exemption is not modelled (conservative).  `flatEnds=False` treats each end
as a hemisphere, a lower bound on KinematicTree's measure: conservative and
smooth, but round caps set 79% of the contacts of collision-avoiding results
on the benchmark trees.  (`buildTreeClearance` alone still defaults to round
ends; the round clearance is the first phase of the flat one.)

**Sampling** (spacing h; `optimizeTreeLength`'s default is derived from
the error budget below, `defaultSpacing`: r/20 at the defaults;
`buildTreeClearance` alone defaults to r/20).  Center lines are sampled into
polylines:
- an arc: n = ceil(R min(q_max, pi) / h) + 1 points, for its largest angle,
  so its spacing is at most h at any angle;
- a straight: at every evaluation, n = max(n0, ceil(L / h) + 1) for its
  current length L (n0 its count when the clearance was built), a function
  of the state alone, so runs resumed from a checkpoint are unchanged
  (before this, straights kept n0, and two-stage runs, which start with
  many near-zero straights, ended with spacings of 0.17-0.75 r);
- a joint part: n = ceil(L_max / h) + 1 for its longest length over the
  configurations (a prismatic joint's parts lengthen with its state; before
  this, the current configuration's length, which left 0.07 r in others).
The closest points of a pair: the closest pair of samples (k-d tree), then
the exact closest points of the segments within two of each (closed form).

**Error budget.**  The measured clearance can exceed the true one
(optimistic, the unsafe side) by:
1. *chord*: an arc's chord lies up to its sagitta inside the arc,
   R - sqrt(R^2 - h^2/4) ~ h^2 / (8R);
2. *parallel*: along nearly parallel tubes the distance varies slowly, and
   the closest pair of samples can be far from the closest points (beyond
   the two segments searched), wherever a pair of samples happens to be well
   aligned.  Samples misaligned by delta along the tubes are
   sqrt(D^2 + delta^2) ~ D + delta^2/(2D) apart, delta <= h/2, so the
   chosen stretch's true distance exceeds the minimum D by at most
   h^2 / (8D), with D = 2r at contact: h^2 / (16r) (seen: seed5, at spacing
   r/5, 2.8e-4 r against a bound of 2.5e-3 r);
3. *accepted*: the optimizer accepts g = clearance - margin >= -tau
   (`inequality_tol`, default 1e-4), an overlap of up to tau - m;
4. *rebuild*: the KinematicTree rebuilt from the final state differs from
   the optimizer's model by about `final_tol` (1e-5).

A result is guaranteed collision-free by KinematicTree's test (overlaps up
to c r allowed, `CONTACT_TOLERANCE` c) when

    h^2/(8R) + h^2/(16r) + (tau - m) + final_tol <= c r,

and exact contacts are feasible when m <= tau.  Exact contacts occur: a
link whose first arc is at its bound pi (a U-turn) lies alongside its parent
joint, center lines exactly 2r apart (seed115, and 3 of 25 length-only
benchmark results); a margin above tau makes such a start infeasible
(seed115's two-stage gave up; at margin 0 it converges to 38.03 in 28 s).
Solving for h gives the largest spacing for the other three
(`largestValidSpacing`):

    h_max = sqrt( (c r - (tau - m) - final_tol) / (3 / (16 r)) ).

| c (CONTACT_TOLERANCE) | tau | m | h_max | budget at h = r/20 |
|---|---|---|---|---|
| 1e-4 (before 2026-12-22) | 1e-4 | 1e-3 r (before) | r/13.8 | -4.2e-4 r (ok; exact contacts infeasible) |
| 1e-4 | 1e-4 | 0 | none | 5.8e-4 r > 1e-4 r |
| 6e-4 (current) | 1e-4 | 0 (current) | r/19.6 | 5.79e-4 r <= 6e-4 r |

The default spacing (`defaultSpacing`) is not h_max itself but r/N for the
smallest whole N with r/N <= h_max, checked against the budget with the
exact sagitta (N raised until it passes): a readable fraction of r, with
real slack rather than none (rounding at the boundary, or the budget's one
unmodelled second-order term, in which along nearly parallel tubes the
stretch searched can also sit up to about alpha h / 2 off for a small angle
alpha between them, are then covered).  At the defaults h_max = r/19.6, so
h = r/20, and the budget is 5.79e-4 r of the 6e-4 r allowed.

`optimizeTreeLength` checks the budget before a collision-avoiding run (the
nominal spacing; also warns when m > tau) and after it, with the largest
spacing actually present in the
final state (`TreeClearance.largestSpacing`; `run.clearanceBudget`).

**Observed.**  At r/20 the sampled clearance was optimistic by up to
1.8e-4 r over 316 contacts of 71 valid benchmark results (the chord term
dominates); with margin 0 and c = 1e-4, seed8 ended at -1.1e-4 r (one
KinematicTree collision).  Flat ends are covered: a flat-ended value has
neither sampling term (distances to true arcs, and every interval between
samples that could hold the minimum is searched: a sample is at most
h^2 / (4r) above a minimum it brackets at contact), and elsewhere the round
clearance is used; observed at most 7.3e-5 r optimistic.  Not in the budget:
KinematicTree's own measure (LinkCSC's sdf underestimates distances outside
bends, which makes it stricter, not looser).

**Alternative studied: refinement onto the true center lines** (commit
ff7a6f50, kept on the branch `clearance-refinement` with its measurement
script `measureRefinement.py`; results in `save/refinement/summary.md` and
`save/refinement/endToEnd.md`).  Closest points refined over whole pieces
(an arc by alternating closed-form projections, straights in closed form)
remove both sampling terms: errors <= 1.2e-8 r at spacings r/20 to r/1,
gradients to 2e-8, but evaluation costs about 1.3x the chords' at r/5 (it
cannot be made much coarser to pay for itself: the cost is mostly per pair).
Decision (user, 2026-12-22): keep the chords (simpler to describe and
maintain, and less exposed to edge cases when other parts change) and set
CONTACT_TOLERANCE to 6e-4 r in KinematicTree, the one shared definition of
contact, which the budget above covers at h = r/20 (physically negligible:
6 um for r = 1 cm); margin 0.

**End-to-end comparison** (`start='auto'`, 10 trees: the six comparison
trees and seed101, 109, 115, 123; `save/refinement/endToEnd.md`).  Chords
at r/20 with margin 0 (inequality_tol 1e-4) were valid on all 10 by the
exact clearance at 6e-4 r (worst -1.4e-4 r, seed3) and on 9 at the old
1e-4 r (seed8 at -1.0e-4 r); total length 297.8 against 322.0 with the old
margin of 1e-3 r (seed5 64.0 -> 40.1; seed115's U-turn start now works by
two-stage, 38.21 -> 38.03; seed11 19.72 -> 19.48).  Refined variants at
r/20, r/10 and r/5 (margin 0, inequality_tol 5e-5): valid on all 10 at
either tolerance, about the same lengths.  (The chords-at-margin-0 runs
ran on a less loaded machine than the others, so their times are not
comparable; part of their speed is real: with margin 0, two-stage succeeds
where the old margin forced the slower search, seed115 19 s against 236 s.)

## Bigger benchmark: trees of 4-10 joints and gimbal chains of 4-8 (2026-12-23)
`benchmarkCollisionAvoidance.py --joints 4 10 --first-seed 200 --trees 100`
(9 workers) and `--chains --joints 4 8 --first-seed 300 --trees 40` (3
workers), variants never, twoStage, always, adaptive, staged; output
`save/overnight/2026-12-23/benchmarkTrees/` and `benchmarkChains/`
(summary.md, lengths.png, times.png, timeVsJoints.png, trees/, runs/).
Started 00:48 on 2026-12-23, on the code of beb0d360 (before the clearance
speed-ups).  The chains finished at 15:15.  The trees were stopped at
17:50 with 97 of 100 done; the other three had run for 7-14 hours each
(see "Unfinished trees").  Rerunning the same command resumes them;
`--plot` regenerates the summary.  Times are with 20-21 processes on 22
threads.

**Report valid and colliding starts separately (user, 2026-12-24).**  A
start is 'colliding' if the tree as given has a KinematicTree collision in
any of its 4 configurations: a different problem (repair, then shorten), and
not the main application.  27 of the 100 trees start colliding (25 of the 97
finished) and none of the 40 chains; the optimizer's own clearance gives the
same split.  `--plot` now writes one report per suite, in `valid/` and
`colliding/`, and `--starts valid|colliding|all` picks what to run (default
valid).  In the older 25-tree benchmark only seed122 starts colliding.

| suite | variant | valid | median length / length-only | median time (s) |
|---|---|---|---|---|
| trees, valid starts (72) | twoStage | 47 | 1.000 | 129 |
| | always | 72 | 1.077 | 465 |
| | **adaptive** | **72** | 1.077 | 367 |
| | staged | 72 | 1.037 | 152 |
| trees, colliding starts (25) | twoStage | 13 | 1.000 | 332 |
| | always | 23 | 1.461 | 1251 |
| | adaptive | 24 | 1.343 | 1080 |
| | staged | 24 | 1.018 | 609 |

- Valid starts: always, adaptive and staged succeed on all 72 trees, and
  adaptive is within 1% of always on every one (0.82x its total time).
  staged is 9% shorter than adaptive in total, at 0.84x its time.
- Every tree failure of those three, and both trees where adaptive and always
  differ by more than 1% (seed257, seed292), start colliding.
- Of the unfinished trees, seed215 starts valid, seed202 and seed265 colliding.
- The chain numbers below are all valid starts.  The tree numbers below mix
  the two suites (mixed plots and summary: `mixedStarts/`).

| set | variant | valid | median length / length-only | median time (s) |
|---|---|---|---|---|
| trees (97) | never | 18 | 1.000 | 15.6 |
| | twoStage | 60 | 1.000 | 154 |
| | always | 95 | 1.082 | 581 |
| | **adaptive** | **96** | 1.077 | 465 |
| | staged | 96 | 1.027 | 198 |
| chains (40) | never | 15 | 1.000 | 35.3 |
| | twoStage | 36 | 1.000 | 458 |
| | always | 39 | 1.005 | 795 |
| | **adaptive** | **40** | 1.002 | 644 |
| | staged | 40 | 1.000 | 458 |

- Valid means:
  - converged;
  - no KinematicTree collisions;
  - node condition < 1e-4;
  - exact flat clearance above -3.1e-4 r on trees and above -2.1e-4 r on
    chains (the smallest values seen among valid results; r = 1).
- **adaptive against always**, over the results where all three variants
  are valid (95 trees, 39 chains):
  - Trees: the same length on 88, shorter on 2, longer on 5.  It takes
    0.80x the total time (median per tree 0.89x).
  - Chains: the same length on 22, shorter on 10, longer on 7, at 0.77x
    the total time.
  - 'always' ends 1.3-2.4x longer than adaptive on seed257 (trees) and on
    chain310, chain321 and chain337.
- **staged** takes twoStage's result whenever that result is valid.
  - Trees: shorter than adaptive on 36 and longer on 4 (seed229 1.12x,
    seed299 1.63x, two others under 1%).  Total valid length is 5171
    against adaptive's 5845 (12% less), at 0.82x the total time (median
    0.56x).
  - Chains: shorter than adaptive on 21 (all by a few %) and longer on 1.
    The longer one, chain314, is 2.05x: twoStage's valid 616.6 against
    adaptive's 300.7.  Because of that one chain, staged's total length is
    5% above adaptive's.  So taking the twoStage result whenever it is
    valid can lose badly when twoStage lands in a poor basin.
- **Time against joints** (timeVsJoints.png), median seconds at 4, 5, ...
  joints:
  - adaptive: trees 38, 135, 290, 461, 1139, 1721, 1332 (4-10 joints);
    chains 177, 613, 513, 687, 1164 (4-8 joints).
  - length-only: trees 2-26 s; chains 6-55 s.
  - The tree medians at 9-10 joints are biased low: the three unfinished
    trees, the slowest, are missing (9 joints: 14 of 15 finished; 10
    joints: 12 of 14).
  - The slowest finished runs took 3-6 hours: seed251 'always' 5.8 h,
    seed272 'always' 4.1 h, chain333 'always' 4.2 h, chain329 staged 3.8 h.
- **Biggest length cost of avoiding collisions:** seed251 (10 joints)
  ends at 13x its length-only length (733 against 56).  Its length-only
  result has 168 collisions across the configurations.  seed291 ends at
  7.6x.
- **Failures**, each looked at in its record:
  - seed283 (always) and seed242 (every strategy): the start tree already
    overlaps deeply in the fourth configuration (-1.43 r and -1.73 r: tubes
    through each other in a random configuration of the tree as given), so
    a collision-avoiding run from it cannot recover (FeasibleWithin gives
    up).  On seed283 the length-only descent leaves the overlap and
    adaptive succeeds from state 181; on seed242 no state of the descent is
    collision-free, so adaptive falls back to 'always' and gives up too.
    `randomConfigurations` does not require the start to be collision-free
    in each configuration (parameterSweep's `findCollisionFreeConfigs`
    does); whether the benchmark should, or use `ignoreInitialOverlaps`,
    is open.
  - chain323 (always): diverged (path length 1104 > 2x initial 505.6),
    returned its shortest feasible state, 453.0, collision-free but 2.7x
    adaptive's 165.4.
- **Unfinished trees** (seed202, seed215 and seed265, all 9-10 joints;
  their partial records are in runs/, and their twoStage trees are in
  trees/):
  - seed215 'always': 12.5 h and 2222 outer steps when stopped.  From step
    1348 on, the length went only from 80.88 to 80.87.  The projected
    gradient stayed at 0.009-0.017 (tolerance 0.003), on the clearance
    boundary.
  - seed265 'always': 6.8 h and 825 steps, still shortening (280 to 264
    over the last 100 steps).
  - seed202: its twoStage run took 8.7 h; its 'always' run had just
    started.
  - Why seed215 did not stop: the runs use NewGD's default stopping,
    `Patience(200, 1e-6)` and `ProjectedGradient(3e-3)`.  (rtol was
    tightened from 1e-4 because 1e-4 stopped the 8-axis examples up to 6%
    short.)  A creep of about 5e-4 in length per 200 steps still counts as
    improvement, so Patience never fires; on the clearance boundary the
    projected gradient stays above 3e-3.  rtol 1e-4 would have stopped
    seed215 at about step 1300, roughly 5 h earlier.  At their rates, the
    runs would have reached the 50,000-iteration cap after another 28-60 h.
  - Open: a looser Patience, or a wall-clock or outer-step limit, for
    collision-avoiding runs.
- **Chains:** the length-only result collides on 25 of 40.  staged and
  adaptive end within a few % of it on most chains (staged at most 1.03x
  apart from chain314).  On chains the first 30-190 states of every
  length-only descent miss the node conditions (see the adaptive-schedule
  section).  The effect of the pinned leaf waypoint of a gimbal chain
  (`toPathTree` pins leaf waypoints) on the length was not measured: it
  would need a run with that waypoint left free.

## The whole benchmark on the current defaults, and fresh cases (`defaultsBenchmark.py`, 2026-12-25)
Cutoff 0.5r, gradient tolerance 5e-3, `keepValid`, `allSpots` and both inner-loop
fixes, on every valid start of the 2026-12-23 benchmark (73 trees, 40 chains) and on
60 cases never used before (40 trees, seeds 400-443; 20 chains, 500-519).  Runs:
`adaptiveSpeedStudy.py --suite allTrees|allChains|freshTrees|freshChains
--variants spots stagedSpots alwaysSpots` (spots = 'adaptive'); output
`save/overnight/2026-12-25/bench/`, tables and plots `.../reports/`.

| | runs | valid and converged | median s | total h |
|---|---|---|---|---|
| trees, adaptive | 73 | 73 | 114 | 4.7 |
| trees, staged | 73 | 73 | 96 | 5.2 |
| trees, always | 73 | 72, and one crash | 121 | 5.0 |
| chains, adaptive | 40 | 40 | 176 | 2.2 |
| chains, staged | 40 | 40 | 148 | 2.6 |
| chains, always | 40 | 40 | 195 | 2.5 |
| fresh trees, adaptive | 40 | 40 | 117 | 2.8 |
| fresh chains, adaptive | 20 | 20 | 227 | 1.2 |

- No run returned an earlier state at the end, and no main-loop state left the
  feasible set.  This is observed; what is guaranteed is under "Valid in, valid
  out".  The crash: "Known issues".
- **adaptive ends where always does:** no case differs by 1%.
- **staged is shorter on trees:** adaptive is 12% longer in total, by more than 1% on
  32 of 73 (up to 157%, seed222) and shorter on 2 (seed229, seed258, 7%).  Chains:
  0.45% longer in total, 6 longer and 1 shorter by more than 1%.  staged is within
  1% of the shortest of the three on 70 of 72 trees and 39 of 40 chains, adaptive on
  41 and 34.
- staged's minimum is sensitive to small changes: against 2026-12-23, 15 trees
  are more than 1% shorter and 7 longer (seed211 by 44%); chain314 is 51% shorter.
- adaptive against 2026-12-23: median change 0.00%; seed251 -80%, chain304 -5.5%; seed215,
  unfinished then, converges.  Longer: seed218 2.6%, seed258 0.2%, seed282 0.1%, where the
  older runs also pass 5e-3 and then go on.
- Of the 90 seeds drawn for the fresh cases, seed406 could not be constructed (LinkCSC:
  "theta1 >= pi"; a bug, since fixed, see "Known issues") and six trees start colliding (left out).

## Colliding starts on the current defaults (`collidingStudy.py`, 2026-12-25)
The 27 trees of seeds 200-299 that start colliding: repair, then shorten.  Not to be
pooled with the valid starts above, and not covered by "valid in, valid out".
`adaptiveSpeedStudy.py --suite allColliding --variants spots alwaysSpots`.

- All 54 results are valid; 26 of 27 converge with either variant.  Median 267 s
  (adaptive) and 254 s (always).  The other is seed202 ("Known issues").
- The repair is quick: the given trees overlap by 0.06-1.88 r, and 23 of 27 are
  feasible after the initial inner loop (2-10 iterations), the others by state 6 (at
  most 72).  No main-loop state left the feasible set after that.
- adaptive and always differ by more than 1% on 2: seed257 (adaptive 58% shorter) and
  seed292 (27% longer), as on 2026-12-23.
- Against 2026-12-23 (adaptive, both converged): seed277 4.5% shorter, seed290 5.2%
  and seed269 8.5% longer, the rest within 0.1%.  seed242 (failed then), seed265
  (unfinished then) now converge.
- `allSpots` costs 1.18x per evaluation on the first states and 1.25x over the
  runs (median; at most 1.42x), not the 1.6x seen on one start before.

## Can a tube pass through another within a step? (`noPassThrough`, `passThroughStudy.py`, 2026-12-25)
`keepValid` checks states, not the way between them.  For two parts of radius r to
change sides unseen they must move at least 4r relative to each other in one step.
Over the collision-avoiding steps of the 'adaptive' runs above (straight line in q,
motion bounded by the parts' samples), the largest is 0.97 r in 99,791 steps on the
benchmark and 1.03 r in 44,793 on the fresh cases.  So it happened in none of them.

`noPassThrough=True` (default False, the user is undecided; needs `keepValid` and
'adaptive' or 'always') refuses and halves collision-avoiding steps that could move two
parts 3.99r or more relative to each other.  It would have refused none of those.
- It guarantees that no tube passes through another between two states of the
  collision-avoiding run, in the configurations given.
- It does not guarantee the local minimum that a perfectly smooth descent would reach:
  much shorter steps can also cross into another basin.

**By category, round outward ends (2026-12-26; valid starts, the runs that had collision-avoiding steps):**

| category | runs | steps | largest motion | steps over 2r | passed through | check's time / run's time, median (max) |
|---|---|---|---|---|---|---|
| gimbalChain | 38 | 49,244 | 0.83 r | 0 | 0 | 23% (54%) |
| randomChain | 34 | 3,302 | 1.26 r | 0 | 0 | 10% (16%) |
| wafrNeutral | 36 | 25,268 | 0.80 r | 0 | 0 | 9% (15%) |
| wafrTree | 36 | 21,909 | 0.80 r | 0 | 0 | 11% (22%) |
| randomTree | 37 | 3,664 | 1.53 r | 0 | 0 | 9% (18%) |

- `noPassThrough` would have refused none of the 103,387 steps; the largest is 38% of the limit.  That is
  an observation: without the option nothing bounds a step's motion.
- The check is not free.  It places every sample of the tree again at each new state (last column: the
  check timed alone on each run's first 150 steps, against that run's average time per step;
  `--steps 150`).  A cheaper bound on the motion could come first, if it is ever wanted by default.
- Suggested: leave it off.  The result is valid either way; what the option guarantees is that the tubes
  keep their arrangement around each other, for uses where that matters.

## Do false contacts beside the inner flat ends still hold designs back? (`internalEndStudy.py`, 2026-12-26)
Flat ends are there so that nearby tubes along the tree's internal paths do not count as colliding when they
are not.  The clearance max(d1, d2) can still be below the true distance beside a flat end.  In the 200 valid
results with round outward ends, contacts (within 0.005 r of zero), and those with over 1e-3 r more room by
the true distance:

| category | contacts along one path | with room | other contacts | with room | designs with any |
|---|---|---|---|---|---|
| gimbalChain | 148 | 0 | 0 | 0 | 0 |
| randomChain | 132 | 0 | 0 | 0 | 0 |
| wafrNeutral | 49 | 0 | 149 | 2 | 2 |
| wafrTree | 110 | 0 | 310 | 4 | 1 |
| randomTree | 103 | 0 | 176 | 0 | 0 |

- 6 of 1,177 contacts, none along one path, with at most 0.015 r of room.  Before the outward ends were
  round it was 27 of 1,092, 5 of them along one path.
- Do they cost length?  The three designs, continued from their ends with `trueDistance=True` and, to compare,
  simply restarted: wafrNeutral223 and wafrNeutral229 get 0.001% and 0.06% shorter, the same both ways.
  wafrTree229 did not finish in 20 minutes either way; it is the same design as wafrNeutral229 with three more
  configurations to satisfy, so nothing suggests more there.  Three designs without such a contact: at most 0.01%.
- So on these cases the flat inner ends do what they are for, and `trueDistance` has nothing left to gain
  near these results.  This does not show that a run never took another way because of a false contact.

## A looser gradient tolerance (`toleranceStudy.py`, 2026-12-24)
**Now the default: 5e-3** (`DEFAULT_AVOID_STOPPING`, the user's choice; 3e-3
before; the length-only run keeps 3e-3).  `optimizeTreeLength(avoidStopping=...)`
sets the stopping rules of the collision-avoiding runs alone;
`FeasibleWithin(20)` is added if missing.  Passing `stopping` instead also changes the length-only run
and drops that rule.

Replay of looser rules on the 2026-12-23 benchmark's recorded runs (exact: the
runs' own rules stop every replay where its run stopped).  'adaptive':

| rule (then: gradient 3e-3, patience 1e-6) | steps, 72 trees | longer > 1% (max) | steps, 40 chains | max |
|---|---|---|---|---|
| gradient 5e-3 | 0.82 | 1 (2.6%) | 0.64 | 0.2% |
| gradient 1e-2 | 0.70 | 2 (2.6%) | 0.44 | 0.2% |
| gradient 2e-2 | 0.61 | 3 (14.8%) | 0.29 | 0.9% |
| gradient 3e-2 | 0.59 | 3 (14.8%) | 0.24 | 1.1% |
| patience 1e-4 | 0.77 | 1 (1.6%) | 0.61 | 0.1% |

(Trees: valid starts.  The 24 colliding starts: 0.69 at 1e-2, max 0.5%.)

- The large losses are saddles: the gradient falls to 3.2e-3 (seed218) or
  5.5e-3 (seed206), stays there for hundreds of steps, and a further descent
  follows.  3e-3 only just gets past seed218's; 5e-3 stops there but gets past
  seed206's.
- Steps and saddles in between (trees; chains lose at most 0.2% up to 1e-2):
  4e-3 0.90, 6e-3 0.75, 8e-3 0.72, 1e-2 0.70 of the steps; chains 0.76, 0.56,
  0.49, 0.44.  seed206 (+1.6%) is lost from 6e-3, seed284 (+0.6%) from 8e-3,
  seed232 (+0.8%) at 1e-2.
- Timed runs (`adaptiveSpeedStudy.py`) at 1e-2 on 10 trees and 5 chains with valid starts (all valid):
  0.69x the steps and 0.78x the time on the trees, 0.27x and 0.61x on the
  chains.  Longer by more than 1%: seed206 (1.63%, a saddle); between 0.1%
  and 1%: seed284 (0.59%), chain335 (0.20%).
- Runs that 'converged' without a minimum: some end with 200 infeasible
  states, after which Patience returns the last feasible one ('adaptive':
  seed251, chain301, chain326, chain304; 'always': seed251 and 6 chains).
  Their results are valid, but shorter ones were in reach.

**On the current defaults** (2026-12-25; 113 benchmark and 60 fresh valid starts,
'adaptive', see "The whole benchmark on the current defaults").  Looser, replayed with
`toleranceStudy.py --folders`: steps, and the largest loss of length:

| gradient | 73 trees | 40 chains | 40 fresh trees | 20 fresh chains |
|---|---|---|---|---|
| 7e-3 | 0.89, 1.6% | 0.82, 0.15% | 0.94, **140%** | 0.72, 0.05% |
| 1e-2 | 0.84, 1.6% | 0.59, 0.18% | 0.91, 140% | 0.54, 0.16% |
| 2e-2 | 0.74, 14.8% | 0.37, 0.72% | 0.80, 140% | 0.34, 0.50% |

- The 140% is seed422: on a saddle its gradient falls to about 5.7e-3, and then the
  length more than halves.  So the risk of a loose tolerance is not only a few %.
- Tighter, rerun (variant `spotsTol3`): on the 60 fresh cases 3e-3 gives at most 0.14%
  (chain514) and takes 1.05x the steps on trees, 2.2x on chains (chain514 alone
  21,449 instead of 3608).  On the benchmark it gains 2.6% on seed218 and at most
  0.2% elsewhere.
- So 5e-3 costs little on 173 cases, but passed two saddles narrowly (seed422, and
  seed206 at about 5.4e-3).  Do not loosen it without a saddle check.

## Valid in, valid out (`keepValid`, 2026-12-24)
`optimizeTreeLength(keepValid=True)`, the default (not for 'never'): if the tree
given passes `detectCollisions` in the configurations given, so does the
result, with every node condition within 1e-4, and it is no longer (to 1e-6).
1. **During the run** (NewGD's `keep_feasible`): a step from a feasible state is
   accepted only if the state *after* the inner loop's repair is feasible (node
   conditions, no overlap); else the run goes back and halves it, at most 10
   times, then stops there.  (`max_inequality_violation` bounds only the outer
   step's overshoot, and gives up after 8 halvings.)  A trial state longer than
   twice the start is refused without measuring its clearances: they are
   sampled in proportion to the length, and a huge inner step (1e7) ran out of
   memory.
2. **At the end** (`lastValidState`): if verifyFinal's check, the node
   conditions or the length fail on the rebuilt tree, a late state of the run
   (then of the length-only run) that passes all three is returned, at worst
   the tree as given; `run.fallback` says which.  Needs verifyFinal.

3. **Exceptions** (since 2026-12-25): anything raised during the run gives a warning
   and the last valid state, not a lost run.  NewGD ends the run at its shortest
   feasible state (`result.error`); a failed length-only run or search is left out;
   a result that cannot be rebuilt or checked goes to 2.  Only unusable arguments and a
   record of another call still raise.  `testKeepValidExceptions` makes each part fail.
   (Code that stops a run by raising must derive from BaseException.)

The guarantee rests on these checks, not on the inner loop working:
`testKeepValidFaultyRepair` replaces 30% of its steps by random ones, and
`testKeepValidFallback` makes the final check fail.  It is for the
configurations given and `detectCollisions`' own tolerance, not for
configurations in between or the states a step passes over (`noPassThrough`, below).  Records made
before have no `keepValid` and rerun without it.

Whole runs with and without it and the inner-loop fix (`keepValidStudy.py`,
`adaptiveSpeedStudy.py --variants free kept`), all from valid starts:

| | neither | revert rule | inner-loop fix | both |
|---|---|---|---|---|
| 14 of the plan's 15 cases: states outside the feasible set | 18 | 0 | 3 | 0 |
| ... length, against neither | - | at most +0.02% | at most +0.02% | at most +0.02% |
| chain304 | 1170 after 1 h, still running | 264.78 | 264.79 | 264.79 |
| 'always', chain310 | 95.93 | -45.7% | -45.7% | -45.7% |
| 'always', chain337 | 143.17 | -39.9% | -39.8% | -39.8% |
| 'always', chain321 | 93.68 | -26.1% | -26.1% | -26.1% |
| 'always', chain301 | 95.06 | -5.7% | -5.7% | -5.7% |
| 'always', chain328 | invalid (node error 7e-3) | valid | valid | valid |

- Either change alone rescues the stalled runs: halving finds a step that needs
  no impossible repair.  Both are kept: the rule is the guarantee, the fix
  removes the cause (and with it every result meets final_tol 1e-5; with the
  rule alone 4 chains (7 runs) ended between 1.3e-5 and 9e-5).
- No case fell back to an earlier state at the end.
- Cost: none measurable.  Five cases run at once in all four combinations took
  the same CPU time within 3%.  Rescued runs take more steps because they go
  on; chain337 and chain326 ('adaptive') take 2952 instead of 234 and 6510
  instead of 2705 for 0.002% and 0.04%.

## Every contact spot of a pair (`allSpots`, 2026-12-24)
`optimizeTreeLength(allSpots=True)`, the default: a pair of parts that comes
within the cutoff in several separate places gives the optimizer an inequality
for each, not only for the closest (`TreeClearance.evaluate(spots=...)`, whose
`result.spots` holds the others).
- Why: a step kept clear of the one reported place runs into the other.  In
  seed251, links j5 and j9 touch in two places 2.1 r apart; the reported point
  jumped between them, and every step was halved to 1/500 or less.
- Finding them (`contactSamples`): local minima of the distance over both parts'
  samples.  Two straight parts have one; with one straight part they are minima
  along the other; otherwise a grid of every 4th sample is searched as well.
  Against an exhaustive search on 25 states each of 19 runs, everything left out
  either led down to a spot already found, or lay along one long, nearly
  parallel contact (seed227) with values equal to about 1e-4 r.
- All are refined before the lowest is chosen.  Without `spots` the closest
  *samples* are chosen first, which could give the higher of two places (by
  3e-5 r in seed251).
- Not reported: a place within 0.5 r of a lower one on both parts, and, with
  flat ends, one at a flat end or inside a part, where the round distance is not
  the flat-ended one.  The pair's own clearance still covers these, so validity
  does not depend on this list.
- Records made before have no `allSpots` and are rebuilt and resumed without it.

Whole runs with and without it, all from valid starts (`contactSpotStudy.py`,
`adaptiveSpeedStudy.py --variants kept spots`; 27 pairs of runs):

| | one spot per pair | every spot |
|---|---|---|
| seed251 | 731.4 after 1 h, still running | 567.4, ended after 46 min (144.1 since the next fix, "Known issues") |
| 'always', chain337 | 86.242, 518 steps | 86.042, 2613 steps |
| the other 25: length | - | the same to 0.002% |
| the usual 15 cases: inner iterations | - | 0.95x (seed226 0.45x) |

- All finished results are valid, and no state of a main loop left the feasible
  set.  (One state inside seed214's final pass overlaps by 4e-7 r more than the
  tolerance, with and without; the state returned after it does not.)
- Cost: 9-25% more time per evaluation on an idle machine (7 runs' states).
  From a start with many collisions (testUnrepairableStartGivesUp) it was about
  1.6x per step before straight parts were treated apart.
- The runs were made just before that speed-up; seed226, seed227, seed209 and
  chain336 rerun with the final code end at the same lengths.

## Fewer pairs evaluated: smaller cutoff or a risky set (`adaptiveSpeedStudy.py`, 2026-12-24)
Two ways to measure fewer (configuration, pair)s in the collision-avoiding
runs.  Since this study the default `cutoff` is 0.5r
(`DEFAULT_CUTOFF_RADII`); "the default" and base below had 2r, and `riskyOnly`
is off by default:
- `cutoff`: pairs farther apart are skipped.
- `riskyOnly=True` (new; `tubeClearance.RiskySet`, the user's idea): only
  pairs whose bounding boxes have come near enough for the tubes to overlap
  are measured.  A pair enters when the boxes of its center lines are at most
  the sum of the radii (+ 0.01 r, for the sampling) apart and leaves once they
  are 0.5 r farther.  So no pair outside the set can overlap, at any state
  evaluated.  The set depends on the states seen before: every run has a
  `clearanceInequality` of its own, and `riskyCheckpoint` (a Custom rule that
  never stops) keeps the set in the checkpoints, so a resumed run is the same
  bit for bit (testKilledRiskySetResumes).

Runs of 'adaptive' on 10 trees (4-10 joints) and 5 chains (4-8) that start
valid, against the default; total time, 10 workers:

| | trees, time | steps | chains, time | steps |
|---|---|---|---|---|
| cutoff 1r | 0.79 | 1.00 | 0.80 | 1.00 |
| cutoff 0.5r | 0.58 | 1.00 | 1.69 (0.63 without chain304) | 1.00 |
| riskyOnly | 0.68 | 1.00 | 0.67 | 1.04 |

- All runs are valid, and as long as the default's to within 0.02%,
  except chain304 (below).
- **No outer step met a pair too late.**  Of some 56,700 (configuration,
  pair)s that came within the cutoff or the set (all variants), none already
  overlapped after an outer step; 15 did inside the inner loop, all while
  chain304 blew up (below).  So reverting a step when a new pair collides
  would never have happened.
- Neither can hide an overlap at an evaluated state: a pair beyond the cutoff
  is that far apart, one outside the set has separate boxes.  They differ in
  the warning they give: the cutoff reports a pair from 0.5r on, always; the
  risky set from when the boxes meet, which can be anywhere from far apart to
  touching.  The cutoff is also faster (it drops pairs whose boxes meet while
  the tubes are apart) and needs no history.
- chain304 is decided by round-off, not by the pairs: around state 533-547
  NewGD's inner loop repairs the node error (riskyOnly: goes on to a 5.5%
  shorter tree), stalls at ||e|| = 1.1e-4, just above `constraint_tol`
  (default, cutoff 1r: 200 steps count as infeasible, and an old state is
  returned), or takes a huge step (cutoff 0.5r: length 300 to 1171, with an
  overlap of 0.32 r; it ends 6.9% longer after 4.1x the time).  At the
  state before that step, cutoffs 0.5r, 1r and 2r give the same outer step,
  with no overlap after it.  See Known issues.

## Faster 'adaptive': the options together, and pinning (`adaptiveSpeedStudy.py`, `pinStudy.py`, 2026-12-24)
FAST = `cutoff=0.5 * r` with `avoidStopping=(Patience(rtol=1e-6),
ProjectedGradient(1e-2))`.  pin = pinStudy.optimizePinned, its last stage with
FAST's options: at the length-only descent's first collision the colliding
modules and link ends are pinned where they are (`Pinned()`), the rest goes on
to its next collision, and so on; then every pin is released and the
collision-avoiding run starts there (the user's idea; a study, no option).

45 cases that start valid (10 trees and 5 chains of the plan's suite, 20 trees
and 10 chains more drawn at random from the 2026-12-23 benchmark), all runs
valid, against the default 'adaptive'.  (seed251, a 46th: see below.)

| | time, total | time, median | steps | longer > 1% | shorter > 1% |
|---|---|---|---|---|---|
| FAST, 30 trees | 0.53 | 0.60 | 0.75 | seed206 +1.6% | - |
| FAST, 15 chains | 0.88 (0.37 without chain304) | 0.46 | 0.43 | chain304 +6.9% | - |
| pin, 30 trees | 0.37 | 0.44 | 0.48 | seed206 +1.6%, seed222 +36.7% | seed220 -19.6%, seed255 -6.2%, seed209 -2.6% |
| pin, 15 chains | 0.40 | 0.43 | 0.31 | chain301 +2.5%, chain328 +1.9% | chain304 -5.5% |

- FAST's median change in length is +0.005% (trees) and +0.011% (chains).
  chain304 is the inner-loop blow-up (Known issues): 3.8x the time.
- With the risky set instead of the cutoff (plan's suite): 0.54 on trees, 0.33
  on chains; with both, 0.50 and 0.29.  Little more than FAST, for more code.
- Pinning against FAST: 0.68x the time on trees (faster on 20 of 31, slower on
  6); on chains no gain (median 0.97, faster on 7 of 15, slower on 6; the
  total, 0.46, is chain304's blow-up).
  It saves steps, but the released run can go to another local minimum, better
  or much worse.  So it is not a safe speed-up; as a cheap second start (keep
  the shorter of the two) it might be worth a study.
- Stalled runs stay stalled: seed251 returns the same 736.66 with FAST and
  with pinning as in the benchmark.
- 5 trees that start colliding (apart from the above): all valid, every start
  repaired before the first recorded state; FAST 0.59x the time, 0.71x the
  steps, at most +0.49% (seed283).
- **Reverting a step when a new pair collides** (the user's idea) was not
  implemented: in none of the runs, valid or colliding starts, did an outer
  step bring in a pair that already overlapped.

## Could pairs be checked lazily? (`lazyPairStudy.py`, 2026-12-24; a measurement only)
Replays recorded states of 14 tree and 10 chain 'adaptive' runs (their
collision-avoiding stage).  Lazy: a (configuration, pair) is measured only
once the motion of its objects since its last check could have brought its
clearance to `near`.  Output `save/lazyPairs/` (results.json, lazyPairs.png).
Median evaluate time over the current one (cutoff 2r):

| | trees | chains |
|---|---|---|
| lazy, near 0.1 r | 0.39 | 0.32 |
| lazy, near 0.5 r | 0.50 | 0.39 |
| no laziness, cutoff 0.1 r | 0.48 | 0.45 |
| no laziness, cutoff 0.5 r | 0.59 | 0.56 |
| no pair measured (fixed cost) | 0.17 | 0.23 |

- 12 of the 14 trees start valid; on those alone the medians are the same to
  within 0.01.
- Lowering the existing `cutoff` option gets most of the gain with no new
  code; laziness adds 0.09 (trees) and 0.17 (chains) at 0.5 r.
- Within 2r: 17.8% of (configuration, pair)s on trees, 10.1% on chains; due
  at near 0.5 r: 10.0% and 2.5%.
- Measured values are identical, and no left-out pair overlapped there or at
  the next state.  But these states come from runs that saw every pair
  within 2r.  An outer step moves a pair up to 0.72 r (trees, 99th
  percentile), so with near or cutoff 0.1 r a step could reach a pair the
  optimizer was not told about.  Whether 0.5 r changes the runs needs runs.
- Not included: lazy's own bookkeeping (the motion of each object).

## Local minima on seed5 and seed8 (`localMinimaStudy.py`, 2026-12-23; a study only)
Do other starts reach PSO's basin (21.95 / 27.03)?  Starts: the tree's own
variables plus Gaussian noise of standard deviation 1e-2, 3e-2, 1e-1 (run
with 'adaptive'), and states along the full length-only descent at 0, 10,
..., 100% (run with 'always' from that state; colliding states skipped).
Output `save/overnight/2026-12-23/minima/` (minima.png, minima.md, trees/
with `<label>_best.tree`).  The runs take 15-20 min each on a loaded
machine, so by the morning of 2026-12-23 34 of the 70 had run (interleaved
across tree and start kind; the script resumes where it stopped):

| tree | perturbed 1e-2 | perturbed 3e-2 | perturbed 1e-1 | descent states |
|---|---|---|---|---|
| seed5 (PSO 21.95) | 6 runs, all 39.266 | 6, all 39.266 | 6: 39.175-39.266 | 0%: 39.266; 20, 30, 50, 80, 100% collide |
| seed8 (PSO 27.03) | 5, all 63.327 | 5, all 63.327 | 5, all 63.327 | 0%: 63.327; 20, 30, 50, 80, 100% collide |

- **No start came near PSO's basin** (none within 10%); all 34 runs are
  valid and converged.  Perturbations up to 0.1 in q fall back into the
  same minimum (seed5's best, 39.175 at noise 0.1, is 0.2% below it).
- The descent offers almost no other starts: from 20% on, its states
  collide on both trees (seed5 first collides at state 59 of 909).  So
  local perturbation and restarting along the descent do not escape.
  Reaching PSO's minimum presumably needs a global move (how PSO's trees
  differ from these was not examined), such as the deferred PSO +
  gradient-descent combination proposes.

## Where the time goes (`profileCollisionAvoidance.py`, 2026-12-23)
`optimizeTreeLength` with 'adaptive' and 'always' on seed1_5joints,
seed5_6joints and chain302_6joints (4 configurations, recording on), each
run under a stack sampler (shares per category) and again under cProfile
(`.prof` files).  Output `save/overnight/2026-12-23/profile/` (profile.png,
profile.md, `<label>_<check>.prof`: `python -m pstats` or snakeviz).

| run | wall (s) | clearance | clearance Jacobians | inner loop | projection | schedule | recording | verifyFinal |
|---|---|---|---|---|---|---|---|---|
| seed1 adaptive | 398 | 80% | 14% | 4% | 0% | 1% | 0% | 1% |
| seed1 always | 416 | 82% | 13% | 3% | 0% | - | 0% | 0% |
| seed5 adaptive | 1186 | 88% | 8% | 2% | 0% | 1% | 0% | 0% |
| seed5 always | 1213 | 90% | 8% | 2% | 0% | - | 0% | 0% |
| chain302 adaptive | 698 | 74% | 11% | 6% | 2% | 6% | 0% | 1% |
| chain302 always | 866 | 82% | 12% | 4% | 1% | - | 0% | 1% |

- **The clearance is the cost**: 74-90% of wall time, its Jacobians another
  8-14%.  NewGD itself (inner loop and projected step with its QR/SVD) is
  3-8%; recording under 0.1%; the adaptive schedule's checks 1% on trees,
  6% on the chain.
- Inside `TreeClearance.evaluate` (cProfile, cumulative, share of evaluate):
  the flat-end values (`_flatValues`) 35-47%, of which the exact flat-end
  distance (`flatEndDistance.distance`, ~2 ms a call in Python) 12-19%;
  the per-pair k-d queries (`closestSamples`) 17-28%; building the per-pair
  views (`_Prepared.__init__`, about 170 per evaluation on seed5) 16-20%,
  and their k-d trees 5-8%; the material Jacobians 7-13%; edge and frame
  samples 6-10%; forward kinematics 1-3%.
- Worth speeding up, as planned here: build each object's view and k-d
  tree once per configuration and evaluation rather than once per pair;
  vectorize the flat-end distance across pairs; batch the k-d queries.
  NewGD's linear algebra is not worth touching.  (Measured more closely in
  "Clearance speed-ups" below: the first two were already so, and the third
  saves little; what helped was different.)
- Times are approximate: the machine ran 20-21 single-threaded processes.
  The sampler adds about 30% (seed1 'always' took 318 s plain, 416 s
  sampled, same load); cProfile about as much (its runs took 0.95-1.1x the
  sampled ones).  'adaptive' costs about what 'always' does on these trees,
  since its run from the found state dominates.

## Clearance speed-ups (`timeClearance.py`, 2026-12-23)
`TreeClearance.evaluate` is 1.16-1.78x faster (first commit; 1.19-1.89x
with the second, below), with **bitwise identical clearances and
gradients**: on 120 recorded states of the profile runs
(seed1_5joints, seed5_6joints, chain302_6joints, 40 each) and 36 of the
benchmark's largest (seed209_10joints, seed201_9joints, chain309_8joints,
12 each), all from `collisionCheck='always'` runs, evaluated as the
optimizer does (flat ends, cutoff margin + 2r).  `timeClearance.py` runs
the old and new code in alternating subprocesses (CPU time, 4 rounds) and
checks every output against a reference from the old code.  Output
`save/clearanceSpeed/` (timings.png, timings.json, reference.npz).

| case | before (ms) | after (ms) | speedup |
|---|---|---|---|
| seed1_5joints | 178 | 153 | 1.16x |
| seed5_6joints | 255 | 186 | 1.37x |
| chain302_6joints | 207 | 173 | 1.20x |
| seed209_10joints | 760 | 427 | 1.78x |
| seed201_9joints | 322 | 279 | 1.16x |
| chain309_8joints | 484 | 340 | 1.42x |

(The machine ran 13-15 other single-threaded processes; repeated
comparisons agree to a few percent.)  What changed:
- **Flat-end sampling is culled** (`flatEndDistance.lowerBound`, used in
  `minimizeOverCenterLines`).  The flat-end distance was already vectorized
  across pairs (about 25 `distance` calls per evaluation); the cost was its
  first pass, the distance at every sample of the round part's whole center
  line (19-31 thousand points per evaluation at r/20).  Now each piece of
  the flat part has a ball holding its center line (`Tubes.ballC`,
  `ballR`), the distance to the nearest ball less r bounds `distance` from
  below, and a sample whose bound is more than the search's slack above
  its row's known distance is skipped: it can be neither the minimum nor
  make its interval searched, so the result is unchanged.  A fifth to a third
  of the samples remain; that pass went from 24-32 to about 10 ms per
  evaluation.  The root search itself was 10-14 ms, so loosening its 1e-12
  tolerance would gain at most ~4% (and change the gradients): not done.
- **k-d trees are built with `balanced_tree=False, compact_nodes=False,
  leafsize=32`** (`_Prepared.tree`): for these polylines builds plus queries
  take about half the time of scipy's defaults, with the same nearest
  neighbours (2471 queries checked separately, and the outputs above).
- **`_Prepared` does less**: a full view uses the samples as they are
  (rather than interpolating with weight 0) and computes its step lengths
  once; a windowed view's interior is a slice of the samples (the
  parameter is nondecreasing; checked, with the old path as fallback) and
  reuses the full view's repeat test; bounding boxes are computed on first
  use and only for the current configuration's views (all views of every
  earlier configuration were stacked again for each configuration);
  `length` (only read for full views) is lazy.  Checked on 4592 views:
  identical arrays.

Measured and not done:
- **One tree per object per configuration** was already the case: full
  views' trees are built at most once per evaluation.  The trees still
  built per pair are those of the windowed views (86 per evaluation on
  seed5, each used once).  Querying the windowed view's points against the
  other object's full tree instead is slower (0.48 against 0.33 s on
  seed5's queries): a query costs about 15x what inserting a point does,
  so querying the smaller set against the larger set's tree wins.
- **Batching the k-d queries** saves only the call overhead, about 30 us a
  call, ~200 calls per evaluation: at most 3% (and `distance_upper_bound`
  must be a scalar, so pairs would be grouped by bound).

Then (second commit) **the loops in `_materialJacobians` and
`_configuredPieces`**, again bitwise identical on all six cases: 13-22 ms
per evaluation before, 9-12 after (in-process timings of the two methods),
so 1.02-1.09x on the whole evaluation (median per case, measured with
`--parallel`); 1.19-1.89x over the start in all.
- A frame object's vertex positions and vertex Jacobians, computed in
  phase 1 (`_frameSamples`, now kept on its `_Samples`), are reused by
  `_framePieces` and by the SIDE jobs of `_materialJacobians` instead of
  being recomputed (the same arithmetic, so the same values).
- Disc, ball and surface points on frame objects were one
  `spatialPointJacobian` call per vertex term (~170 per evaluation, one
  point each); they are now grouped by the node frame they are rigid with,
  one call per frame.  Each term's rotation and sum are still done one at a
  time, in the old order, to keep the sums identical.
- `_Pieces.moved` builds Pieces directly (no `dataclasses.replace`);
  `_framePieces` takes its cross product and norm without `np.cross` and
  `np.linalg.norm`'s overhead (same formulas).
- What is left in them is the per-job and per-term Python (small 3x3
  products); batching those would change the rounding.

Timing note: alternating old and new runs on this machine (13-15 other
processes) gave per-round ratios from 0.7 to 1.9 for this ~5% change;
`timeClearance.py --parallel` runs both versions of a round at the same
time, and its rounds agreed within a few percent.

Where the time goes now (seed5, ~180 ms per evaluation, wall-clock
wrappers): the flat-end values about 55 ms (the center-line search 37, of
which `Tubes.at` 12; the material Jacobians 6; configuring the pieces 3),
the k-d queries and builds 45 ms, `_Prepared` 20 ms, frame and edge
samples 15 ms.  The largest remaining items are inherent k-d work and the
center-line search.

## Test cases by category (`testCases.py`, 2026-12-25)
`testCases/manifest.json`: 40 cases in each valid category, 36 invalid.  Report
each category separately; never pool the invalid ones.  "Valid": no collision in any of
the case's configurations and no turn of pi or more.

| category | made by | configurations |
|---|---|---|
| gimbalChain | gimbal algorithm, random axes (4-8 joints; the benchmark's 300-339) | as built + 3 random |
| randomChain | random poses in a cube of side 10 r (4-8) | neutral + 3 random |
| wafrNeutral | WAFR algorithm, random axes (4-10) | neutral only, all it guarantees |
| wafrTree | the same trees, those also valid in the others (40 of 49) | neutral + 3 random |
| randomTree | random poses, branching (4-10) | neutral + 3 random |
| invalid | labelled by what is wrong (below) | the category's |

- Random placement: a joint that makes the design invalid is drawn again, since of whole
  random designs of 7 joints none in 60 was valid.  5 of 85 seeds found no placement in 300
  draws and were left out, which favors easier designs, mostly at 8-10 joints.
- The randomly placed designs start much shorter (17-96 r) than the constructed ones
  (33-1570 r): there is less to gain on them, in tighter space.
- Rebuilt 2026-12-26 for round outward ends: 8 random chains and 15 random trees that reached into one were
  replaced by new seeds (6 of them kept in invalid, labelled 'only in an outward round end'), and 32 of the 40
  WAFR trees came out up to 6% longer (room for leaves' round ends).  The other cases are unchanged.
- Gimbal chains end in a waypoint, which has no joint part, so that end of theirs stays flat.
- Labels of invalid cases: collides in neutral, collides in other configurations, turn of
  pi or more (no tree can be built), joints off their axes (a state from the middle of a
  descent, `q_initial`), tubes pass through each other.
- `load()` refuses a case whose length is not the manifest's: its construction changed.
- `--check` rebuilds all, `--plot` makes `testCases/categories.png`, `--show NAME --save FILE` writes
  files for `viewConfigurations.py`; `adaptiveSpeedStudy.py --suite <category>` runs one.

Results, 'adaptive' with the defaults (`categoryBenchmark.py`, 2026-12-27, exact repair step):

| category | valid | converged | final length / as built, median (range) | median s |
|---|---|---|---|---|
| gimbalChain | 40 of 40 | 40 | 0.38 (0.29-0.68) | 152 |
| randomChain | 40 of 40 | 40 | 0.76 (0.41-0.90) | 13 |
| wafrNeutral | 40 of 40 | 40 | 0.11 (0.04-0.49) | 54 |
| wafrTree | 40 of 40 | 40 | 0.12 (0.04-0.51) | 102 |
| randomTree | 40 of 40 | 40 | 0.71 (0.48-0.92) | 16 |
| invalid (30 that can be built) | 28 repaired | 27 | 0.38 (0.04-1.19) | 38 |

- No valid start needed the fallback.  Times: 10 runs at once.
- Not repaired: lengthOnlyTangled8 (tubes through each other) and wafrTree242.
  offAxis302 ends valid but not converged.
- What round outward ends cost, on the 113 cases whose start did not change (total length): gimbalChain +0.08%,
  randomChain +0.5%, wafrNeutral +0.2%, wafrTree +0.1%, randomTree -0.1%.  The median change is at most 0.2%;
  18 are over 1% longer and 2 shorter.  Of the cases that changed by 5% or more, most earlier results reach into an outward end.
- WAFR cases with a changed start mostly end within 1% as well; the largest changes are other minima, in both
  directions (wafrTree207 47.0 -> 69.2, wafrTree236 55.1 -> 49.4), besides wafrNeutral202, 706.7 -> 164.8.

### 'staged' against 'adaptive' by category (`categoryBenchmark.py --against stagedSpots`, 2026-12-27)
With NewGD's exact repair step (`ab65c01`), both strategies in one batch, 10 runs at once; ratios are staged /
adaptive, lengths over all cases of a category:

| category | valid and converged, both | total length | shorter / longer by over 1% | range | total time | median time | fell back |
|---|---|---|---|---|---|---|---|
| gimbalChain | 40 of 40 | 0.992 | 8 / 0 | 0.96-1.01 | 0.74x | 0.64x | 4 |
| randomChain | 40 of 40 | 0.991 | 7 / 2 | 0.87-1.16 | 2.1x | 1.4x | 10 |
| wafrNeutral | 40 of 40 | **0.81** | 25 / 1 | 0.31-1.11 | 0.54x | 0.52x | 4 |
| wafrTree | 40 of 40 | **0.80** | 17 / 4 | 0.37-1.20 | 0.69x | 0.68x | 8 |
| randomTree | 40 of 40 | 0.988 | 10 / 6 | 0.79-1.22 | 1.7x | 0.96x | 12 |

- On designs from the constructions (gimbal, WAFR) staged is now both shorter and faster.  On random
  placements, which start short, it gains about 1% and takes about twice the time in total.
- It is not always shorter: 13 of 200 are over 1% longer, up to 22%.
- No result of either strategy needed keepValid's fallback on the valid starts.
- With the old repair step (2026-12-26) staged fell back 39 times instead of 38 but took 1.3-5.1x the time,
  gained less on wafrTree (0.91), and one run of 200 ran out of memory.
- Starts that collide (30 cases, promised nothing): each strategy repairs 28.  Neither repairs wafrTree242
  or lengthOnlyTangled8.  Staged is over 5% shorter on 9 and longer on 2 (wafrTree202 260 -> 455, wafrTree230 195 -> 232).
- Recommended as the default (not changed: the user's decision).

## Real designs: hexapod and PUMA arm (`robotCases.py`, 2026-12-27)

- `hexapodTree()`: the axes of `examples/trees/algorithmHexapod.py` in units of r, the joints of the
  printed trees (`TransverseRDS3225`, `CoaxialRDS3225`: 2.842 r and 1.891 r long, +-90 degrees), the
  "twist" joints coaxial.  WAFR construction.  The feet may slide along their axes.
- `pumaChain(layout)`: the axes of `examples/pumaArm.py` (1 r = 100 mm), generalized gimbal
  construction, a type per joint (T transverse, +-90 degrees, 2 r long; C coaxial, +-180 degrees, 2 r).
  The tool is a hemisphere 2 r in front of the last joint, `fixedToParent`.
- `fixedToParent` (Tip, EndTip; default False): the descent keeps the tip where it is relative to the
  joint before it.  Every other tip slides along and turns about its axis.  Checked: the arm with the
  tool ends exactly 2 r longer than without it, every joint in the same place.  PSO ignores it.
- `pumaIK(X)`: all solutions (up to 8) of the inverse kinematics of the axes, in closed form.  A design
  slides its joints along their axes, so `configurationOf(chain, q)` gives the same motion in
  any design; it handles axes that a construction reversed.
- Tests: `test_robotCases.py`.

### Results: neutral only, and the arm's joint types (`robotStudy.py`, `robotReport.py`, 2026-12-27)
Neutral only, 'adaptive' and 'staged', NewGD `ab65c01`; every result valid and converged unless said.

- **Hexapod:** 1262 -> 81.5 r with both; staged's two-stage run gave up and it fell back to adaptive (483 and 583 s).
- **PUMA, 64 joint layouts from the gimbal construction** (286-304 r): 128 of 128 valid and converged, 12.3-30.6 r.
  Staged is 5% shorter in total (over 1% shorter on 32, longer on 12) in 38 min against 48.
- **Workspace coverage** (`pumaWorkspace.py`): the share of poses sampled from a cube of side 10 r, centered 5 r inwards
  from the neutral end pose, that some inverse kinematics solution reaches within the joint limits (collisions
  not considered; 20,000 poses).  All coaxial reaches 0.79, as much as the arm can at all; 5 other
  layouts lose nothing, such as CTCCCT.  The real arm's CTTCTC reaches 0.21 with +-90 degree transverse joints.
- **Progressive choice** (`progressiveLayouts.py`): for given joint poses a type affects only the links on either
  side, so dynamic programming along the chain over type, slide and turn (grid: 0.25 r, 30 degrees) gives the
  shortest links of every layout in one pass, for length alone.  Its CSC lengths equal `shortestCSC`'s on 600 of 600 random pairs.
  32 of its 64 designs are collision-free in neutral.
- **Those 32 are far better starts than the gimbal construction:** all optimized to valid results, 30% shorter
  in total than from the gimbal start, 30 shorter by over 1% and none longer (TCCCTC 24.5 -> 9.8 r).  So the gimbal start's
  results are often poor local minima.  The other 32 start with collisions; a valid result came from 3.
  Unlike the constructions, this start guarantees nothing.
- **Pareto front of coverage against length** (figure: `robotReport.py front`):

  | start | front (coverage, length in r) |
  |---|---|
  | gimbal only | TTTTTT (0.12, 12.3), TTTTTC (0.21, 13.9), TCTTTC (0.21, 15.5), CTTCCT (0.34, 15.7), TTCTCT (0.45, 18.5), CCCCTC (0.63, 18.6), CTCCCT (0.79, 18.9) |
  | either | TCCCTC (0.53, 9.8), CTCCTC (0.56, 10.7), CCCCTC (0.63, 11.3), CCCTCT (0.76, 15.8), CTCCCT (0.79, 18.9) |

  All coaxial (26.9 r) is not on either: CTCCCT covers as much.

### Results: the arm in many configurations (`robotStudy.py configurations`, 2026-12-27)
Collision-free in neutral and n sampled configurations (three nested sequences per layout, both strategies).
"Unseen": the share of 100 held-out configurations, from the layout's own workspace, in which the result does not
collide.  Lengths are staged's medians (range), in r.

| layout (coverage) | start | configurations from | neutral | 10 | 30 | unseen, 10 / 30 |
|---|---|---|---|---|---|---|
| TTTTTT (0.12) | gimbal | poses all reach | 12.3 | 14.1 (13.0-14.6) | 15.3 (14.7-16.7) | 82% / 87% |
| CTTCCT (0.34) | gimbal | poses all reach | 15.8 | 15.7 | 15.7 | 33% / 37% |
| CTCCCT (0.79) | gimbal | poses all reach | 18.9 | 18.9 | 22.6 (19.1-22.6) | 40% / 50% |
| CCCCCC (0.79) | gimbal | poses all reach | 26.9 | 30.6 (27.9-30.6) | 30.7 (30.6-35.2) | 24% / 26% |
| CTTCCT | gimbal | own workspace | 15.8 | 19.2 (15.7-22.2) | 21.6 (15.7-22.2) | 64% / 68% |
| CTCCCT | gimbal | own workspace | 18.9 | 41.0 (18.9-41.1) | 41.6 (21.7-42.2) | 63% / 65% |
| CCCCCC | gimbal | own workspace | 26.9 | 44.1 (30.6-44.7) | 44.9 (34.8-46.2) | 67% / 68% |
| TCCCTC (0.53) | gimbal | own workspace | 24.5 | 35.4 (24.9-43.7) | 42.3 (40.5-46.5) | 51% / 76% |
| CCCCTC (0.63) | gimbal | own workspace | 18.6 | 35.7 (34.0-42.7) | 41.5 (40.8-43.4) | 34% / 61% |
| CCCTCT (0.75) | gimbal | own workspace | 21.9 | 36.9 (22.5-37.0) | 42.3 (40.6-43.5) | 38% / 65% |
| TCCCTC | progressive | own workspace | 9.8 | 9.8 (2 of 3 sequences) | not run | 92% |

- **Gimbal starts:** no start collided in a sampled configuration, although the construction promises only neutral;
  240 of 240 runs valid and converged, no fallback, at most 31 min and 0.65 GB.
- **Progressive starts** (n = 1, 3, 10; TCCCTC, CCCCTC, CCCTCT), apart by whether they collide in a given configuration:
  - free (26 runs): all valid, 0.42 of the gimbal start's total length in 2% of its time;
  - colliding (28 runs): a valid result from 6, all CCCTCT.  CCCCTC (11.3 r in neutral) collides from n = 3 on, and TCCCTC in one sequence at n = 10.
- "Poses all reach" are those of the narrowest layout, TTTTTT: easy for the others, which then collide in most poses of their own workspace.
- Being valid in 30 configurations is not being valid in the workspace: 24-39% of unseen ones still collide (own workspace).
- Staged against adaptive from the gimbal start, total length (time): 0.88 (0.56x) on the shared poses, 0.94 (0.93x)
  and 0.955 (1.06x) on own workspaces; over 1% shorter in 42 of 120 pairs, longer in 5.
  Where most sampled configurations are demanding the two usually end in the same place.

## Known issues
- **A run that gives up could use up the machine's memory: fixed** (2026-12-26, NewGD 4b00a1a; wafrTree206 with 'staged').  Not the
  inner loop but NewGD's final pass, after the run has already given up:
  - The two-stage run starts from the length-only result, in deep overlap (1.8 r), finds no feasible state in 20
    outer steps, and `FeasibleWithin` stops it.  By then the inner loop has traded node conditions for overlap:
    ||e|| went from 0 to 4.6, and the overlap stayed at 1.4-1.7 r.
  - The final pass assumed that a run that gave up "holds the initial state".  That was true of the divergence guard, which
    restores it, but not of `FeasibleWithin`.  So it started at ||e|| = 4.6 and took full Gauss-Newton steps on the
    node conditions alone, never checking that a step reduces them.  Here they diverged: turning a joint moves
    what is beyond it in proportion to the links' lengths, so each step that lengthens them makes the next worse
    (largest variable 5 -> 1.6e4 in 32 steps, and on to 2e5).
  - The clearance samples center lines every r/20, so its memory follows the length: 12.8 GB, and the kernel killed
    the process (`adaptiveSpeedStudy.py` then waits forever for that worker).  Ordinary runs, repairs of colliding
    starts included, peak at about 200-350 MB, 200 of it the loaded libraries.
  - 26 of the 200 staged runs gave up this way; the final pass settled in the other 25, whose result is discarded anyway.
    With a memory limit the error is caught and the fallback gives adaptive's result (54.94, valid).
  - Now a run that never had a feasible state goes back to its start before the final pass, however it ended
    (NewGD's `test_never_feasible_returns_the_start`).  wafrTree206's two-stage run returns its start, ||e|| about 1e-15, with a
    peak of 211 MB; runs that reach a feasible state are unchanged.
  - That was not enough for a start off its node conditions (invalid-offAxis302, ||e|| = 56, with the repair step below):
    the final pass diverged from the start itself.  It now takes only steps that reduce ||e|| (NewGD a512632).
- **Repairs of deep overlaps took bad steps: fixed** (2026-12-27, NewGD ab65c01).  The Gauss-Newton step that repairs
  contacts moved every variable that crossed a bound onto it at once; from deep overlap the result was usually worse than
  not moving, and broke the node conditions (planned ||e|| of 6 to 42 from 0).  Now it is solved exactly within
  the bounds, and a step that no halving makes better is not taken.  Measured on a scratch copy (results the same as the
  commit's on 7 cases):
  - 'adaptive', the 200 valid starts: all valid and converged, no length over 1% different, time 0.97-1.04x by category.
  - The 200 two-stage runs of 'staged': 162 become feasible and converge (160 before; 15 gained, 13 lost), in 0.47x the total
    time.  With 'adaptive' where they fail, total length 0.932 of adaptive's (0.950 before), mostly from four WAFR trees.
  - Colliding starts: 27 of 30 repaired as before, but wafrTree202 gained and offAxis302 lost; 0.86x the time.
    Two are longer: wafrTree230 81.9 -> 195.0, tree802 39.6 -> 43.8.
  - The results tables by category above are from before this change.
  - Tried and not used: node conditions first (158 of 200), and also ||e|| limited to 0.1 (126 of 200; total length 0.951).
    A large ||e|| on the way does not mean a run is lost: 63 of the 162 passed through more than 1 in a repair.
- **The WAFR construction did not make room for leaves' round ends: fixed** (2026-12-26).  Everything built
  later stays outside a cylinder grown around what is there, but for a leaf the cylinder only held the ball
  through the rim of its flat end, sqrt((len/2)^2 + r^2), and the hemisphere reaches len/2 + r.  Tips and end
  effectors (always round) had this gap before.  Now a leaf adds a ball that contains its hemisphere
  (`makeKinematicTree.roundEndBall`).
  - Why the other ends need nothing: at a joint's distal end the balls of the links leaving it hold a ball of
    radius r there; the root's hemisphere is behind it and the tree grows forward; a new joint is placed
    4 r past the cylinder's end, and its own hemispheres point sideways or away.
  - A real failure, not only a gap in the argument: with parallel joint axes a later branch's waypoint tube ran
    into a leaf's hemisphere (8 of 50 trees made for it, `test_wafrConstruction.testRoomForLeafEnds`); none
    does now.  Rare: none of 400 random trees with long leaves collided even before.
  - Branching trees are built slightly differently, so their lengths do not compare with earlier ones.
  - 200 more random WAFR trees (seeds 1000-1199) are free of collisions in neutral.  Gimbal chains
    (`KinematicChain.appendGeneralizedGimbal`) were only tested: 400, none colliding, 200 of them with
    joints of 4 to 12 r.
- **Kinegami's WAFR construction could break its own guarantee: fixed**
  (2026-12-25).  It promises a tree without collisions in the *neutral*
  configuration (not in others).  `KinematicTree.addJoint` chose a joint's xhat to
  point as forward as possible, but searched about the global z and then turned
  about the joint's own.  Of 170 random trees, seed406 could not be built (a link
  turning 189 degrees) and seeds 230, 243, 249 and 418 collided in neutral; now all
  are built and none does (`test_wafrConstruction.py`).
  - Both searches (`orientJoint`, `addJoint`) are now the closed form
    `Joint.pointXhatToward`: xhat along the part of nhat perpendicular to z.  Same 170
    trees to the searches' own tolerance (xhat 3e-5, positions 4e-4 r, lengths 5e-7).  A
    search from an xhat exactly backward stayed there; that could only happen to direct
    callers of `addJoint`.
  - Origin: the implementation, not the paper.  The paper's ForwardOrientation maximizes
    xhat . nhat, which `orientJoint` does; `addJoint` then searched again, wrongly.  That
    code dates from May 2024, before the WAFR submission, so the published
    implementation had it too.  With `orientJoint` alone 50 of 50 trees equal the fixed ones.
  - **Every tree benchmark before this used the old trees** (gimbal chains are not
    affected): the same seed now gives another tree, on 148 of 169 seeds, of about the
    same length.  Compare tree results across this date by rerunning, or from the old
    code; the old trees are in the runs' records (`runRecord.loadRun(...).stages`).
Gradient-descent integration only; Kinegami's own known issues are in
`KNOWN_ISSUES.md`.
- **NewGD's inner loop stalled or blew up: fixed** (2026-12-24, NewGD
  `9575dbd`).  Runs then ended with 200 infeasible states and returned an old
  state as 'converged': 9 chain runs of the 2026-12-23 benchmark.
  - *Stall:* `_bounded_gn_step` froze a joint whose step would cross a bound
    where it *was*.  On chain304 the error was one arc angle of 1.1e-4 that
    should go to 0; the step took it to -1.6e-11, so it stayed at 1.1e-4, in
    every iteration.  Now it is moved onto the bound and the others re-solved.
  - *Huge steps:* with joints held, J J^T is nearly singular, and Cholesky
    sometimes succeeded all the same, with steps of 1e4 and more.  Now least
    squares without singular values below 1e-6 of the largest.
  - On 198 stalled states, 10 iterations: 4 became feasible before, 178 with the
    first change, 23 with the second, 198 with both.  Whole runs: see "Valid
    in, valid out".
- **The inner loop went round in circles between contacts: fixed** (2026-12-25,
  NewGD `34ef489`).  It repaired only the rows past the tolerance.  In seed251
  (10 joints) links j5 and j9 touch in two places in configuration 2 and one in
  configuration 3; repairing one configuration's contact pushed the other's to
  -1.9e-4, and back, and from 567.4 no step was feasible.  Rows a repair is
  predicted to violate are now repaired with it.
  - seed251 converges at **144.1** in 18 min.  Its slow first phase had
    mostly the same cause: 9 of 2276 steps are halved now, 83 of 532 before.
  - On 26 other runs (the 15 usual cases, the runs that stalled before) all
    valid, the same length to 0.001%, no rejected step; over all 27, 9% fewer
    inner iterations.  `repairStudy.py`,
    `save/overnight/2026-12-25/repair/repair.png`.
- **Two opposed contacts were taken for one: fixed** (2026-12-25, NewGD `1873b76`).  seed202 (10 joints,
  starts colliding) stopped valid at 439.6, not a minimum (projected gradient 0.49):
  no step can be repaired.  j6 is squeezed between the root in configuration 1 and j4 in
  configuration 3.  `_independent_rows` skips a row with less than 0.1 of its
  projection outside the rows already used, so that nearly *parallel* contacts
  count once.  These two are nearly *opposite* (cos -0.995): one is skipped, and
  repairing the other pushes it past the tolerance, in turn.  The stall begins as
  the pair crosses that 0.1.
  - Check (`collidingStudy.py DIR --stall --seconds 100`): with 0.01 instead, 272 steps
    from the last state reach 371.4, still falling; with 0.1, none.
  - The fix: a row nearly *opposite* to one already used is now used too, down to 0.01 of
    its projection left (`_independent_rows`, `opposed_tol`); nearly parallel ones still
    count once.  On 18 narrow grooves the old rule failed to converge in 13, the new in none.
  - Only for overlaps up to `max_inequality_violation` (0.01 r; NewGD `a82ed31`): repairing
    both can move the parts by 100 times the overlap.  Without that limit seed242, which
    starts 1.7 r deep and was repaired before, diverged.
  - Whole runs (old trees): seed202 converges at **251.3**; all 27 colliding starts are
    valid and converge, the other 26 at their earlier lengths.  Valid starts: 119 runs without the limit
    and 21 with it are all valid, converged and of the same length to 0.1%.
- **A link lying across the root's end stalled a run: gone with round outward ends** (2026-12-26).
  `wafrNeutral202` stopped valid at 706.65, not a minimum (projected gradient 1.1).  A straight part of link
  j3 lay flat across the *outside* of the root's end disc: one contact 1.94 r long, with one minimum that
  jumped between the disc's two edges, of which the optimizer saw one at a time (not two contacts, as first
  noted here).  From the same start it now converges, valid, at 164.85 (`plotOutwardEnds.py`).  A link can no
  longer lie on an outward end; long contacts elsewhere (two straight links side by side) could still do
  this, but none has been seen.
- **A run could crash in NewGD's least squares: fixed** (2026-12-25, NewGD `e8b1c25`).  seed282, 'always':
  numpy's `lstsq` (LAPACK gelsd) in `_bounded_gn_step` raised "SVD did not
  converge" on an ordinary, finite 54 x 86 system.  1 of 399 runs.  The exception
  lost the whole run.
  - It now falls back to scipy's gelss, which solves that system.  And whatever raises,
    `optimizeTreeLength` returns the last valid state ("Valid in, valid out", 3).
- **Local minima.**  Gradient descent stops in the local minimum its start
  leads to: seed5 40.1 and seed8 64.1, where PSO reaches 21.95 and 27.03.
  Two-stage and direct runs, and two-stage from the rebuilt tree or from
  the length-only state (`q_initial`), can end in different minima (seed1:
  20.533 vs 20.853; seed107: rebuilding escaped 18.36 for 13.95).
- **Outer steps can overshoot curved contacts.**  With
  max_inequality_violation r/2 a step that cut up to 0.5 r into a tube was
  kept and the inner loop undid its progress (seed108 stalled at 18.78,
  seed104 crept).  The default is now 0.01 r (see "seed108: the outer step
  overshoots a curved contact"); overshoots below 0.01 r are still kept
  and repaired, so a milder version of the creep remains possible.
- **Results before 2026-12-22 used the old defaults.**  The benchmark,
  comparison and fragility runs have been rerun (`save/benchmark_maxviol0.01/`,
  `save/compare/`, `save/fragility/`); the flat-end runs (`save/overnight/`)
  ran with margin 1e-3 r, contact tolerance 1e-4 r and the earlier
  sampling (straights and joint parts sampled more sparsely as described in
  "Clearance accuracy"), so their numbers need rerunning before they are
  quoted; the 10-tree end-to-end
  comparison (`save/refinement/endToEnd.md`) shows the direction (margin 0:
  total length 297.8 against 322.0).
- **Outward ends are round** (user, 2026-12-26): the root's proximal end and every leaf's distal end have a
  hemisphere that nothing else may enter, in `KinematicTree.collision` (`isOutward`, `JointHalf.roundEnds`,
  `roundEndsReach`: no end-to-end exemption there) and in the clearance (`FrameObject.roundEnds`).  Flat ends
  are for ends *inside* the tree, where round ones report overlaps between nearby tubes that the solids do
  not have: 69 of 160 valid results would be called overlapping.  Outward, flat ends only let other parts use
  the space just past the end (79 of the 160 did).  Tips and end effectors were round already.  Results
  from before 2026-12-26 were made with flat outward ends and may be invalid by the present rule.  A root or
  leaf that is a waypoint has no joint part, and its links' ends stay flat.  Tested by `testOutwardEnds`.
- **Flat end caps (the default) are conservative end to end.**
  KinematicTree's exemption for parts touching end to end is not modelled;
  it decided no result on 100 trees.  Evaluation costs 2x the round one
  (`flatEnds=False`).  `trueDistance=True` removes the underestimate beside
  flat ends, but gained no length on the benchmark or in continuing finished designs
  ("Do false contacts beside the inner flat ends still hold designs back?").
- **`trueDistance=True` can send two-stage runs from deep overlaps to worse
  minima** (seed103, seed104; see "True distance against flat ends").
- **`start='auto'` never returns the length-only result as it is**, even
  when it passes KinematicTree's check (with flat ends two-stage then
  usually stays there, as on seed123).
- **Evaluation cost** is mostly fixed per pair (k-d queries, preparing each
  object per configuration, the flat-end values), so coarser sampling saves
  little; the error budget fixes the spacing at r/20 anyway.  (Now
  1.19-1.89x lower: "Clearance speed-ups".)
- **testUnrepairableStartGivesUp is slow** (~50 s when this was written; 166 s on
  2026-12-24 with the other suites running) since straights are
  resampled as they grow (it gave up after 1 step in 4 s before, through
  the divergence guard; then after 20 steps in ~100 s; with
  max_inequality_violation 0.01 r, after 7 steps, again through the
  divergence guard).
- **Run records accumulate** under `save/runs/` (1-8 MB per call; the
  benchmark's 100 calls took 167 MB); nothing deletes them automatically
  (the test scripts' temporary records are deleted at exit).
  `pruneRuns.py` (2026-12-23) lists and, with `--delete`, removes old ones:
  `python pruneRuns.py [--root save/runs ...] [--older-than DAYS]
  [--max-total GB] [--delete]`.  It is a dry run without `--delete`; it
  only touches directories directly under a root that hold call.pkl, and
  never ones changed within the last hour (`--keep-recent`).  Scripts'
  records live in their own `DIR/runs` (e.g. `save/flatEnds/benchmarkTrue/runs`,
  317 MB): pass those with `--root`.  Tested in
  `test_runRecord.testPruneRuns`; not yet run with `--delete` on real data.
- **The error budget leaves out** one second-order term (the near-parallel
  search drifting by about alpha h / 2); the
  rounding of the default spacing to r/N covers the former at the defaults.

## Next steps
In the order planned:
1. Done 2026-12-22: the benchmark, comparison and fragility reruns with
   the current defaults (`save/benchmark_maxviol0.01/`, `save/compare/`,
   `save/fragility/`).
2. **Default strategy** (user, 2026-12-22; names of 2026-12-23): the
   default is `collisionCheck='adaptive'`, not `'staged'`.
   `'staged'` gives the best results (on the 25-tree benchmark at
   round ends: shortest within 0.01 on 22, at 0.69x the time of `'always'`;
   keeping the length-only result when it passes KinematicTree's check
   would make that 24, `save/strategy/candidates.md`), but how much better
   depends strongly on the tree, and when two-stage works it engages with
   few collisions.  While the methods are developed, test mostly with
   `'adaptive'` (stopping the length-only run at its first collision),
   which engages with collisions consistently: within 0.01 of `'always'`
   on 23 of 25 trees at 0.79x its time (before early stopping).  No separate KinematicTree check is added to the strategy:
   the clearance itself is being made to match KinematicTree (flat ends,
   end-to-end contacts).  Revisit the default once that is done.
3. **Flat end caps** are the default (user, 2026-12-22).  The true
   distance where two ends meet is implemented as an option
   (`trueDistance=True`) but gained nothing on the benchmark.  If it is
   wanted later: use it only in shallow overlap, and rerun the benchmark.
4. **Many more trees** (larger and more varied benchmarks) to understand
   where gradient descent does well and badly.  First round done
   2026-12-23: 97 trees of 4-10 joints and 40 gimbal chains of 4-8
   ("Bigger benchmark").  It left open: starts that already overlap,
   staged's choice of a valid but poor twoStage result (chain314), and
   collision-avoiding runs that creep for hours on the clearance boundary
   without meeting the stopping rules.
5. **PSO with gradient descent:** deferred (user, 2026-12-22) until (1)-(4).
   The user's current guess: run gradient descent to a local minimum, then
   PSO to try to escape to a lower one.
6. **NewGD:** merge `inequality-constraints` into NewGD's `main` (after
   review; both branches are pushed).
7. Smaller items: per-pair evaluation cost (1.19-1.89x lower,
   "Clearance speed-ups"; what is left is mostly k-d work and the flat-end
   center-line search).  (Done: checking collisions
   during the length-only run, `collisionCheck='adaptive'`; pruning run
   records, `pruneRuns.py`.)  The periodic schedule's "unguarded steps"
   turned out to be stretches of states missing the node conditions, which
   it skips (see the adaptive-schedule section): checking those too would
   have caught the one pass-through found (seed283).

8. **Watch the gradient tolerance** (user, 2026-12-24: 5e-3 for now, keep an
   eye on it).  On 173 cases the largest loss is 2.6%, but two saddles were passed
   narrowly, one worth 140% ("A looser gradient tolerance"): replay the
   tolerances (`toleranceStudy.py`) on every new benchmark.  Ideas: a tolerance
   relative to the length or the number of links; before stopping, a check that
   the state is not a saddle (a small perturbation, or a few more steps while
   the gradient is not falling).
9. **NewGD's inner loop**: the stalls of 2026-12-24 are fixed; see 12 for what is left.
10. **Guaranteed validity**: done (user, 2026-12-24: the construction gives a
   valid tree, and the descent should keep that, however rarely it matters);
   see "Valid in, valid out".  Not covered: configurations between those
   given, and, unless `noPassThrough` is given, passing through between two valid
   states ("Can a tube pass through another within a step?").  Open: whether
   `noPassThrough` should be the default (user, 2026-12-25; on 103,387 steps it would have
   refused none, and it costs about 9-23% of the time).
11. **Repairing contacts together** in NewGD's inner loop: done ("Known issues").
12. **Before PSO:** the two faults of 2026-12-25 ("Known issues"), opposed contacts and
   the least-squares crash: fixed.

## Environment
- numpy 1.26.4 is pinned in NewGD for compatibility with spatialmath-python
  and roboticstoolbox-python.  KinegamiPython's `.venv` has numpy 1.26.4 and
  spatialmath 1.1.14 (NewGD lists 1.1.15); the README tree example gives the
  same result under both.
- KinegamiPython's `.venv` has no pytest; run NewGD's tests from the WSL
  clone's `.venv`.
