# Bud-based growth backend: design

Status: 2026-10-15. Open-field oak adopted (rank 3, section 16); shadow fade checked (section 17). Next: forest and edge scenes (B3).

## 1. Why

treegen's premise is that trees come from an established simulation, not from
artistic rules. The current growth core is space colonization (Runions et al.
2007). That algorithm fills a given volume with branches. It has no time, no
buds, no resources and no age, and the crown shape is an input (the envelope).
Run as a 200-year simulation it produced a string of artefacts, each patched
with a rule: even fork spacing, whips, looping limbs, a first fork at 1.4 m,
forest trees no taller than open ones, flat-topped old crowns. About fourteen
rules now sit on top of it, and old trees are shaped almost entirely by those
rules interacting. `docs/HANDOFF.md` has the measurements for each.

The model that matches the premise is the self-organising, bud-based one of
Palubicki et al. 2009 ("Self-organizing tree models for image synthesis"),
the successor to space colonization from the same group. Its unit is the bud.
Structure is decided by light and by a resource budget, year by year, and the
crown shape is an output.

This document proposes building that as a second growth backend, comparing it
with the current one on the measurements already in the repo, and deleting the
patch rules if it wins.

**B0, done 2026-10-13:** section 3 was first written from memory and has now
been checked against the paper (Palubicki et al., SIGGRAPH 2009, sections 4.1
to 4.5 and 6). Section 3 below is the corrected version; section 3.7 lists
what changed and where treegen deliberately departs from the paper.

## 2. Scope

**Replaced:** the growth stage only, `treegen/core/growth.py`: attractor
seeding, the colonization loop, and the rules added to it.

**Kept unchanged:**

| Stage | Why it is unaffected |
| --- | --- |
| Light field (`core/light.py`) | Already what a bud model needs: exposure and light direction at any point, from own foliage plus neighbour proxies |
| Skeleton extraction, pipe-model radii, refinement | Work on the node graph (`pos`, `parent`, `birth`, `state`) and never look at how it was grown |
| Geometry, USD contract, viewer, previews, CLI | Downstream of the skeleton |
| Metrics and the definition-of-done batch | The yardstick for the comparison |
| Stage caching | Keyed on parameters and on a hash of the growth sources |

**Two couplings to fix,** found by searching the downstream code:

- `geo/sweep.py` takes mesh ring spacing from `growth.step_length`. Bud-model
  internodes vary in length, so ring spacing should come from the skeleton's
  own segment lengths.
- The viewer's debug overlay draws the attractor cloud. The bud backend has no
  attractors; the overlay would show buds by state (growing, dormant, dead).

**Out of scope:** roots, foliage, wood mechanics beyond what refinement already
does, and the twig-cluster geometry pass (still wanted, still separate).

## 3. The model

Time advances one growing season per step. The tree is a graph of internodes;
every node carries buds. Each step runs five passes over the whole tree.

### 3.1 Light

Rebuild the occlusion field from the tree's foliage-bearing tips and the
neighbour proxies, as now. Sample exposure `Q` in [0, 1] and the light
direction at every live bud. No change to `core/light.py`.

### 3.2 Resource: gather, then allocate (Borchert-Honda)

- **Gather, tips to root.** Each internode's `Q` is the sum of the light its
  buds and child branches collected.
- **Allocate, root to tips.** The root receives `v = alpha * Q_root`. At each
  fork the resource is split between the main axis and the lateral in
  proportion to the light each side gathered, weighted by apical control
  `lambda`: `lambda` for the main axis, `1 - lambda` for the lateral.
  `lambda > 0.5` favours leaders (excurrent, conifer-like); `lambda < 0.5`
  favours laterals (decurrent, a spreading oak crown). This is the same
  allocation `_vigor` already implements, used here as the driver, not as a
  growth-probability modifier.

### 3.3 Bud fate

A bud with resource `v` grows a shoot of `n = floor(v)` internodes, each of
length `shoot_length * v / n` (the paper's `l = v / n`, in metres). A bud with
`v < 1` stays dormant and may grow in a later season. Development is
proleptic: a bud formed this season cannot grow until the next. This one rule
is the source of most of what we have been patching:

- vigorous leaders make long internodes, weak outer shoots make short ones:
  long inner runs, clustered branching at the edge;
- no shoot grows without paying for it: no whips;
- most lateral buds never break: fork spacing comes from the budget, not from
  point spacing.

### 3.4 Shoot direction

Each internode of a new shoot points along a weighted sum of three vectors,
normalised:

- the default orientation: the bud's direction for the first internode (the
  supporting internode's direction for a terminal bud; rotated out by the
  branching angle and round by the phyllotactic angle for a lateral), and the
  previous internode's direction after that;
- the optimal growth direction from the light field, weight `xi`;
- a tropism vector (up or down), weight `eta`.

There is no steering toward scattered points, so limbs run as straight as the
two weights allow and change direction where a lateral takes over from a weak
leader: the oak's elbow. Every new node carries one lateral bud, placed by
phyllotaxis; the shoot's end carries the terminal bud.

### 3.5 Shedding

A branch is shed when the light it gathered, per unit of its own size, stays
below `shed_threshold`. Shaded lower branches run at a loss and go: this is
what should produce the clear bole, self-pruning inside the crown and the
raised crown of a forest tree, with no height in metres and no envelope
stretch. Shed limbs keep contributing to the pipe radius of the wood below, as
now.

### 3.6 Age

Age is the number of seasons simulated. A young tree is the first N seasons of
the old one by construction, which keeps the age scrub and the
young-is-a-prefix-of-old property. Old-age form should come from two things
already in the model, not from an authored curve:

- apical control `lambda` reduced over the tree's life, so leaders lose
  dominance and the form goes from excurrent to decurrent. This is the paper's
  own mechanism for mature form;
- self-shading, which limits the light, and so the resource, a large crown
  can gather.

Whether these are enough for a convincing 200-year oak is the main open
question (section 8). Nothing else is to be added for old age unless a
measured failure calls for it.

### 3.7 Checked against the paper (B0)

Corrected from the first draft:

- direction is weighted per internode, not once per shoot (3.4);
- one lateral bud per node, and prolepsis (3.3, 3.4);
- the light-driven variant has no occupancy test; buds compete through light
  alone (removed from 3.3);
- "hydraulic cost" and "bud lifetime" are not in the paper and are removed
  from the model and the parameter table.

Reference values from the paper: `alpha = 2`; `lambda` between 0.46 and 0.54
across its figure of forms, so the model is very sensitive near 0.5; pipe
exponent between 2 and 3; trees of 1,000 to 700,000 internodes over 68 to 106
steps; a light grid cell about one internode long.

Deliberate departures:

| Paper | treegen | Reason |
| --- | --- | --- |
| Shadow propagation: each bud casts a pyramid of shadow downward | The existing occlusion field with hemisphere ray marching | Already built and tested, handles neighbour proxies, and gives exposure and light direction, the two inputs the model needs |
| Exposure `Q = max(C - s + a, 0)` | Exposure in [0, 1] | Follows from the above; `alpha` is calibrated to it |
| Internodes near real size, up to 700,000 | Coarser internodes (about 0.3 m), tens of thousands | Downstream stages and interactive use; fine twigs stay a geometry pass |
| Priority model as an alternative allocator | Extended Borchert-Honda only | One allocator to calibrate first |

The paper also states the diagnosis behind this proposal: trees generated by
spatial competition alone "tend to be quite disorganized", because a branch
can attach anywhere at any orientation.

## 4. The envelope

The design doc names the envelope "the primary art control". In this model the
crown shape is emergent, so the envelope stops being required. Proposal:
`envelope.mode` with three values.

| Mode | Behaviour | Use |
| --- | --- | --- |
| `none` (default for the bud backend) | No envelope. Shape comes from species parameters and light | The simulation as intended |
| `guide` | Buds outside the envelope get reduced resource | Nudging a silhouette |
| `mask` | Buds outside the envelope stay dormant | Hard art direction, a hedge, a clipped street tree |

This is a real change to the product's control surface: less direct control of
silhouette, in exchange for trees whose shape is a consequence of where and how
long they grew. It needs a decision before B3.

## 5. Parameters

Target: nine species parameters with biological meaning, replacing the
`growth`, `architecture` and most of the `envelope` and `age_response` groups.

| Parameter | Meaning |
| --- | --- |
| `shoot_length` | Internode length per unit of resource (m) |
| `resource_per_light` (`alpha`) | Converts gathered light into growth resource |
| `apical_control` (`lambda`) | Share of resource to the main axis at a fork |
| `apical_control_old` | `lambda` at `max_age`; `apical_control` moves to it over the tree's life |
| `branching_angle` | Angle of a lateral bud to its parent internode |
| `phyllotaxis` | Rotation between successive lateral buds (137.5 degrees to start) |
| `light_weight` (`xi`) | Pull toward the optimal light direction (3.4) |
| `tropism` (`eta`) | Pull up (positive) or down (negative) (3.4) |
| `leaf_area` | Leaf area on each leaf-bearing node (m2); sets self-shading. Added in B1 |
| `shed_threshold` | Light per internode below which a branch is shed |

Kept as they are: `light.*`, `radii.*`, `refinement.*`, `geometry.*`,
`materials.*`, `meta.*`.

If the backend is adopted, these go: `attractor_count`, `influence_radius`,
`kill_radius`, `step_length`, `iterations_per_year`, `straightness`,
`trunk_bias`, `max_turn`, `centrifugal`, `bud_years`, `epicormic`,
`branch_angle_max`, `max_unbranched`, `bole_height`, `prune_share`,
`prune_age`, `prune_max_diameter`, `envelope.shade_response`, and the
`age_response` curves for height, apical dominance, shed threshold, crown
flatten and reiteration.

## 6. Integration

- `growth.model = "colonization" | "buds"` selects the backend. The pipeline
  dispatches on it; both return the same `GrowthResult`.
- `GrowthResult` gains nothing required. `attractors` is empty for the bud
  backend; bud positions and states travel in the same debug slot.
- `truncate` (fast age scrub) works unchanged: it only needs `birth` and
  `shed_year`.
- New file `treegen/core/buds.py`. `growth.py` is not edited, so the approved
  oak keeps reproducing exactly while the new backend is developed.
- Expected cost: one light build and one bud sample per season, plus two
  tree passes. 200 steps for a 200-year tree against 400 colonization
  iterations today, so similar or lower. To be measured, not assumed.

## 7. How it will be judged

Same batch as today: oak, seed 42, three ages x three scenes, measured by
`scripts/dod_metrics.py`. Targets are from the reference photo
(`reference/quercus_robur_winter.jpg`), the literature values recorded in
`docs/HANDOFF.md`, and the current oak where it is already right.

| Measure | Current oak (80 y, open) | Target | Must come from |
| --- | --- | --- | --- |
| First fork | 4.2 m, via `bole_height` | 2-5 m open, 6 m+ forest | Shedding, no height setting |
| Wood between forks, inner | 1.0 m | 2.5 m+ | Bud fate |
| Wood between forks, outer | longer than inner | shorter than inner | Bud fate |
| Whips | 0-5, via `max_unbranched` | 0 | Resource budget |
| Sinuosity, 3 m median / 8 m worst 10% (200 y) | 1.13 / 1.50 | about 1.05 / 1.2 | Direction set per shoot |
| Forest vs open height | +40%, via envelope stretch | forest taller | Light competition |
| Edge lean | 2-3.6 m, via envelope shear | positive | Phototropism and shedding |
| 200-year crown | acceptable only with patch rules off | rounded, not a flat shell | Section 3.6 |
| Open field 200 y run time | 20-30 s | no slower | - |

**Adopt** if it meets these with `envelope.mode = none` and no rule outside
section 3. **Stop and reassess** if, after calibration, it needs rules of the
kind we are trying to delete in order to pass.

## 8. Risks and open questions

- **Calibration is the work.** The design doc says of The Grove that "the
  realism lives in the tuning rather than the algorithm". Expect the oak to
  need real calibration; the difference is that every parameter means
  something.
- **Old age.** Whether declining apical control and self-shading give a
  convincing 200-year crown is unproven. It is the case the current model
  fails, so it is the first thing to test after a 80-year tree works (B2).
- **Resolution.** A real 200-year oak has far more internodes than we can
  simulate; internodes here are 0.1-0.5 m, standing in for several real ones.
  Fine twig clusters stay a geometry-stage pass.
- **Losing the envelope as the main control** (section 4).
- **Neighbours are proxies.** They compete through light and occupancy only,
  and do not respond to the tree. Same as today.
- **Light grid resolution.** The paper uses cells about one internode long;
  the current field is 64 cells along the longest axis. The bud backend sizes
  cells from `shoot_length` instead; cost to be measured.

## 9. Milestones

| | Deliverable | Check |
| --- | --- | --- |
| B0 | Section 3 checked against the paper; corrections recorded here | Review |
| B1 | `core/buds.py`: light, gather/allocate, bud fate, direction. One open-field oak to 80 y through the existing pipeline and viewer | Runs; metrics table printed beside the current oak |
| B2 | Shedding and age terms. Open field at 20 / 80 / 200 y | Age prefix property holds; 200-year crown assessed |
| B3 | Neighbours: dense forest and forest edge. Envelope modes | Full definition-of-done batch, section 7 table |
| B4 | Oak calibration against the reference photo and targets | Adopt / reassess decision |
| B5 | If adopted: switch the oak, delete the colonization rules listed in section 5, update the design doc and USD contract notes | Tests and CI green |

B1 and B2 are the cheap part and answer the main question. The decision in
section 4 is needed before B3.

## 10. B1 result (2026-10-13)

`treegen/core/buds.py`, selected by `growth.model = "buds"`; species file
`species/quercus_buds.toml`. Sections 3.1 to 3.4 only: no shedding, no change of
apical control with age, no envelope, open field.

Oak, seed 42, age 80, open field, against the approved colonization oak
(shade response, 3 m bole, whip rule, trunk thickness 0.8):

| | Approved oak | Bud model, B1 | Target |
| --- | --- | --- | --- |
| Height / crown width | 20.8 / 27.1 m | 25.6 / 26.8 m | - |
| First fork | 3.8 m (bole setting) | 0.4 m | 2-5 m, from shedding |
| DBH | 0.66 m | 0.90 m | - |
| Branches | 1,055 | 5,277 | - |
| Whips | 0 (whip rule) | 0 | 0 |
| Sinuosity over 3 m, median / worst 10% | 1.16 / 1.49 | 1.03 / 1.11 | about 1.05 |
| Sinuosity over 8 m, worst 10% | 1.75 | 1.19 | about 1.2 |
| Wood between forks, inner | 1.3 m | 0.3 m | 2.5 m+, from shedding |
| Run time | about 7 s | 16 s (13,104 nodes) | no slower |

What it shows:

- Straight limbs with elbows, and no whips, with no rule for either. Both
  straightness targets are met on the first run.
- The young tree is an exact prefix of the old one, and runs are deterministic.
- Every node's lateral bud grows a short twig, so limbs are feathered and the
  first fork is at the ground. Both are what shedding (B2) is for; B1 cannot
  say yet whether B2 delivers them.
- The model is as sensitive as the paper says. `resource_per_light` 1.1 stalls
  as a seedling (every bud below one unit, and nothing then changes), 1.3 gives
  13,000 nodes, 1.5 gives 84,000. `apical_control` 0.46 gives a 36 m wide dome,
  0.54 an 82 m pole.

Found on the way:

- The old model's `light.foliage_density` (2.0) made four seedling nodes shade
  each other to 0.1-0.5 exposure, because there one tip stood for a whole
  foliage cluster. The bud model takes leaf opacity from `buds.leaf_area`
  instead, in real units.
- Light cells are sized from `shoot_length` (1.5 internodes), capped at 128
  cells along the longest axis.
- Cost grows with every node, since each keeps a dormant bud that is sampled
  for light each season: 80 y at the paper's `alpha = 2` is 367,000 nodes and
  over 8 minutes. Shedding should cut this; if not, it is the first performance
  problem to solve.

## 11. B2 status (2026-10-13): mechanisms built, not passed

Built: shedding (a lateral branch whose gathered light per internode is below
`shed_threshold` goes, with its buds; its tips stay in the pipe memory of the
wood below) and `apical_control_old`. Tests cover both.

Open field, seed 42. Candidate: `shoot_length` 0.1, `resource_per_light` 4,
`leaf_area` 0.15, `shed_threshold` 0.15, `apical_control` 0.52 -> 0.45.

| Age | Live / total nodes | Height / width | First fork | DBH | Inner wood between forks | Time |
| --- | --- | --- | --- | --- | --- | --- |
| 20 | 2,127 / 3,874 | 7.7 / 4.5 m | 0.1 m | 0.32 m | 0.26 m | 2 s |
| 80 | 21,375 / 150,787 | 25.6 / 18.5 m | 0.2 m | 1.70 m | 0.44 m | 78 s |
| 200 | stopped at year 124: 400,000 total nodes | - | - | - | - | 129 s |

What the scans showed (age 40 or 80, open field):

- **Coarse internodes put the model on a knife-edge.** A bud needs one unit of
  resource to grow. With 0.3 m internodes a lit bud gets 1-2 units, so at
  `alpha` 1.3 any bud under 77% light is dormant; small changes flip between a
  stalled seedling, a sensible tree and 84,000 nodes. With 0.1 m internodes
  and `alpha` 3-4 the response is smooth, but there are three to ten times as
  many nodes.
- **Apical control has a very narrow usable range**, as in the paper (0.46 to
  0.54). 0.55 gives a 31 m tree at 40 y, 0.6 gives 94 m: allocation funnels
  the crown's resource to the leader and nothing limits one shoot's season.
- **The clear trunk does not appear in the open field.** With `lambda` 0.5 the
  seedling's first lateral buds are all lit and all grow; the tree is a bush
  from year 2 and the first fork stays at 0.1-0.4 m. Shedding does not lift
  it, because low branches on an open-grown tree are lit from the side. Raising
  young `lambda` gives a trunk but with the height problem above.
- **Bare inner limbs with tufted ends do appear** with no rule for them (the
  age-80 candidate). The stick metric still reads 0.3-0.4 m because the tufts
  dominate it.
- **The trunk is far too thick** (DBH 1.7 m at 80 y): with fine internodes
  there are many more tips, and the pipe memory keeps every twig ever shed.
  The radii stage needs recalibrating for this backend.
- **Cost is the blocker for 200 years.** Each season costs in proportion to
  every node ever made: shed nodes stay in the arrays, and every surviving
  node keeps a dormant bud that is sampled for light.

Not yet answered: whether this model gives a convincing old oak. It cannot be
tested until 200 years is affordable.

Next, in order, if the work continues:

1. Performance: take shed nodes out of the working arrays (keep them aside
   for the shed overlay and the age scrub); give deeply shaded dormant buds
   the "abort" fate the paper names, so they stop being sampled.
2. Recalibrate the radii stage for fine internodes.
3. Then return to the section 7 targets, starting with the clear trunk, and
   decide adopt / reassess.

## 12. B2, second round (2026-10-14): stop and reassess

Agreed scope: make 200 years affordable, recalibrate thickness, go after the
clear trunk; if a 200-year oak is not in reach after that, stop and reassess.

**Performance, done.** Light sampling was 58 of 60 s at 80 y. Sampling once per
occupied light cell, with cells no finer than 0.4 m (the paper: about one
internode; a resolution departure only), took 80 y from 60 s to 18 s. The node
cap now counts live nodes. 200 y runs in 140 s.

**The 200-year tree** (same candidate as section 11):

| Age | Live / total nodes | Height / width | First fork | Crown base | DBH | Time |
| --- | --- | --- | --- | --- | --- | --- |
| 20 | 3,827 / 7,628 | 7.9 / 5.6 m | 0.1 m | 0.9 m | 0.36 m | 0.3 s |
| 80 | 28,236 / 242,969 | 27.1 / 19.7 m | 0.8 m | 3.7 m | 2.02 m | 20 s |
| 200 | 40,539 / 1,409,573 | 56.9 / 27.6 m | 15.2 m | 18.2 m | 5.43 m | 140 s |

At 200 years the tree is a 57 m pole with a 15 m clear bole and its crown in a
shell at the top. Three causes, each measured:

- **Height has no limit in the model.** Allocation keeps feeding the leader and
  nothing in the paper's model stops a tree growing taller. In real trees the
  established explanation is hydraulic limitation (water transport gets harder
  with height; Ryan and Yoder 1997, Koch et al. 2004). That is outside the
  paper, and it was removed from this design at B0 for that reason.
- **Self-shading empties the old crown**, as in the colonization model: the
  inside and the bottom shed, the crown survives as a shell on top.
- **The pipe memory never forgets.** The paper keeps the pipes of shed
  branches, but with 1.4 million internodes grown and shed in 200 years that
  memory gives a 5.4 m trunk. Recalibrating the tip radius (4 mm instead of
  10 mm) only scales this.

**Branching texture, not reached.** Forks every 0.2-0.4 m at every scale, and no
clear trunk in the open field at 20-80 y. More realistic leaf area (leaf area
index was 12; a real oak is 4-6) does not change it. Acrotony (`lateral_buds`,
added as a species trait) cannot act at this resolution: a season's shoot is
only 1-4 internodes of 10 cm, while a real oak shoot has 5-15 nodes.

**Assessment.** The model does what the paper describes, and some of it is
genuinely better than colonization: straight limbs and no whips with no rule
for either, bare inner limbs with tufted ends at 80 y. But at a resolution this
pipeline can afford, it does not produce an oak, and old age fails for reasons
the paper does not cover (height, pipe memory) plus the same crown-emptying as
before. Reaching an oak would need, at least: a hydraulic height limit, a
bounded pipe memory, and finer internodes (several times the nodes and cost) so
that architectural traits such as acrotony can act. Each is defensible science;
together they are a research project with an uncertain outcome.

The bud backend stays in the repository, selectable and off by default, with
its tests. Nothing in the colonization oak depends on it.

## 13. Parked (2026-10-14)

Decision: stop here, as agreed for the time-boxed round, and return to the
colonization oak. The bud backend stays selectable and tested.

The user's read of the results, to start from when this resumes: the model is
fundamentally heading in the right direction, and the most visible problem is
thickness. The trunk is far too thick and that excess carries down through the
whole branch hierarchy, so every limb reads heavier than it should.

That matches section 12: the pipe memory keeps every shed internode, and over
200 years that is 1.4 million of them. Suggested first step on resuming, before
height or acrotony: bound that memory (a shed branch's contribution fading over
the years after it is shed, as its pipes stop carrying sap), measured against
DBH targets for an open-grown oak at 20, 80 and 200 years. Then the hydraulic
height limit, then finer internodes.

## 14. Resumed (2026-10-14): thickness and height done, branching blocked on light

Evaluated with `scripts/bud_eval.py` (open field, ages 20 / 80 / 200, targets for
open-grown oak in the script's docstring).

**Thickness: annual rings (Pressler's law).** Counting every tip ever grown as a
full pipe made a 2-year twig weigh as much as a century-old limb, and DBH ran 2-3x
too high, worsening with age. Now each node lays down a ring each season in
proportion to the tips it carries (`GrowthResult.ring_area`, used by the radii
stage when present). Fitted on saved trees: `pipe_exponent` 2.8 (the paper: 2 to
3) and `tip_radius` 4.5 mm (a 9 mm current-year shoot).

**Height: hydraulic limitation** (Ryan and Yoder 1997; Koch et al. 2004).
`buds.max_height`: a bud's light earns resource in proportion to
(1 - height / max_height). Applied to resource only; applying it to the light
used for shedding made high branches look starved and collapsed old crowns.
At 45 m:

| Age | DBH (target) | Height (target) | Crown width |
| --- | --- | --- | --- |
| 20 | 0.16 m (0.16) | 7.9 m (6-10) | 5.6 m |
| 80 | 0.69 m (0.64) | 19.7 m (18-26) | 22.7 m |
| 200 | 1.65 m (1.60) | 30.4 m (22-32) | 54.0 m (too wide) |

**Branching texture: not solved; the cause is now clear.**

- New metric `fork_gap_inner` / `fork_gap_outer`: wood between forks judged by
  thickness (smaller side >= 1/4 of the parent's radius; inner = wood >= 5 cm),
  so it reads the same at any model resolution. Approved colonization oak:
  2.1 m inner. Bud oak: 0.5-0.6 m.
- Stronger apical control: young trees far too tall (13-20 m at 20 y), forks
  unchanged.
- Acrotony with one bud per shoot: 0.5 -> 0.6 m.
- Shedding threshold: knife-edge between twiggy (0.15-0.25) and a pole of a few
  hundred nodes (0.3+).
- Diagnosis on the saved 80-year tree: small inner branches have *more* light per
  internode than big limbs (median 0.24 vs 0.18), because limbs carry more wood
  per leaf. The paper's criterion therefore kills limbs before twigs.
- Mean leaf light per branch (branch autonomy) does not separate them either
  (0.29 vs 0.32). Restricting judgement to thin branches
  (`buds.shed_max_diameter`, added, off) still collapses young trees, whose
  every branch is thin.
- Underlying: almost every branch sees light between about 0.2 and 0.35. With so
  little contrast, any threshold sheds almost nothing or almost everything.

The likely reason is treegen's main departure from the paper (section 3.7): the
smooth hemisphere ray-marched occlusion field on 0.4 m cells in place of the
paper's shadow propagation, in which each bud casts a pyramid of shadow on the
cells below it. The paper notes its shedding criterion is meant for that model.
Shadow propagation gives sharp local contrast (dark inside a crown, bright at its
skin), which is what shedding needs.

Leaf area index also varies with age (13.6 at 20 y, 4.3 at 80 y, 1.9 at 200 y;
real oaks about 4-6 throughout), so foliage per leaf-bearing node is not yet
consistent across sizes.

**Next:** implement the paper's shadow propagation as the bud model's light, as
specified in its section 4.1 (`q_max` 4-8 layers, shadow `a * b^-q`, exposure
`max(C - s + a, 0)`, cells about one internode), keep the occlusion field only
for neighbour proxies, then re-run the shedding and fork-gap measurements.

## 15. Shadow propagation (2026-10-14)

Implemented as the paper specifies (section 4.1): every bud adds `a * b**-q` of
shadow to the square pyramid of cells `q` layers below it, up to `q_max`;
exposure is `max(1 - s + a, 0)`; the best direction is down the shadow gradient.
Pyramids are summed per layer with integral images, so cost follows the grid.
Neighbour proxies still shade through the occlusion field, multiplied in.
`buds.light_model = "shadow"`; the occlusion field stays as `"field"`.

Contrast, as predicted: half the wood of a 30-year tree sits at exposure 0, the
outer tenth at about 0.5 (the occlusion field put nearly everything at 0.2-0.35).
It is also much faster than ray marching.

Hand scans still hit a knife-edge on `shed_threshold` (bushy at 0.25, a collapsed
pole at 0.3 for most settings): shedding removes buds, which lowers the resource,
which grows fewer shoots. So the parameters were searched instead:
`scripts/bud_calibrate.py`, 140 random samples over nine parameters, each grown at
20 and 80 years and scored on log errors against the targets. 82 of 140 grew a
viable tree. The best, now in `species/quercus_buds.toml`:

| | Target | Best sample |
| --- | --- | --- |
| Height at 20 / 80 y | 8 / 22 m | 6.8 / 23.9 m |
| Crown width at 80 y | 22 m | 18.1 m |
| First fork at 80 y | 3 m | 2.1 m |
| Fork gap on inner wood at 80 y | 2 m | 1.26 m |
| DBH at 20 / 80 y | 0.16 / 0.64 m | 0.09 / 0.86 m |

At 80 years it is the most oak-like tree the project has produced: clear trunk to
about 3 m, ascending limbs spreading into a broad crown, straight wood with
elbows, fine branching at the ends, with no rule written for any of it.

Open:

- **200 years.** The top samples pass 400,000 live nodes at 140-190 years: at
  0.1 m internodes an old oak's living wood is that many pieces. A representation
  problem, not a biological one. Candidate: compact old wood (merge chains of
  single-child internodes that no longer carry buds) while keeping the light
  gathered and the internode count the shedding rule needs.
- Young trunks too thin (0.09 m at 20 y against 0.16) and inner fork gaps short
  of 2 m in every top sample.
- `leaf_area` is not used by the shadow model; foliage is implicit in the buds.

## 16. Two hundred years (2026-10-15)

**Reaching it.** Shed wood outnumbered live wood many times over (2.5 million
to 0.3 million at 120 years) and was walked every season. It now moves to an
archive at the end of each season (every node has a permanent `uid`; the tree is
reassembled in creation order at the end). Only shed wood that lived at least
10 years is kept in the output (half of all shed wood lived two years or less;
its rings are already counted in the wood below): a 200-year tree went from
11.6 million output nodes and a 581 MB cache file to 1.2 million and 62 MB.
Merging old unbranched wood was measured first and rejected: only 10-13% of
live nodes qualify. 200 years now runs in 35-80 s; downstream stages take about
5 s. The live-node cap is 1.5 million.

**Calibrating all three ages.** `bud_calibrate.py` now scores 20, 80 and 200
years, and can sample near earlier results (`--around`). 140 samples, half near
the best six of section 15: 94 grew a viable tree. Best combined error 2.48
(0.88 when only 20 and 80 were scored).

Systematic in every top sample, so limits of the model as it stands rather than
of the parameters:

- inner fork gap at 200 years 0.3-0.6 m (target 2 m);
- DBH at 20 years 0.08-0.11 m (target 0.16).

Height, crown width and DBH at 200 years are reachable together (rank 3: 31.9 m
tall, 31.8 m wide, 1.9 m DBH, a clean 5.4 m bole and a broad dome). No sample is
right at every age: rank 3 is forest-like and narrow at 80 years; rank 0 is airy
and photo-like at 80 but leans heavily at 200. `species/quercus_buds.toml` still
holds the section 15 parameters.

**Adopted:** rank 3, chosen by the user by eye at both 80 and 200 years, is now
`species/quercus_buds.toml`.

## 17. Are the shadows too short? (2026-10-15)

With the paper's fade (`b` = 2) a bud's shadow is down to 1/256 eight layers
(about 2.7 m) below it, so a large crown barely shades its own lower half. That
was a candidate for the forest-like 80-year form.

- Longer shadows with everything else fixed (same total shadow per bud, reach
  4.0 / 5.4 / 6.7 m): worse. At 4 m a candelabra of bare wavy stems with tufts at
  80 years; at 5.4-6.7 m dense and over-thick (DBH 2.9-3.6 m at 200 years).
  The 4 m tree scored better than rank 3 on inner fork gap only because its stems
  were bare: a single measure is not a substitute for looking.
- Search with the fade free (1.2-2.5) around rank 3, 100 samples, 75 viable:
  the 15 best all chose 1.6-2.25, clustered at 2.0, reaching 1.4-3.1 m. Long
  shadows were among the runaways (over a million live nodes).

Conclusion: the paper's fade stands; shadow reach is not what makes the 80-year
crown narrow. Rank 3 is kept (the new runner-up, `b` = 1.79, is a close cousin;
the new best scores lower only with a 3.2 m trunk at 200 years).

`bud_calibrate.py` now scores a failed sample instead of stopping, and saves
results every 20 samples.

## 18. Tropism, forest scenes (2026-10-15)

**Tropism.** The user noticed rank 3 looks pulled up rather than growing up and
sagging. Two upward pulls (tropism +0.1, never searched, and light-seeking, which
in the open is mostly up) and no downward one during growth; gravity only as a
refinement droop. Tropism 0 with droop 1.0 gave a far more open-grown 80-year
oak but 8x the live wood: in the shadow model shade falls straight down, so
spreading limbs shade each other less and every gain in spread is a gain in
light. Searched with tropism (-0.15 to 0.15) and droop (0.3 to 1.2) free, 100
samples: no clear optimum (the 15 best span -0.06 to +0.10, scores 2.1-2.5), but
a consistent trade-off. Low tropism gives the best 80-year oaks yet (rank 1:
clean trunk to about 4 m, broad arching limbs, 25 m crown; rank 5: a rounded
dome), and the same trees overgrow by 200 years (crowns 43-53 m, DBH 2.7-3.8 m).
Cause: the hydraulic limit (section 14) counts height only, so long horizontal
limbs are never limited. Next: apply it to path length from the root, which is
what the hydraulic hypothesis is about (height is its usual case).

**Forest scenes (B3), rank 3, envelope off, 80 years.** Forest edge: crown leans
2.3 m into the clearing (-0.75 m in the open), with no rule for it. Dense forest:
cleaner stem, smaller crown, less wood, but no taller than in the open (23.5 vs
23.7 m) and wider than the open tree at 200 years. Cause in the scene, not the
model: the neighbour proxies top out near 16 m when this oak is 80, so it grows
above the stand. A same-age stand should keep pace with the tree.

**Envelope (agreed).** Modes none / guide / mask; the envelope stays in the
species file's `[envelope]` section as the species' typical open-grown silhouette,
read by the bud model only in guide or mask mode; per-instance overrides belong
in the scene. Oak values to be checked against the bud oak's own shape first
(open-grown proportions: spread ratio about 1.0-1.2, crown base at a quarter to a
third of height, a broad dome).

## 19. Path length, droop, upkeep (2026-10-16)

**Added.** Hydraulics by path length from the root (`max_path`, scaling the
whole tree's budget by the light-weighted mean of 1 - path/max_path; scaling
each bud instead moved growth to the base of the tree). Growth-time droop
(`wood_set`: a share of each season's elastic sag under the real wood load, set
into the wood). Reaction wood (`reaction_wood`: each segment bends back toward
the direction it grew in, in proportion to its new ring). Maintenance
respiration (`respiration`: upkeep per metre of sapwood from each live tip to
the root, taken from the root's resource). With droop in growth, the refinement
droop is set to 0 for the bud oak.

**Result.** Path length alone stopped the overgrowth at 200 years but lost the
spreading 80-year oak; droop without reaction wood collapsed old crowns;
respiration and reaction wood together give back both. A search weighted toward
the 80-year spread (`--weights spread80`: crown width 25 m at 80 years counted
four times, first fork twice; 100 samples near the best earlier results) found:

| rank | 80 y DBH / height / width / fork | 200 y DBH / height / width | live nodes 200 y |
|---|---|---|---|
| 0 | 0.85 / 22.3 / 25.3 / 1.9 | 2.03 / 24.4 / 34.8 | 105 k |
| 1 | 0.98 / 24.8 / 22.1 / 1.9 | 2.81 / 29.0 / 35.7 | 298 k |
| 2 | 0.54 / 21.8 / 17.4 / 2.5 | 1.65 / 27.2 / 28.5 | 73 k |

Rank 0 at 80 years is close to the reference tree (section 18, rank 1) and
stays in bounds at 200. The good region: respiration about 0.008-0.017,
reaction wood 0.4-0.8, wood_set 0.14-0.26, tropism slightly negative (-0.05 to
-0.06). Open: the first fork sits low (1.9 m against 3 m), and old crowns are
dense in the interior.

**Rank 0 adopted** into `species/quercus_buds.toml` (refinement droop 0: limbs
droop during growth). Its weak points against the reference 80-year tree: a low
first fork (a limb at 1.9 m, a co-dominant stem at 3.1 m) and a dense old crown.

- Stronger young apical control (0.58, 0.62) does not raise the fork; it feeds
  the leader and the tree runs away (36-44 m at 80 years).
- A carbon balance per branch (shed when its own resource cannot pay its
  sapwood upkeep) never acts: with the calibrated respiration even thick shaded
  limbs earn 8-15 times their upkeep, so it would need a factor of about 8,
  which is a tuning knob, not a rule. Dropped.
- **Bud viability (`bud_life`)**: a lateral bud that has not broken within a
  few years goes latent and is dropped. Without it every 10 cm of old limb
  keeps a bud that can grow into a branch whenever the crown opens. At 4 years
  the 200-year crown opens into a few massive limbs (live nodes 105 k -> 22 k);
  at 8 years the 80-year tree is closest to the reference. `fork_gap_inner`
  barely moves (0.2-0.3 m), so it does not read this change; judged by eye.

**Limb angle** (`limb_angle` metric: main limbs' lean from vertical over the
first half of their length, weighted by cross-section). Reference tree 49 deg
at 80 years; bud lifetime 4 alone 28-33 deg (a vase). Scored in the `oak`
weighting (50 deg at 80, 60 at 200). Low reaction wood (0.1-0.3) is what lets
old limbs spread. Best trees then kept a thin bare leader above the old crown,
because the main stem could never be shed; it is now judged like a branch
above the point where it carries less than half the tree's tips, and dies back
as an old oak's does. After that (calib11, 100 samples): rank 1 meets the
200-year crown (32 m, 61 deg) with a 3 m fork; rank 2 is the most open
spidering old frame (31 m, 66 deg) but only 19 m tall.

## 20. Stiff limbs (2026-10-16)

Rank 2 of calib11 adopted. Its limbs read as stiff: they stick out straight
rather than sag. Findings:

- **Upward shoots stall the tree.** Holding tropism at 0 or above (calib12, 100
  samples) made every target worse; with tropism 0.3-0.6 trees stall at a few
  hundred nodes. The paper's shadow falls straight down, so shoots stacked
  vertically shade each other and are shed. Every search drifting to negative
  tropism is this: the light model punishes upward growth. This is the likely
  root cause of the stiff, held-out look.
- **Set-point angles (`lateral_angle`, gravitropic set point; Digby and Firn
  1995).** Side shoots pulled toward an angle from vertical, the stem straight
  up. Arches do appear, but the dominant upright leader makes a layered,
  conifer-like tree. Oak follows Rauh's architectural model (Halle, Oldeman and
  Tomlinson 1978): its branches are orthotropic, like the trunk, and spread by
  insertion angle and weight. Kept as an option for plagiotropic species, off
  for oak.
- **Reaction wood was per segment, droop per metre.** With 10 cm internodes it
  outweighed the sag it answers about tenfold. Now per metre; the oak's value
  is rescaled (0.0809 -> 0.809) so the reference tree is nearly unchanged.
  Weaker reaction with more droop lets limbs sag and sweep.
- `limb_bend` (chord over the first half against the limb's first metre) does
  not read the look: the reference tree scores -6 deg (limbs leave flat, then
  rise), stiff trees 0-10 deg.

Next: shadows from the sky rather than straight down, so that upward growth is
not self-defeating and spread can come from light rather than from a negative
tropism.

## 21. Shadows from the sky (2026-11-27)

`buds.shadow_sky = "overcast"` (default `"zenith"`, the paper). Each of 13 sky
directions casts its own shadow pyramid, sheared away from that part of the sky:
q layers down a ray at elevation e travels t = q / sin(e) cells, so the pyramid
is centred t times the ray's horizontal step off the bud, with half-width t,
fading as b**-t and ending at t = q_max. The directions are the zenith (for the
cap above 60 deg) and two rings of six, at 45 deg (30-60) and 15 deg (0-30),
weighted by the CIE standard overcast sky, radiance (1 + 2 sin e) / 3, times
cos(zenith angle) times solid angle, i.e. what each patch delivers to a level
leaf. The zenith then carries 31% of the light, the 45 deg ring 51%, the 15 deg
ring 18%. The box sums are shared by every direction, so the cost is one set of
box sums plus a shifted add per direction and layer.

Speed: box sums are now slices of an integral image padded with its edge values
instead of fancy indexing. The zenith sky gives bit-identical trees and the
80-year oak runs in 5.5 s instead of 9.9 s; the overcast sky takes 8.7 s.

Results, reference oak (calib11 rank 2), seed 42:

- Same parameters, overcast: at 80 years a rounded open-grown crown with
  ascending limbs, 21.5 m tall and 21 m wide, the closest yet to
  `quercus_robur_winter.jpg`. At 200 years too dense and heavy (DBH 2.15 m,
  88 k live nodes against 55 k).
- **Tropism 0, as the handoff hoped:** with vertical shadows the tree dies back
  to a stump by 200 years even with upkeep off; with the overcast sky and upkeep
  off it grows 23.8 m tall, 32 m wide, DBH 1.71 m at 200 years (all on target),
  but one-sided, limbs at 39 deg, and forked at 0.3 m.
- **The upright tree's resource balance is a knife edge.** With the overcast
  sky at tropism 0 and the reference parameters, it collapses; turning off any
  one of respiration, `max_path`, `bud_life` or droop alone rescues it. The
  reference parameters were found for a tree grown with negative tropism, so
  they sit next to a cliff for an upright one. This is what recalibration is for.
- **Tropism 0.2 and above still stalls with either sky**, with upkeep off too
  (0.4 stops at 3 live nodes). Not light competition between shoots stacked in
  a column; not yet understood.

**Recalibration (calib13, 140 samples, `--weights oak`, overcast sky fixed,
tropism 0-0.15, 40% sampled near calib11 rank 2).** 60 grew a tree. 6 of the
best 8 chose tropism 0, the floor of the range: the search still pushes toward a
downward pull, but now finds real trees at 0. By eye (`out/sky/calib13.png`):

| Rank | 80 y | 200 y |
| --- | --- | --- |
| 0 (best score) | upright vase, 21 m, limbs 50 deg | collapses into a flat 14 m table, 36 m wide, limbs 72 deg |
| 1 | narrow, dense | overgrown brush, a million live nodes, DBH 3.8 m |
| 2 | ascending, 17 m wide | broad bushy dome, 25 m |
| 3 | tall and narrow, 5.5 m clear trunk | the most tree-like old oak: clear trunk, broad dome, 27 m tall and wide |
| 5 | lanky | a bare leader over a low bush |

None has the reference's few massive spidering limbs at 200 years, and none
beats the favourite at 80. Rank 0 shows the score and the eye disagreeing: it
meets width and limb angle at 200 years by flattening.

**What still pulled shoots sideways (same day).** An upright sapling (tropism
0.4) lost 60% of its nodes to shedding at year 7, and at year 4, with 25
nodes, its buds already averaged half light. Cause: the paper's 45 deg
penumbra is its stand-in for light from the whole sky, and the first overcast
version gave each of its 13 directions that same cone, counting the sky's spread
twice. Every shoot sat under a wide penumbra of its own buds, a vertical shoot
(3-4 buds per 0.35 m cell, stacked) most of all. Each direction now spreads only
as wide as a cone with its own patch's solid angle (30 deg cap, 20 and 24 deg
rings); the zenith sky keeps the paper's cone.

Live nodes at 40 years, reference parameters, six seeds:

| Tropism | Vertical shadows | Overcast, patch-wide cones |
| --- | --- | --- |
| 0 | 370-1,400 (barely growing) | 54,000-66,000 |
| 0.2 | collapsed on 4 of 6 | 5,700-10,000, none collapsed |
| 0.3 | collapsed on 5 of 6 | collapsed on 2 of 6 |

Upright oaks grow now. With the reference parameters every tree is far too
dense and forks near the ground: the narrow cones cast much less shade than
those parameters were calibrated for (`out/sky/cones.png`). Tropism 0.3 is
still a knife edge.

Tried and dropped: casting shade from foliage only (last season's shoots and
axis ends, as the occlusion field does) instead of from every bud, dormant
lateral buds included. No reliable gain, and worse at tropism 0.3.

Next: recalibration (calib14) for the corrected sky, with tropism up to 0.3 and
`shadow_a` up to 0.3.

**calib14** (140 samples, overcast sky with patch-wide cones, tropism 0-0.3,
`shadow_a` 0.02-0.3, 30% near calib13's best five). Only 12 grew a viable
tree; most ran away into overgrowth, so the viable band is now narrow. By eye
(`out/sky/calib14.png`):

- **Rank 0, tropism 0** (no downward pull): at 80 years an open oak with a clear
  trunk to about 2 m and spreading limbs, close to the winter photo; at 200 years
  heavy limbs radiating from a short trunk, the nearest yet to
  `200_year_oak.jpg`. Weak points: short (17.8 m at both 80 and 200 years, so
  height stops after 80) and a 1.7 m first fork.
- Ranks 1 and 2 (tropism 0.30 and 0.18) are reasonable at 80 years but dense
  domes at 200 (450 k and 725 k live nodes): upright trees grow now, but shed too
  little when old.
- Rank 4 overgrows.

The best tree no longer needs a negative tropism. Not yet adopted.

**Adopted (2026-11-27):** calib14 rank 0, chosen by the user by eye ("gorgeous" at
80 years; the 200-year structure good but a little too dense in fine branches,
as if gravity should act on it more). A season in which no bud broke used to skip
the season's droop and shed-wood archiving; fixed (it never happened to the new
oak, whose numbers are unchanged).

**Height stops after 80 years.** Turning off any one of the height limit, the
path limit, upkeep, or apical control's decline with age lets it grow on (to
20-35 m at 200 years), and each also overgrows the tree (260-380 k live nodes
against 64 k). No single mechanism is wrong; the budget as a whole is tight.
The height limit is the most direct: `max_height` 45 m leaves light at 18 m worth
60%.

**One change at a time** (`out/h/variants.png`): a stricter shedding threshold
(0.30) is the only change that thins the old crown (41 k live nodes) and keeps
height (18.9 m). Shorter bud life makes it denser. More `wood_set` does not
make limbs sag gracefully; old limbs collapse onto the ground (limb angle
94-104 deg at 0.4-0.6).

**Droop was re-bending the whole load every season.** `_sag` bent each segment by
the elastic bend of its total load, again every year, so a constant load kept
bending a limb for 200 years; reaction wood had been hiding it. Real wood lays
each year's ring on the bent limb and locks the shape in (Fournier et al. 1991),
so only the moment added since last season bends it further.
`buds.droop_load = "added"` does that (default `"total"`). `wood_set` is then
physical: 1 is elastic, and 2-3 covers creep in wet wood (timber codes take a
creep factor of about 2 for wet service).

Results (`out/h/droop.png`): `added` with `wood_set` 2 opens the old crown
(53 k live nodes), with heavy limbs arching out and turning up at the ends, the
nearest yet to `200_year_oak.jpg`'s structure, and nothing collapses; 19.7 m at
200 years, a little narrower at 80. Without reaction wood the old crown becomes a
dense mass. Adding stricter shedding with no reaction wood gives long low sweeping
limbs (valley-oak sprawl), still dense. Single seed so far.

**Every calibration so far scored one tree (seed 42).** On six seeds
(`out/seeds/ref.png`) the adopted oak is good at 80 years on all of them, but
seed 42 is its least dense old tree: the others carry 96-137 k live nodes at 200
years against 64 k, and three of six fork at 0.4 m. With droop from the added
load (`wood_set` 2, `out/seeds/added2.png`) four of the six old trees are open,
with distinct heavy limbs (53-67 k); seeds 1 and 2 stay dense and fork at
0.3 m. So the droop correction holds across seeds; it looked marginal only
because seed 42 is the reference's best tree. The common failure left is a first
fork near the ground.

`bud_eval.py --seed` grows another tree; `bud_calibrate.py --seeds 42,1,3` scores
each sample as the mean over several trees and fails it if any one fails, and
with `--fix buds.droop_load=added` searches `wood_set` over 0.5-3. calib15 runs
that: three seeds, overcast sky, droop from the added load, half the samples near
the adopted oak and its `wood_set` 2 variant.

**calib15** (100 samples, seeds 42, 1 and 3, overcast sky, droop from the added
load). 21 grew viable trees on all three seeds. Mean error over the three seeds:
adopted oak 5.42, the same with added-load droop at `wood_set` 2 5.53. By eye on
the three seeds (`out/seeds/calib15.png`):

- Ranks 0 and 1 (errors 2.6 and 3.0) chose the weakest droop allowed (`wood_set`
  0.5) and grow dense domes at 200 years (130-170 k live nodes), denser than the
  adopted oak.
- Rank 4 (error 5.87; `wood_set` 1.95, `reaction_wood` 1.52, `max_path` 56,
  otherwise a near neighbour of the adopted oak) is open on all three seeds at
  200 years (56-84 k live nodes), with heavy limbs arching out and up: the most
  consistent old frame so far. At 80 years much like the adopted oak. Weak points:
  first fork 0.4-0.9 m, 18-19 m tall at 200.

The score and the eye disagree on density: no target measures how open the old
crown is, so the search is free to fill it. A measure of openness (live nodes or
fine-branch count per unit of crown volume, or the share of the silhouette that
is sky) would let calibration see what is judged by eye.

## 22. Crown openness, measured from the winter photo (2026-11-28)

`metrics.crown_openness`: the share of the crown's side silhouette that is sky.
The skeleton is drawn side on (two views, averaged) at 440 px for its height, the
reference photo's resolution; a branch thinner than a pixel adds coverage in
proportion to its width, as a fine twig reads grey; thicker wood fills the
pixels it crosses. Each pixel row over the top 85% of the crown (down toward the
first fork) spans from its outermost branch to the other, and openness is the
uncovered share of those spans.

The same measure on `quercus_robur_winter.jpg` (coverage = darkness against the
row's sky, rows 15-291, clear of the background): **0.70**, and 0.69-0.72 for
any threshold on faint pixels. The 200-year photo is taken from below and cannot
be measured this way.

It agrees with the eye at 200 years: adopted oak 0.20-0.25 on six seeds; calib15
rank 0's dense domes 0.21-0.24; added-load droop 0.29-0.35 on the four open
seeds and 0.23-0.25 on the two dense ones; calib15 rank 4 0.30-0.32. At 80 years
everything is 0.28-0.40.

So every simulated crown is two to three times as filled as the measured oak.
Not twigs: removing or halving all wood under 1 cm leaves the adopted oak's 0.38
unchanged, and wood over 2 cm alone gives 0.39. Halving all wood gives 0.59.
The limbs and mid-size branches are too thick and too many. Their thickness
comes from the pipe model (exponent 2.8, shoot tip 4.5 mm radius), fitted to DBH
alone.

calib16 scores openness against 0.70 at 80 and 200 years (weight 3 in the `oak`
preset) and searches `radii.pipe_exponent` 2.0-3.0 (measured range; 2 is da
Vinci's rule) and `radii.tip_radius` 2.5-4.5 mm (a current-year oak shoot is
5-9 mm across); DBH stays a target, so they trade trunk against branch
thickness. Three seeds, overcast sky, droop from the added load.

**calib16** (120 samples, seeds 42, 1 and 3, openness scored). 21 viable. By eye
on the three seeds (`out/seeds/calib16.png`):

- Rank 0 (`shed_threshold` 0.28, weak droop, reaction wood 0.96): the most open
  old frames yet on all three seeds (0.34-0.45 at 200 years, about 25 k live
  nodes), a few heavy limbs, closer to `200_year_oak.jpg`'s character. But
  narrow (14-17 m at 80 years, 20-22 m at 200) and short (17-18 m), and on seed 1
  the old crown is thin.
- Rank 1 reaches 0.53-0.55 at 80 years by sprawling: crowns 33-55 m wide with limbs
  on the ground.
- Rank 3 is in between: open at 80 (0.41-0.48), 0.29-0.33 at 200.

The search never thinned the wood: pipe exponent stayed 2.7-2.9 and shoot tips
4.2-4.5 mm, the thick end. Under one pipe model a thinner branch means a thinner
trunk, and DBH is a target, so the only way it found to open the crown was fewer
branches, which also makes the tree smaller and narrower. Matching the photo's
openness with the right trunk and crown width needs branches thinner relative to
the trunk than the pipe model gives; that is the next thing to understand.

**Straight 45 deg rods (spotted by the user).** On the adopted oak 4-7 limbs per
tree at 80 years are over 6 m long and straighter than 0.97 (chord over arc), all
34-41 deg from vertical: the branching angle (39 deg). With `light_weight` and
`tropism` both 0 a side shoot keeps the direction it left at, and reaction wood
pulls any sag back to that direction, so it grows as a rod. Every calibration had
driven `light_weight` (the paper's steer toward light) to about 0, and no target
sees straightness. `light_weight` 0.25 removes them (0-1 per tree) but with the
adopted parameters the trees grow smaller (15-18 m), and 0.5 killed one seed
(`out/rods/light.png`).

**Wood thickness: Pressler's law.** The bud model's wood was
`tip_radius * tip_years ** (1 / pipe_exponent)`, one exponent from shoot to trunk,
fitted to DBH at 20, 80 and 200 years. Pressler's law makes each year's ring area
follow the foliage above: area = shoot cross-section + k x tip-years. The adopted
oak's trunk implies k = 1.69 mm^2 at 80 years and 1.08 at 200, nearly constant, but
18 at 20 years: the young tree has few tips (1,100 tip-years), so counting tips
under-reads a young tree's foliage. The exponent of 2.8 hides that by fitting all
three ages, and makes a branch that carried 100 tips for 20 years about 14 cm across
where Pressler gives about 7.

`radii.ring_area` (m^2 per tip-year, 0 = pipe model) implements it, in the final
radii, the droop and the shed limit. With 1.4 mm^2 and a 3 mm shoot
(`out/seeds/pressler.png`): openness at 80 years 0.60-0.62 on three seeds (the
photo 0.70; before 0.33-0.38), and fine outer twigs like the winter photo; but
limbs droop to 85-95 deg, crowns sprawl to 47 m, and DBH is 1.0 m at 80 and 3 m at
200. Thinner limbs bend more under droop calibrated for thick ones, and the
sprawling crown gathers more light.

calib17 searches with it (`--wood pressler`: ring area 0.5-2.5 mm^2 instead of the
pipe exponent, `wood_set` from 0.2), light steering included, three seeds.

**calib17 result** (120 samples, three seeds; 39 grew a tree). Rank 0 (error 3.85;
ring area 1.40 mm^2, shoot 3.1 mm, `wood_set` 0.49, `reaction_wood` 0.36,
branching 34 deg, `light_weight` 0 again) is the first candidate that looks alike
on all three seeds (`out/seeds/calib17_r0.png`): openness 0.59-0.63 at 80 years and
0.50-0.57 at 200, width 22-24 m at 80. But:

- DBH is 1.0-1.1 m at 80 years (target 0.64) and 1.8-2.4 m at 200. With a fixed
  ring area per tip-year the trunk tracks total tips, and the score traded DBH for
  openness.
- Height stalls: about 21 m at 80 years and 17 m at 200 (target 27). The 200-year
  limbs sag and the crown sinks rather than rising.
- Rods remain: 4-8 per tree at 80 years, because `light_weight` is again 0.

Forcing `light_weight` on rank 0 (`out/seeds/calib17_light.png`): at 0.3 the rods
are gone (0-1 per tree) but the leader goes too (first fork 0-1.4 m on some seeds),
the crowns are low and bushy at 17 m, and DBH reaches 2.6-2.8 m at 200 years.
Ranks 1 and 2, which kept some light steering (0.18, 0.23), have the same problem
with 3.3 m trunks at 200 years. So the steer toward light, as implemented, works
against the leader. That is why every calibration turns it off, and the rods are a
side effect of turning it off. Next: look at what the light direction does to the
leader and to the side shoots, rather than adding a straightness target.

## 23. One parameter at a time around the adopted oak (2026-11-28)

Why calibration keeps going in circles. Each of 17 parameters was set low and high
from `species/quercus_buds.toml` (calib14 rank 0), everything else fixed, each grown
on seeds 42, 1 and 3 at 80 and 200 years (210 trees; `out/oat/oat.jsonl`, renders
for seed 42 in `out/oat/`). Baseline means: height 18.6 m at 80 and 18.4 at 200,
DBH 0.71 / 1.47 m, openness 0.35 / 0.22, 5 rods at 80 years.

**One axis does most of the work.** Over the 27 variants that grew on every seed,
measured as changes in seed standard deviations, one component carries 65% of the
variance: bigger, thicker, wider, denser, more rods and less open, all together.
Every light and budget parameter (`shadow_a`, `shadow_b`, `shadow_cell`,
`shed_threshold`, `resource_per_light`, `respiration`, `max_path`, `bud_life`) moves
the tree along it. The reference (tall, wide, open, fine twigs) sits off this axis,
so a search over those knobs can only trade openness against size. That is the
circle: openness bought with thicker trunks (calib17), size bought with density
(calib14).

**It is a knife edge.** A 30% change in `shadow_a`, or `shadow_b` 1.76 -> 2.1, or
`shadow_cell` 0.33 -> 0.25, takes the tree from a solid mass (400,000 more live
tips) to a few bare sticks (`out/oat/sheet_vigor.png`). `apical_control` 0.53 ->
0.62 gives a 39 m pole at 80 years that collapses to 150 nodes by 200;
`resource_per_light` +15% or `shed_threshold` +30% kill one seed. Hence two thirds
of calibration samples dying.

**The shadow grid's cell size behaves like biology.** A bud adds `a` of shadow to
its cell whatever the cell's size, and the pyramid reaches `shadow_depth` cells,
so shading per cubic metre and its reach both scale with the cell. A finer grid
spreads the same buds over more cells, each shades less, and the tree explodes. The
paper ties the cell to the internode length; here the cell (0.33 m) is a free
parameter the calibrations tuned. In effect `a`, `b`, depth and cell together set one
quantity, how many buds fill a cubic metre of crown, and that one quantity sets
the vigor axis.

**Off-axis parameters** (they change shape rather than size, `out/oat/sheet_offaxis.png`):
- `apical_control_old` 0.48 -> 0.40: height at 200 years +10 m (28.8, the target is
  27), openness +0.09, no rods, but 4 m shorter at 80 and lopsided. The height
  stall after 80 years is apical control, not the budget.
- `tropism` 0 -> 0.05: rods 5 -> 1 at 80 years, limb angle -15 deg, openness +0.05,
  thinner trunk; 0.15 kills two seeds.
- `light_weight` 0.1: rods 5 -> 2, limbs 9-11 deg more upright, height -1.4 m at
  80. On its own, light steering does not kill the leader. That happened only with
  calib17's Pressler wood.
- `wood_set` and `reaction_wood` move the old limb angle (+-10 to 38 deg) and little
  else.

**The light direction** (40-year adopted oak): straight up at the leader tip,
32 deg off vertical within 1 m of it, 43 deg in the upper crown, and pointing inward
(toward the hollow centre) for inner buds in the middle third.

Conclusions: (1) express shadow strength per cubic metre and tie the cell to the
shoot scale, so the light settings stop being a resolution artefact and stop pulling
openness, size and density together; (2) calibrate the off-axis parameters
(`apical_control_old`, `tropism`, `light_weight`, `wood_set`, `reaction_wood`)
from the adopted oak with the light settings fixed, rather than all 17 at once.

**Shadow scale (the fix).** `buds.shadow_scale` (m) is the size `shadow_a`,
`shadow_b` and `shadow_depth` are measured in. A bud's shadow fades as `b` per scale
travelled and reaches `shadow_depth` scales. Every penumbra box is one scale wider
than its cone (the footprint of a bud's foliage), and the light gradient is read one
scale either side. In cells, with r = scale / cell: decay `b ** (-t / r)`, reach
`q_max * r`, half-width `t * spread + (r - 1) / 2`, own footprint of half-width
`(r - 1) / 2`. At r = 1 every term is the old one, so `shadow_scale = 0`, or equal
to the cell, is the paper, bit for bit; the adopted oak is unchanged with
`shadow_scale = 0.3291`. A cell coarser than the scale cannot draw the footprint;
keep cell <= scale.

Checks:
- A synthetic 4,000-bud crown: halving the cell without a scale raises mean exposure
  from 0.17 to 0.85 (zenith sky). With the scale, cells of 0.15 and 0.1 m stay within
  0.02-0.04 of it on either sky (`test_shadow_scale_makes_the_cell_only_a_resolution`).
- The adopted oak on seeds 42, 1 and 3 (`out/seeds/shadow_scale.png`): before the fix
  a 0.25 m cell added 400,000 live tips. With the scale, 0.25 m gives 47-54k live tips
  at 80 years (0.33 m: 25-52k), width 20 m (16-17), openness 0.29-0.30 (0.33-0.38).
  0.20 m is about the same at five times the time. Some drift is left, finer grids a
  little denser, but the cell no longer acts like a growth setting.
- `bud_calibrate.py` no longer searches `shadow_cell`, so the light settings are a, b
  and depth in a fixed unit.

## 24. Calibrating shape only (calib18, 2026-11-28)

The second conclusion of section 23, run: 120 samples (60% near the adopted oak,
spread 0.15) over the seven shape settings only, `apical_control` 0.46-0.57,
`apical_control_old` 0.36-0.52, `tropism` 0-0.12, `light_weight` 0-0.3, `wood_set`
0.08-0.45, `reaction_wood` 0.2-2.0, `branching_angle` 30-50. The light (a, b, depth,
scale, cell) and the budget stay at the adopted oak's. Each sample is the mean over
seeds 42, 1 and 3, weights `oak`. `out/buds/calib18.json`, 2 h 45 on 16 workers.

- 82 of 120 grew a tree. Even with the light fixed, a third stall or run away, all
  near the edges of `apical_control`.
- Error: best 6.39, then 6.90, 6.92. The adopted oak scores about 10.3 on the same
  terms (20-year terms left out).
- The search left `tropism` and `light_weight` at or near 0 in every top rank: it was
  free to turn them up and did not. The score does not count rods, and they do not
  cost it anything.

Ranks 0-2 on seeds 42, 1 and 3 at 80 and 200 years (`out/seeds/calib18_r{0,1,2}.png`)
and rods at 80 years (`out/seeds/calib18_rods.png`):

| | ac / ac_old | wood_set | rw | angle | h80 | h200 | open 80/200 | rods 80 (42/1/3) |
|---|---|---|---|---|---|---|---|---|
| adopted oak | 0.531 / 0.481 | 0.215 | 0.65 | 39.0 | 18.6 | 18.4 | 0.35 / 0.22 | 4 / 7 / 4 |
| rank 0 | 0.567 / 0.484 | 0.237 | 1.01 | 35.6 | 26.1 | 25.6 | 0.45 / 0.44 | -- |
| rank 1 | 0.532 / 0.513 | 0.136 | 0.73 | 36.4 | 21.6 | 24.0 | 0.40 / 0.34 | 21 / 7 / 26 |
| rank 2 | 0.541 / 0.490 | 0.114 | 0.92 | 37.1 | 21.6 | 21.4 | 0.36 / 0.27 | 19 / 20 / 13 |

- Rank 0 wins on openness by falling apart: at 80 years it is a tall open oval, but
  by 200 the limbs lie on the ground (limb angle 82) under a bare whip of a leader on
  every seed. `apical_control` 0.567 is at the edge of the pole regime (section 23).
  The score cannot tell an open crown from a collapsed one.
- Rank 1 is the most alike across seeds: an upright oval at 80 years, a broad dome
  23-25 m tall at 200 (wider than the target, 42-45 m), still dense in the outer
  shell. It is the adopted oak with more old-tree apical control (0.51) and less
  droop (`wood_set` 0.14), and the lower droop straightens the limbs: 3x the rods.
- Rank 2 looks like the adopted oak with stray whips at 200 and 3x the rods.

Nothing adopted. With the light fixed, the shape settings give some height at 200
(`apical_control_old` up) and some openness, but only by taking away droop, and less
droop is what makes rods while steering stays off. The two levers that removed rods
in section 23 (`tropism` 0.05, `light_weight` 0.1) are never chosen, because the score
does not see rods. Next: score rods (or limb straightness) directly, or fix `tropism`
and `light_weight` at those values and search the rest.

## 25. Whole-crown shedding, and calibrating with steering on (calib19, 2026-11-28)

**The seedling deaths.** `tropism` 0.05 with `light_weight` 0.1, each fine alone in
section 23, together killed seeds 1 and 3 (down to 3-8 live nodes). Not a light
problem: the oak's leader dies at 1-2 m and the crown grows on from laterals, and on
those seeds one lateral came to carry the whole crown. `_shed` protects the main
stem in a bad year, but judged that lateral as a branch, so the first season its
light per internode dipped below `shed_threshold` (0.24 against 0.25) the whole
crown went at once: 323 nodes to 8 in year 18 on seed 1. 26 of calib18's 36
failures were deaths like this before 20 years.

Fix: a lateral that carries more than half the tree's tips has taken over from the
lost leader (reiteration) and is judged as stem. The set of such nodes is one path
from the root, so it joins the main-stem rule unchanged. The adopted oak is the same
bit for bit on seeds 42 and 3. Seed 1 had such a loss and now keeps a 1.28 m trunk at
200 years (1.02 before). Steered seeds 1 and 3 now live. Tests: a regression test for
the sapling; the zenith-sky upright oak is now stunted (135-279 tips at 40 years)
rather than dead, against 7-10k under the sky, and its bound is relaxed to 500.

**calib19.** As calib18 with `tropism` 0.05 and `light_weight` 0.1 fixed, searching
`apical_control`, `apical_control_old`, `wood_set`, `reaction_wood` and
`branching_angle` (50% near the adopted oak, spread 0.2). 108 of 120 grew a tree
(calib18: 82); 10 of the 12 failures still die before 20 years. Best error 6.54.

| | ac / ac_old | wood_set | rw | angle | h80 | h200 | open 80/200 | rods 80 / 200 |
|---|---|---|---|---|---|---|---|---|
| rank 0 | 0.570 / 0.471 | 0.243 | 0.53 | 34.0 | 21.4 | 22.8 | 0.56 / 0.32 | -- |
| rank 1 | 0.568 / 0.483 | 0.235 | 0.89 | 37.9 | 23.0 | 21.4 | 0.48 / 0.36 | -- |
| rank 2 | 0.551 / 0.477 | 0.282 | 0.29 | 37.9 | 20.1 | 18.6 | 0.46 / 0.28 | -- |
| rank 3 | 0.557 / 0.420 | 0.195 | 0.36 | 37.7 | 17.8 | 22.8 | 0.46 / 0.35 | 0 / 0 on every seed |

- Ranks 0 and 1 (`apical_control` at the top of its range) collapse by 200 years as
  calib18's rank 0 did: limbs on the ground under one or two bare whips.
- Rank 2 is a dense, flat-topped mass at 200 years.
- Rank 3 is the most consistent candidate so far (`out/seeds/calib19_r3.png`): a
  domed, open crown of distinct gnarled limbs on all three seeds at 200 years, 21-24 m
  tall, and no rods at 80 or 200 years on any seed (adopted oak: 4-7 at 80). Its
  low `apical_control_old` (0.42) shares the old crown out, so no leader runs away.
  Weak points: at 80 years it is thin (DBH 0.46-0.63 m, 9-16k live tips) and narrow
  (13-17 m), and on seeds 42 and 3 the trunk leans at the base, the lateral that took
  over from the leader.

A pattern across both runs: high `apical_control` with high `apical_control_old`
gives the whip leader and collapsing limbs at 200 years; the good old crowns all have
`apical_control_old` well below `apical_control`.

## 26. Thickening the 80-year tree around calib19 rank 3 (2026-11-28)

Rank 3 is kept as `species/quercus_buds_calib19r3.toml`. One change at a time around
it, seeds 42, 1 and 3 at 20 and 80 years (`out/oat2`). Rank 3 at 80: DBH 0.53 m,
width 14.7 m, openness 0.46, 12k live tips (targets 0.64 m and 25 m).

- Help: `shed_threshold` 0.20-0.22 (DBH +0.09-0.16, width +2-3 m, openness -0.10-0.14,
  rods +1) and `branching_angle` 42-47 (DBH +0.16, width +1.5, openness -0.08-0.11,
  rods +0.7). `shoot_length` 0.12 is a much bigger tree (DBH +0.41, width +7.4) but
  dense (openness -0.19) with 4 rods.
- Hurt: `resource_per_light` up (3.2, 3.5) makes the tree smaller, more tips shaded
  and shed; lower `apical_control` (0.50, 0.52), lower `apical_control_old`, more
  `light_weight` (0.2) or `tropism` (0.08) all shrink it.
- Neutral: `reaction_wood`, `wood_set`, `max_path`, `respiration` within noise.

Combinations at 80 and 200 years (`out/oat3`; three-seed means):

| | h80 | d80 | w80 | open80 | rods80 | d200 | w200 | open200 | angle200 | rods200 |
|---|---|---|---|---|---|---|---|---|---|---|
| rank 3 | 17.8 | 0.53 | 14.7 | 0.46 | 0 | 1.30 | 32.0 | 0.35 | 47 | 0 |
| angle 45 | 19.7 | 0.63 | 16.9 | 0.37 | 2.0 | 1.32 | 35.4 | 0.29 | 52 | 1.7 |
| shed 0.22 | 20.0 | 0.62 | 17.7 | 0.36 | 1.0 | 1.31 | 39.2 | 0.26 | 54 | 1.3 |
| shed 0.22 + angle 42 | 20.4 | 0.76 | 15.9 | 0.33 | 1.0 | 1.29 | 37.5 | 0.25 | 58 | 2.0 |
| shed 0.20 + angle 42 | 20.3 | 0.85 | 16.8 | 0.29 | 2.7 | 1.54 | 40.1 | 0.24 | 61 | 1.0 |
| shoot 0.11 | 20.1 | 0.74 | 18.2 | 0.34 | 1.7 | 1.57 | 43.8 | 0.27 | 63 | 1.7 |
| shed 0.22 + shoot 0.11 | 21.5 | 0.91 | 18.4 | 0.29 | 2.3 | 2.00 | 43.2 | 0.24 | 70 | 2.0 |

By eye (`out/seeds/r3_variants_a{80,200}.png`): `branching_angle` 45 gives the
fullest, roundest 80-year crown on all three seeds and straightens the leaning bases;
its 200-year crown keeps rank 3's structure but is denser. `shed_threshold` 0.22 is
similar at 80 and denser at 200; `shoot_length` 0.11 is dense at 200 with limbs on the
ground. No change reaches the 25 m width at 80 (all stop near 18 m), and every change
that thickens the young tree also fills in the old one: the young tree's vigour and
the old tree's openness still move together.

## 27. Adopted: calib19 rank 3 with a 45 degree branching angle (2026-11-28)

`species/quercus_buds.toml` is now calib19 rank 3 with `branching_angle` 45:
`apical_control` 0.5573, `apical_control_old` 0.4202, `wood_set` 0.1951,
`reaction_wood` 0.3592, `light_weight` 0.1, `tropism` 0.05, the rest as calib14 rank 0.
Chosen by eye from section 26: the fullest 80-year crown, at the cost of a denser
200-year crown and one or two rods. Rank 3 as calibrated stays in
`species/quercus_buds_calib19r3.toml`.

Two mechanism tests had leaned on the old oak's settings:

- `plain()` now also sets `light_weight` 0, since steering is one of the later
  additions it switches off.
- The respiration test now runs with shedding off. With shedding on, the tree without
  upkeep grows more, shades and sheds more, and which of the two ends with more live
  nodes depends on the seed (it flipped on seeds 1, 3 and 42 at most ages from 6 to 40).
  With shedding off, upkeep leaves fewer live nodes on every seed tried (at 40 years:
  3000 against 12000 on seed 3).

## 28. Seed check of the adopted oak (2026-11-28)

The adopted oak on 11 seeds (42, 1, 3 and eight new: 2, 5, 7, 11, 13, 17, 23, 31) at
20, 80 and 200 years (`out/seedcheck`, sheets `out/seeds/seedcheck_{a,b}.png`). Every
seed grew at every age. Mean (min-max):

| age | height | DBH | width | openness | rods | first fork |
|---|---|---|---|---|---|---|
| 20 | 6.5 (3.9-8.2) | 0.10 (0.05-0.13) | 5.4 (4.0-6.2) | 0.71 | 0.1 (0-1) | 0.48 (0.29-1.40) |
| 80 | 19.5 (18.0-21.1) | 0.65 (0.51-0.79) | 16.8 (14.0-20.9) | 0.36 | 1.1 (0-4) | |
| 200 | 20.7 (18.4-21.7) | 1.34 (0.88-1.67) | 36.5 (30.9-42.0) | 0.29 | 0.8 (0-3) | |

- 80 years is consistent across seeds: DBH on target (0.64) on average, crowns all
  rounded and of similar size, but 8 m short of the 25 m width.
- 200 years is a wide, low dome on every seed, about 21 m tall and 36 m wide. DBH is
  below the 1.6 m target (seed 7 is 0.88). On seeds 2, 7 and 17, limbs on one side
  sweep down to the ground.
- 20 years varies most. Seeds 3, 11 and 31 fork near the ground into two leaning
  stems, and seed 3 is only 3.9 m tall.
- The first fork is at 0.29 m on 6 of 11 seeds and under 0.6 m on all but seed 5,
  against 2-5 m in the open: a short clear bole is the most consistent miss.
- `render_png` sizes its frame from tree height, so the old 200-year renders cut off
  the sides of crowns wider than 1.1 times the height; these renders pass a
  `half_width` that fits the crown.

## 29. The low fork: where it starts, and acrotony (2026-11-28)

**Where it starts.** The limbs behind the low first fork are not small low branches
but whole second stems: at 80 years, limbs leaving the trunk at 0.3-1 m with half or
more of its radius and climbing to 14-18 m. Followed year by year (heaviest path from
the root as the trunk), on seeds 42 and 11 they come from the seedling's second year:
the tree has 3 tips, the lateral at 0.29 m takes a third of them, and holds 20-48% for
the next 20 years. With so few buds, all equally lit, Borchert-Honda with
`apical_control` 0.557 barely favours the leader.

**Acrotony** (`lateral_buds`, oaks are strongly acrotonic): only the last k nodes of
a season's shoot carry a lateral bud. Three-seed means (42, 1, 3), `out/acro`:

| | h20 | fork | h80 | d80 | w80 | open80 | rods80 | h200 | d200 | w200 | open200 | rods200 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| adopted (k = 0) | 6.2 | 0.36 | 19.7 | 0.63 | 16.9 | 0.37 | 2.0 | 21.0 | 1.32 | 35.4 | 0.29 | 1.7 |
| k = 1 | 8.2 | 1.31 | 20.9 | 0.67 | 16.6 | 0.39 | 0.3 | 25.0 | 1.36 | 39.5 | 0.36 | 1.3 |
| k = 2 | 8.3 | 0.24 | 20.9 | 0.61 | 17.8 | 0.35 | 0.7 | 21.8 | 1.28 | 35.6 | 0.30 | 1.3 |
| k = 3 | 7.7 | 0.36 | 20.4 | 0.72 | 17.5 | 0.36 | 0.0 | 20.4 | 1.22 | 36.9 | 0.29 | 0.7 |

k = 1 on all 11 seeds of section 28 (sheets `out/seeds/acro1_*.png`):

| | fork >= 1.5 m | h20 | h80 | d80 | w80 | open80 | rods80 | h200 | d200 | w200 | open200 | rods200 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| adopted | 0/11 | 6.5 | 19.5 | 0.65 | 16.8 | 0.36 | 1.1 | 20.7 | 1.34 | 36.5 | 0.29 | 0.8 |
| k = 1 | 4/11 | 8.3 | 21.2 | 0.68 | 18.3 | 0.35 | 1.0 | 23.5 | 1.34 | 41.9 | 0.34 | 1.0 |

- A clear trunk (first fork 1.7-2.9 m) on seeds 42, 3, 5 and 11; the other seven still
  fork at the top of the first year's shoot (0.3 m), or 0.6 m on seed 31.
- Taller at every age and closer to the height targets, 20-year height less variable
  (7.0-8.8 m against 3.9-8.2), the old crown more open. But wider at 200 years
  (35-48 m, target 32), and seeds 17 and 23 sprawl low and wide.
- Tracing seed 1 with k = 1: the seedling still splits evenly in its second year
  (terminal and the one lateral at the top of the first shoot, 50% of the tips each).
  On seeds 42 and 3 the lateral then loses and is shed; on seed 1 it keeps 24%.

**Stronger young apical control on top** (k = 1, `apical_control` 0.60 and 0.65,
`apical_control_old` kept at 0.42; 11 seeds, `out/acrolam`): removes the 0.29 m stem
by 20 years on seeds 1 and 2, but 20-year trees are 10-11 m and the crowns collapse
by 200 years (mean height 13.7 and 7.0 m). The same collapse as calib18 and calib19.

Adopted (2026-11-29): `lateral_buds` 1 in `species/quercus_buds.toml`. The test that a
16-year tree contains the 10-year one compared node counts; with acrotony seed 3 sheds
enough between 10 and 16 that the older tree has fewer output nodes, so it now checks
that the old tree grew wood after year 10 (the containment check is unchanged).

## 30. The seedling split: juvenile apical control and dominance (2026-11-29)

**The split.** With acrotony the young oak is a perfect binary tree for its first five
years: every shoot makes one terminal and one lateral bud, both break the next spring,
and the year-1 lateral at 0.29 m carries half the tips at ages 2-5. On seeds 1 and 7 it
keeps 24-45% of the tips to 40 years; on seed 42 the leader pulls ahead and it is shed by
20. Both tries below are in the code, off by default, and the adopted oak is unchanged.

**Juvenile apical control** (`apical_control_seedling`, `seedling_years`; the age-decaying
lambda of Stava et al. 2014). lambda starts at the seedling value and relaxes to the
schedule as exp(-year / seedling_years). Even at 0.9 the year-2 lateral still gets at
least one internode, so it breaks, stays lit beside the small leader, and grows back once
lambda falls. On the 7 low-fork seeds (1, 2, 7, 13, 17, 23, 31), at 20 and 80 years:

| seedling lambda, years | 0.7/10 | 0.75/15 | 0.8/10 | 0.85/7 | 0.9/10 | 0.9/20 | 0.95/5 |
|---|---|---|---|---|---|---|---|
| seeds with first fork >= 0.8 m at 80 y | 1 | 0 | 2 | 2 | 4 | 5 | 2 |
| mean crown width at 80 y (m), adopted 19.5 | 23.4 | 28.5 | 20.9 | 23.5 | 30.7 | 31.7 | 21.0 |

Only 0.9 over 20 years lifts the fork on every seed at 20 years (1.6 m), and by 80 two of
the seven have fallen over. A long boost makes the young tree more vigorous (seed 17 at
40 y: 10763 tips against about 4500), its low limbs grow heavy and sag to the ground, and
the crown widens. The rest move one or two seeds without a pattern. Rejected.

**Juvenile apical dominance** (`apical_dominance`, m, fading with the same
`seedling_years`; Stava et al. 2014). A lateral bud closer than this to the tip of its own
axis, in wood length, cannot break. The seedling stays unbranched for 3-4 years, and when
the low laterals break they are ordinary branches: the leader keeps about 80% of the tips
(the year-1 lateral 15-24%, against 30-50%). At 80 years the main stem runs to the top,
22 m against 7.5-8.3 m for the adopted tree's leader before it breaks into co-stems.
But the first fork stays at 0.29 m on all 7 seeds for every setting tried (1, 1.5 and 2 m,
over 5 and 10 years): the low limbs (radius 33-47% of the stem) climb to 15-16 m at the
crown edge, stay lit, and are never shed, so the crown skirts down to the ground
(`out/seeds/dom.png`). DBH at 80 y rises from 0.64 to 0.87-1.06 m.

**What is missing** is the loss of the low limbs, not a weaker seedling lateral: both
mechanisms leave a lit low limb that the shedding rule keeps. Not adopted.

## 31. The wide, sprawling 200-year crown: the ground and age-ramped shedding (2026-11-29)

**What is wide.** At 200 years the adopted oak averages 41.9 m across (11 seeds,
35-48 m), against the 32 m target; it gains 2 m of height and 24 m of width between 80
and 200 years. The seeds that fork at 0.3 m (1, 7, 17, 23) also drag limbs along the
ground, but the clear-trunk seeds are wide too (3: 42 m, 5: 40 m; only 42 is 35 m).

**Not breakage.** Bending stress M / (pi r^3 / 4) in every limb over 5 cm, at 200
years on seeds 17, 23, 42 and 3: median 1.8-1.9 MPa, maximum 17-33 MPa, none near the
50-60 MPa green oak breaks at. The pipe-model limbs are strong enough.

**No ground.** The model had no ground: on seeds 17 and 23 live wood had sagged to
5.7 and 10.1 m below it, and 17,770 and 22,927 live nodes sat below 0.5 m more than
3 m from the trunk, still lit and growing (those trees carry 183-184k live nodes, the
clear-trunk ones 65-84k). Added `ground = "opaque"`: shadow cells centred below
ground level are fully shaded, so a bud there gets no light and the shadow gradient
just above points up. On seed 17 it cuts the wood below 0.5 m to 4,581 nodes (lowest
point -2.4 m), but the width is unchanged (11 seeds: 42.4 m): the wide limbs run
17-23 m out just above the ground.

**Levers on the old crown** (with the ground; seeds 17, 23, 7, 42, 3; five-seed
means at 80 and 200 years, `out/wide`, `out/shed`):

| | h80 | d80 | w80 | open80 | h200 | d200 | w200 | open200 | fork200 |
|---|---|---|---|---|---|---|---|---|---|
| ground only | 21.1 | 0.61 | 18.4 | 0.37 | 23.3 | 1.16 | 43.1 | 0.34 | 0.9 |
| `apical_control_old` 0.46 | 24.7 | 0.79 | 21.2 | 0.38 | 21.0 | 1.59 | 39.4 | 0.29 | 0.6 |
| `apical_control_old` 0.50 | 27.3 | 0.69 | 21.3 | 0.47 | 10.2 | 1.15 | 32.3 | 0.55 | 0.3 |
| `max_path` 50 | 20.3 | 0.63 | 16.6 | 0.35 | 20.6 | 1.14 | 35.9 | 0.34 | 0.7 |
| `max_path` 40 | 19.2 | 0.66 | 15.4 | 0.39 | 18.0 | 1.04 | 33.7 | 0.36 | 0.8 |
| `shed_threshold` 0.27 | 19.6 | 0.64 | 20.1 | 0.40 | 23.1 | 1.29 | 42.6 | 0.37 | 0.8 |
| `shed_threshold` 0.28 | 18.7 | 0.50 | 12.9 | 0.49 | 24.0 | 1.11 | 30.2 | 0.42 | 3.2 |
| `shed_threshold` 0.30 | 17.3 | 0.43 | 12.4 | 0.56 | 23.3 | 0.98 | 28.5 | 0.46 | 3.8 |
| shed ramp to 0.30 | 20.7 | 0.65 | 19.6 | 0.38 | 22.2 | 1.24 | 36.8 | 0.38 | 0.9 |
| shed ramp to 0.32 | 20.5 | 0.62 | 18.5 | 0.39 | 23.9 | 1.07 | 35.0 | 0.42 | 0.8 |
| shed ramp to 0.35 | 20.3 | 0.56 | 19.1 | 0.42 | 23.1 | 1.10 | 33.8 | 0.51 | 1.0 |

Old apical control 0.50 collapses the old trees (section 25 saw the same). A fixed
`shed_threshold` of 0.28-0.30 gives the most oak-like 200-year trees yet (a clear
trunk forking at 3-4.5 m, a domed open crown 25-31 m wide) but a thin, sparse 80-year
tree, and it switches on sharply between 0.27 and 0.28. So the threshold now ramps
with age as `apical_control` does: `shed_threshold_old` is its value at `max_age`,
reached linearly (0 = no ramp). The young tree keeps 0.25; an old one drops the limbs
it can no longer feed.

**Eleven seeds** (`out/shed11`, sheets `out/seeds/shed11_200_{a,b}.png`):

| | h20 | h80 | d80 | w80 | open80 | h200 | d200 | w200 (range) | open200 |
|---|---|---|---|---|---|---|---|---|---|
| adopted | 8.3 | 21.2 | 0.68 | 18.3 | 0.35 | 23.5 | 1.34 | 41.9 (35-48) | 0.34 |
| ground + ramp to 0.32 | 8.1 | 20.4 | 0.61 | 18.5 | 0.39 | 22.8 | 1.09 | 36.8 (30-44) | 0.42 |
| ground + ramp to 0.35 | 7.9 | 20.5 | 0.62 | 18.2 | 0.41 | 23.0 | 1.01 | 34.2 (21-46) | 0.51 |

By eye the ramp to 0.32 gives a domed, open 200-year crown on every seed, and seeds 17
and 23 no longer drag limbs on the ground; the 80-year trees look as before. The ramp
to 0.35 is more open but sparse and uneven (seed 13 tall and thin, 42 lopsided). The
cost of both is the old trunk: DBH at 200 years falls from 1.34 to 1.0-1.1 m (target
1.6), since fewer tips feed fewer new rings. The first fork is unchanged; it is set in
the sapling (section 30). Both options are off by default. Adopted for the oak
(2026-11-29): `ground = "opaque"` and `shed_threshold_old = 0.32` in
species/quercus_buds.toml.

## 32. Still open on the oak, set aside for the other species (2026-11-29)

The oak in species/quercus_buds.toml is the adopted one (sections 27-31). Measured on 11
seeds, these are the gaps left when work moved on to the other species:

| | now | target | where it stands |
|---|---|---|---|
| DBH at 200 years | 1.09 m | 1.6 m | fell from 1.34 m when the shedding ramp was adopted (section 31): fewer tips feed fewer rings |
| crown openness at 200 years | 0.42 | 0.70 (the winter photo, section 22) | rose from 0.34 with the ramp; the ramp to 0.35 reaches 0.51 but is sparse and uneven |
| crown width at 200 years | 36.8 m (30-44) | about 32 m | from 41.9 m with the ramp |
| first fork | 0.3 m on seeds 1, 7, 17, 23 | 2-5 m | set in the sapling: the year-1 lateral carries half the tips (sections 29-30); juvenile apical control and dominance (off by default) do not fix it. Needs the low limbs shed; parked by the user |

Height is within its range at every age (8.1, 20.4 and 22.8 m). DBH is a little under at
20 and 80 years (0.13 and 0.61 m against 0.16 and 0.64 m).

## 33. Silver birch: a first pass (2026-11-29)

**Targets** (scripts/bud_eval.py; approximate, from managed-stand growth studies and
species accounts, since no open-grown table was found): height 10-14, 17-24 and 20-27 m
at 20, 50 and 90 years (fast early, slowing after 30-40 years, 30 m exceptional); DBH
0.20, 0.40 and 0.55 m (about 0.5 m in 60 years given 10 m of crown room); a narrow
crown, one leader, drooping outer twigs; lives about 100 years. There is no reference
photo yet, so the shape is judged against the species description.

**Changing everything at once fails.** A first file with nine birch traits (stronger
apical control, stricter shedding, more droop, three buds per shoot, narrower angle,
longer shoots, finer twigs, lower height and path limits, short bud life) shed its whole
crown between 24 and 32 years. The work then started from the oak's settings with only
the lifespan changed (max_age 100), and added traits one at a time. Each is stable
alone; on seeds 42, 3 and 17:

| from the oak's settings | h20 | h50 | h90 | w50 | w90 | what it does |
|---|---|---|---|---|---|---|
| none | 7.6 | 12.7 | 17.3 | 9.5 | 14.0 | an oak's shape, short |
| shedding 0.30 to 0.35 | 6.2 | 11.6 | 16.3 | 6.0 | 9.4 | narrow, clear trunk, small |
| shoots 0.14 m | 11.7 | 18.8 | 19.6 | 20.4 | 36.2 | vigour goes into width and DBH (0.95 m at 50) |
| apical control 0.62 to 0.52 | 10.0 | 21.3 | 14.2 | 26.2 | 41.5 | side limbs run long too; trees lean and fall |

**What works.** Lambda acts at every fork, so a high value makes side limbs run as long
as the leader. Apical dominance (section 30) instead keeps one leader: no lateral breaks
within 1.4 m of its own axis tip, held over the tree's life (`seedling_years` 50), with
`bud_life` 10 so buds outlive the zone (with 5, or with 2 m, the tree is a bare pole).
Three more changes were needed:
- **Apical control falling only to 0.50.** The oak's fall to 0.42 is squeezed into
  100 years; below 0.5 by 50 years, the leader stalls at 17 m and dies back.
- **Tropism 0.25.** This narrows the crown.
- **Pipe exponent 2.4.** With 2.8 the young trunk is 0.06 m and long limbs sag into
  arches on the ground by 90 years.

Holding side branches at an angle (`lateral_angle` 35-55) makes the crown 16-23 m wide
at 50 years: lit side limbs grow as vigorously as the leader.

**The first pass** (species/betula_buds.toml), 8 seeds:

| | height | DBH | width | openness |
|---|---|---|---|---|
| 20 y | 9.8 (target 10-14) | 0.09 (0.20) | 2.7 | 0.75 |
| 50 y | 20.2 (17-24), range 18.0-22.6 | 0.40 (0.40) | 6.7 | 0.53 |
| 90 y | 25.5 (20-27), range 24.0-26.9 | 0.77 (0.55) | 10.4 | 0.47 |

By eye (`out/birch/p1.png`):
- **Consistent across seeds:** a narrow, upright crown.
- **At 20 years:** a slender young birch with one leader.
- **By 50 years:** the leader breaks into several upright co-stems, and by 90 the
  crown is a vase or broom. Real birch has ascending branches on a leader.
- **Twigs:** none droop.
- **Trunk:** too thin young and too thick old, since a tree held to one leader has
  few tips at 20 years.
Not adopted for anything; the file is a starting point.

**The reference photo** (2026-11-29; the user's winter photo of a birch, kept out of the
repo in `reference_local/`, which `.git/info/exclude` ignores). One trunk runs straight
to the top and never splits; the side limbs are all much thinner than it. The crown is
0.46 of the visible height wide, widest at about 0.6. The lowest main limb is at least
0.28 of the way up (the photo is cut off at the base). The trunk is nearly a column: as
thick at a quarter of the height as at the base, and about 0.75 of it at half height.

**Low limbs cause both misses.** Main-stem diameter against DBH, seeds 42, 3 and 17:

| | at 25% of H | at 50% | at 75% |
|---|---|---|---|
| photo | about 1.0 | about 0.75 | about 0.45 |
| first pass, open field, 50 y | 0.47-0.66 | 0.37 | 0.15-0.17 |
| first pass, open field, 90 y | 0.44-0.57 | 0.26-0.35 | 0.11-0.17 |
| first pass, forest edge, 50 y | 0.89-0.93 | 0.70-0.78 | 0.33-0.35 |

In the open field the low limbs stay lit from the side, are never shed, and turn up
into co-stems (the broom). Each also carries its tips into the lower trunk, so the base
grows thick and the trunk tapers fast. Grown at a forest edge or among neighbours, the
same file sheds them: a single, clear, nearly cylindrical trunk at 50 years, like the
photo (DBH 0.22-0.24 m). By 90 years, though, the shaded crown starves to a pole. A
stricter shedding threshold in the open does not work; the tree shrinks or sheds its
whole crown.

**Shedding by vigour: tried and removed.** A branch was shed when its resource per
internode, after apical control, was below a fraction of the whole tree's, however well
lit, judged as light shedding is (branch autonomy, the same stem rule). Nothing changes
below 0.8; at 1.0 the trunk clears to 5-8 m, but the crown is thinned at random and the
tree is small (h90 20.5 m, w90 7.5 m, DBH 0.36 m; `out/birch/v1.png`). The reason, on
seed 42 at 30 years, for each limb of 20+ internodes on the main stem:

| limb height (m) | 0.3 | 0.7 | 1.5 | 2.0 | 2.4 | 3.3 | 6.4 | 7.5 | 8.7 | 9.8 | 10.4 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| light per internode (x tree) | 1.01 | 1.01 | 0.97 | 0.91 | 0.87 | 0.83 | 0.87 | 0.83 | 1.02 | 1.02 | 0.97 |
| vigour per internode (x tree) | 0.96 | 1.03 | 1.02 | 0.97 | 0.91 | 0.94 | 1.01 | 1.02 | 1.34 | 1.45 | 1.43 |

In the open field the low limbs are as well lit per internode as the rest of the crown,
since the overcast sky reaches them from the side. Apical control takes little from them:
at their fork the stem above carries far more light, and a small lateral's share is cut
only by (1 - lambda) / lambda, about 0.8 wherever it sits. Only the top limbs stand out,
and they stand out as richer. Neither light nor vigour picks out the low limbs. What does
in a real birch is shade from neighbours; the photo's tree, with its tall clear trunk
and narrow crown, looks stand-grown. The option was removed.

**At a forest edge** (scenes/forest_edge.toml: a same-age stand on the -X side, open
to +X), seeds 42, 3 and 17 (`out/birch/edge_summary.png`):
- **With the first pass's shedding (0.25 to 0.35):** the trunk is single and clear at
  50 years. But the stand blocks half the sky, every bud gets about half the light, and
  the tree is starved: 496 live nodes at 50 years against 38,000 in the open field. It
  dies back to a pole by about 70.
- **Shedding at 0.12-0.21:** the crown survives, but it is a thin pole with a few
  skinny limbs.
- **Side branches held at 40-60 degrees (`lateral_angle`):** the limbs on the open side
  get full light and run long. With shedding 0.15 and limbs at 40, the 50-year tree is
  the nearest to the photo so far: one leader and ascending limbs, lopsided toward the
  open side (h 22.5 m, DBH 0.52 m, w 13.6 m). By 90 years it is 28 m wide with a heavy
  base. Shedding ramped to 0.22-0.30 with age does not narrow it (w90 28-30 m). With
  `max_path` 40 the tree collapses.
- **A stand that reaches the lower trunk only** (capsules to 4 or 6 m, same-age): much
  like the open field. The extra trunks remain.
- **A fixed ground layer** (2-3 m deep, density 0.5-1): the seedling never gets through
  it and stalls.

**A separate apical control for side branches**, with the stem's higher (0.62-0.70)
and the branches' lower (0.45-0.50), was also tried and removed. The leader is lost
and the crowns become domes.

**Where this leaves the birch.** The broom comes from the upward pull: `tropism` 0.25
with the set point vertical turns the earliest side branches into co-stems beside the
leader. Holding the side branches at an angle removes the co-stems, but lit limbs then
grow as vigorously as the leader and the crown runs wide. Shade from a stand only helps
at the edge, and only to about 50 years. The model still lacks something that keeps a
strong leader over modest lateral limbs in full light.

## 34. Assessment: are the tools sufficient? (2026-11-29)

Asked after the birch (section 33): is the bud model complete enough to reach the
reference trees by tuning, or are we tuning something incomplete?

**Short answer: incomplete, in one structural way, and the evaluation tools are too
weak to show it quickly.** Tuning has reached what the model can express: height,
DBH and crown width can all be put on target. What the eye judges, the model has no
means to make, and the metrics do not measure it: one leader, limbs that stay limbs,
a clear trunk, a stem like a column.

### What the model does well

- **Size targets:** height and its slowing with age (hydraulic limit), DBH from
  annual rings and crown width all reach their targets: oak at 20, 80 and 200 years,
  birch at 50 and 90.
- **Mechanisms, not rules:** straight limbs, no whips, bare inner limbs with tufted
  ends, droop and reaction wood, and no wood below ground each come from a
  mechanism.
- **Seed consistency:** once settings are stable, results are consistent across
  seeds (sections 28, 31, 33).

### The same three failures, in both species

| Failure | Oak | Birch |
|---|---|---|
| A side branch becomes a second trunk | the year-1 lateral carries half the tips; first fork 0.3 m on 4 of 11 seeds (29-30) | the earliest laterals grow up beside the leader: a broom by 50 years (33) |
| Lit limbs grow as hard as the leader | the 200-year crown is 37-42 m wide (31) | branches held at an angle give 16-36 m crowns (33) |
| Low limbs are never shed in the open | the low fork stays; DBH and taper follow from it | no clear trunk; the stem tapers to half by a quarter of its height (33) |

Each was attacked with the levers the model has. Each lever either did nothing or
moved the failure somewhere else:
- **Apical control** (lambda) is one number applied at every fork. Raising it makes
  the leader win at each stem fork, but it also makes each limb's own tip win inside
  the limb, so limbs run long. Lowering it gives up the leader. The paper notes how
  sensitive the forms are near 0.5. Variants tried: young/old, seedling, and per
  branch (removed).
- **Shedding** judges light per internode. In the open, the low limbs are as well
  lit per internode as the rest of the crown (1.0 times the tree's, section 33), so
  no threshold picks them out. Judging by vigour fails for the same reason.
- **Apical dominance** (no lateral breaks near an axis tip) gives a leader. But the
  low laterals still break later, stay lit, and are never shed.
- **Tropism and the set point:** pulling side branches up turns them into trunks.
  Holding them at an angle lets them grow as hard as the leader.

### What is missing: branches are not a different kind of axis

In the model every bud is a potential trunk. A lateral bud, once broken, follows the
same rules as the leader: same apical control, same shoot type, same response to
light. The only difference is a gravitropic set point. In real trees, axes come in
categories with different behaviour. Botanists model this as an axis's
*physiological age* (Barthelemy and Caraglio 2007; the AMAP and GreenLab models of
de Reffye and colleagues), and it is the basis of Halle and Oldeman's architectural
models:
- **Trunk:** grows long shoots upward and keeps its lead.
- **Main branches:** grow toward the side with less vigour, and carry mostly short
  shoots.
- **Twigs and short shoots:** add leaves with almost no length. Birch is the
  textbook case: most of its leaves sit on spur shoots, which is why its limbs stay
  modest while carrying a full crown.
- **Reiteration:** a branch can take over as trunk when the leader is lost. Oaks do
  this, and it is part of their spreading old form, so it must stay possible.

Without categories, the model produces all three failures by construction:
- Any lit lateral can become a trunk.
- A lit limb's buds grow long shoots, so the limb extends as fast as light allows.
- Nothing marks a low limb as a subordinate the tree can afford to lose.

A second, smaller gap is **the environment of a clear trunk**. Real clear boles
come largely from early competition: a cohort of seedlings, shrubs, a stand. The
scenes' neighbours are fixed shapes that scale with the tree's own height curve.
They do not grow, compete or fall behind. At a forest edge this starved the birch
(section 33): a pioneer that should outgrow its neighbours never can.

### The parameter count

The plan was nine species parameters (section 5). The bud model now has 32. Most of
the additions are established science, not the envelope-style rules the backend was
meant to replace: hydraulic limits, respiration, droop, reaction wood, bud life,
acrotony, the ground. But together they are many interacting knobs:
- Responses are knife-edged: shedding switches on between 0.27 and 0.28.
- A birch made by changing nine at once shed its whole crown.
- Four of them are attempts to get the axis behaviour above by other means:
  `apical_control_seedling`, `apical_dominance`, `seedling_years` and
  `lateral_angle`.

Section 7 said to stop and reassess if passing needed rules of the kind being
deleted. It has not quite come to that, but tuning is now compensating for a missing
mechanism.

### The evaluation tools

| Need | Have | Gap |
|---|---|---|
| Measure what the eye judges | height, DBH, width, first fork, openness, fork gap, limb angle and bend | nothing for leader continuity, stem taper, lowest live limb, crown outline by height, or lean. The first birch met its height and width while being a broom |
| Compare with the reference photo | judged by eye; the birch photo's width and taper measured once by hand | no repeatable photo measurement: crown outline per height band, clear trunk, trunk width profile |
| Judge across seeds | `bud_eval.py` grows one seed | multi-seed sweeps, tables and contact sheets live in throwaway scratch scripts |
| Diagnose a failure | ad hoc traces (year by year, stress, per-branch light and vigour), written fresh each time | none in the repository |
| Search the space | `bud_calibrate.py`: random search on numeric targets | it optimises the metrics we have, so it would find brooms that meet height and width |

### Recommendation

1. **Stop tuning species** until items 2 and 3 are done. More sweeps of the current
   levers will keep moving the same failures around.
2. **Tools first.** They are cheap and make the rest faster.
   - Move the sweep, table, sheet and trace scripts into `scripts/`, with
     multi-seed runs built in.
   - Add shape metrics:
     - leader continuity: how far up the tree the main stem stays the thickest axis
     - taper: stem diameter at 25, 50 and 75% of height, over DBH
     - lowest live limb
     - a crown width profile by height band
     - lean
   - Add a photo-measurement step that gives the same profile from a reference
     silhouette, so a tree can be scored against its photo.
3. **Then one model change: axis categories by physiological age.**
   - Each category (trunk, branch, twig) gets its own apical control, gravitropic
     set point and shoot type. Laterals of a category grow as the next category
     down.
   - Buds on branch axes that get little resource become short shoots (leaves, no
     length) instead of waiting dormant.
   - Reiteration stays: a branch that carries most of the tree's tips becomes trunk.
   - This would replace the four stand-in parameters above.
   - Judge it on both species with the new metrics, against the three failures in
     the table.
4. **Later, if clear trunks are still needed:** neighbours that grow, a cohort the
   tree can outgrow or lose to, in place of fixed shapes.

The risk is the same as in section 12: this is a model change with an uncertain
outcome. But it is the established explanation for exactly the failures we keep
seeing, and it would remove knobs rather than add them.

## 35. The tools, and the settings flagged as bandaids (2026-11-29)

Built from section 34's list. Nothing about how trees grow changed.

### New tools

| Tool | What it does |
|---|---|
| `treegen/metrics.py` | New shape measures in `tree_metrics`: `leader_reach` (height of the first codominant fork over tree height; 1 = one leader to the top), `taper_25/50/75` (stem diameter at those shares of the height over DBH), `lowest_limb` (m), and `crown_profile_left/right` (side-view extent per tenth of the height, in tree heights). `profile_error` compares two profiles, optionally by side and either way round. The stem is followed into the thickest live child, so a lateral that took over from a lost leader counts as stem. |
| `scripts/photo_profile.py` | Measures a reference photo the same way: crown profile, crown width, where wood first leaves the trunk. `--ignore` boxes leave out background. The oak photo's profile is in `reference/quercus_robur_winter_profile.json`: crown 0.74 of the height wide, wood leaves the trunk at 0.18 of the height (about 4 m). The birch's is in `reference_local/` (not in the repository): 0.34 wide by band, base cut off. |
| `scripts/bud_sweep.py` | Species and variants x seeds x ages, in parallel. Writes `runs.jsonl` and side views; reports mean +- half-range across seeds of height, DBH, width, leader reach, taper, lowest limb, openness, and the profile error against the species' photo. `--report` reprints. |
| `scripts/bud_sheet.py` | Contact sheet of a sweep, with the reference photo down the left. |
| `scripts/bud_trace.py` | `seasons` (live nodes, buds, height, light, resource, upkeep share, lambda and shed threshold by season), `limbs` (each stem limb's light and resource per internode against the tree's at one season), `stress` (bending stress, low limbs). |
| `grow_buds(..., inspect=)` | A read-only hook called each season with the working state, used by `bud_trace.py`. A test checks it changes nothing. |
| `treegen/study.py` | Shared by the scripts: overrides cast to the right type, scenes by name, per-species target ages and photos (moved from `bud_eval.py`). |

`bud_eval.py` prints leader reach and taper too. The new measures already separate
what the eye saw. At 50 years on seeds 42 and 3:
- **The first-pass birch (the broom):** leader reach 0.11, taper 0.47 / 0.35,
  profile error 0.04 (narrow like the photo).
- **With branches held at 40 degrees:** leader reach 0.29, profile error 0.39 (far too
  wide).

So neither is right, for different reasons, and the numbers now say so.

### Settings flagged

Of the 32 bud settings, these look like bandaids: dead code, stand-ins for the
missing axis categories, or compensations for something done the wrong way. None is
removed yet. Removing one that a species uses changes that species, so each needs a
check with the tools above.

| Setting | Used by | Why it is flagged | Proposal |
|---|---|---|---|
| `apical_control_seedling` | none | rejected in section 30; off by default | remove now |
| `shed_max_diameter` | none | branch autonomy by diameter; collapsed young trees (section 14); off | remove now |
| `light_model = "field"` and `leaf_area` | tests only | the occlusion-field light was replaced by shadow propagation (section 15). `leaf_area` acts only in it. Neighbours use the field internally either way | remove the option and `leaf_area`; keep the field for neighbours |
| `droop_load = "total"` (the default) | oak, birch | section 21: re-bending the whole load every season is wrong, since each ring locks the bend in (Fournier et al. 1991). The adopted oak still uses it, with `wood_set` 0.195 and reaction wood calibrated around it | move both species to `"added"`, recalibrate `wood_set` (physical: 1 = elastic, 2-3 with creep), then remove `"total"` |
| `apical_dominance`, `seedling_years` | birch | named and built as a juvenile effect, but the birch holds it for 50 years to fake a leader that rules its branches | replace with axis categories (section 34) |
| `lateral_angle` | none adopted | the one difference between a branch and the stem today; a stand-in for plagiotropic branches | becomes the branch category's set point |
| `shed_threshold_old` | oak, birch | ramps shedding up with age to trim old crowns that lit limbs make too wide (failure 2 of section 34). The paper has no such ramp | re-check after axis categories; likely removable |
| `max_path` | oak, birch | a second path-length cost beside `respiration` (both charge for distance from the root). Lowered, it collapses trees (sections 19, 33) | try removing with `respiration` recalibrated; keep only if the two do different work |
| `refinement.phototropism` 0.2 | oak, birch | a colonization-era pass that bends the grown skeleton toward light afterwards. In the bud model, light already steers growth (`light_weight`) and reaction wood holds limbs, so this counts light twice | set 0 for bud species and re-check |

Kept as sound: the paper's own settings (`shoot_length`, `resource_per_light`,
`apical_control`, `shed_threshold`, `branching_angle`, `phyllotaxis`,
`light_weight`, `tropism`, the `shadow_*` settings), plus established additions.
These are `apical_control_old` (the paper's own route to old form), `max_height` and
`respiration` (hydraulics, carbon balance), `wood_set` and `reaction_wood`, `bud_life`,
`lateral_buds` (acrotony), the overcast sky, the opaque ground, and `shadow_scale`
(makes the grid a resolution only). `refinement.noise` and `smoothing` are cosmetic
and act after the measures' scale.

## 36. The birch with the new tools (2026-11-29)

Seeds 42, 3 and 17 at 20, 50 and 90 years throughout, with `bud_sweep.py`. Each sweep
of 9 to 63 trees takes under a minute, so every result below is a three-seed mean.

### Why the leader was lost: the shedding ramp

The first-pass birch keeps one leader to 20 years (leader reach 0.83), then loses it
(0.12 at 50). `bud_trace.py seasons` shows the leader dies rather than being overtaken:
on seed 42 the height falls from 14.5 m at 30 years to 12.2 m at 35, and afterwards
the stem ends at about 3.5 m.

The cause is the age ramp on shedding (0.25 to 0.35). At 30 years the whole tree
gathers 0.26 light per internode, and the ramped threshold is 0.28. The whole tree
sits at the threshold, so small differences decide what goes. The low limbs (0.3-3 m)
are huge and lit at 1.1 times the tree's average. The stem above about 3.5 m carries
less than half the tips, so the stem rule in `_shed` judges it as a branch, and it
is shed.

**Flat shedding** keeps the leader on every seed: leader reach 0.96 at 50 years, and
0.94 +- 0.03 at 90 with 0.2. Raising apical control instead is erratic across seeds.
The birch now sheds flat at 0.2. The ramp was flagged in section 35 as a compensation;
this is the first species to drop it.

Apical dominance is still needed. Without it the leader is lost by 20 years (leader
reach 0.09), and seedling_years 10 holds it less well (0.83 +- 0.15 at 90 years).

### Leader reach was fooled by brooms

With flat shedding in the open field, the sheet shows brooms of many thin upright
limbs from the base, each under the codominance ratio of 0.7. Leader reach reads them as one
leader. The broom shows in the taper (0.66 / 0.44 at 50 years against the photo's
about 1.0 / 0.75) and in the lowest limb (0.3 m). Leader reach alone is not enough:
read it together with taper and lowest limb.

### Trunk apical control: tried and removed

A higher lambda at forks on the main stem only (0.6-0.8), with branches keeping
`apical_control`, as the first piece of the axis categories (section 34). With apical
dominance off, the leader is lost by 20 years even at 0.8. `bud_trace.py` showed why:
on seed 42 the leader is shed in year 6.

### Light gathered only at buds penalises long shoots

The reason is in the light accounting. The stronger leader grows long shoots, up to
12 internodes. With `lateral_buds` 1 (acrotony) a shoot has only two buds, and in
the shadow model only buds gather light and cast shadow. A 12-internode leader
shoot gathers what two buds do, its light per internode falls below the threshold, and
it is shed as a starved branch.

In the paper every internode has a bud, so buds stand in for leaves. Acrotony
removed most buds and their leaves with them. Real long shoots carry a leaf at every
node. The same bias makes a twiggy limb (many short shoots, many buds) look richer
than a vigorous axis, which is part of failure 3.

Two changes went in, and the adopted oak and birch are unchanged by both:
- **`buds.leaves`:** `"buds"` (the default, as before) or `"shoots"`, where every
  node of last season's shoots carries a leaf that casts shadow and gathers light.
- **`buds.max_shoot`:** the most internodes a bud adds in a season, default 12, which
  was the old constant. Before, extra resource stretched the internodes, so a shoot
  had no greatest length. Now an internode is at most `shoot_length` long, and
  resource beyond it is not used.

With `leaves = "shoots"`, light per tree rises many times, and every size setting
needs recalibrating. Resource per light 1.0 stalls, 1.5 gives a 15 m birch at 50
years, and 2.9 gives 26-30 m at 20 years. Even capped, 1.44 m a year is too generous
for a birch (about 0.5-0.8 m), and with `max_shoot` 5-8 most variants still lose the
leader. One variant held a leader without apical dominance: resource per light 2.0
and `max_shoot` 12, leader reach 0.92-0.95 at 50 and 90 years. But it was too narrow,
and every variant still kept its low limbs (0.2-0.7 m). Not adopted. It is the light
accounting that the short shoots of the axis categories will need.

### The clear trunk comes from neighbours

In the open field no light or allocation setting sheds the low limbs, as section 34
found. They really are as well lit as the rest of the crown. The photo's tree looks
stand-grown, and the earlier stand trials (section 33) ran under the ramp that killed
the leader. Retried with flat shedding:
- **A ring of six neighbours at 3.5 m, to 8 m nominal:** much like the open field.
- **The same ring, denser and to 10 m (`scenes/cohort.toml`):** clears the trunk.
- **A ring at 4 m, to 12 m:** clears the trunk to 6.5-8 m, but the crown is a narrow
  sheaf.

The neighbours are age-scaled, but the birch outgrows them: their tops stay near 0.4
of its height after 30 years. They shade the lower trunk and leave the crown open.

| birch, 3 seeds | h (m) | DBH (m) | w (m) | lead | t25 / t50 | lowest limb (m) | profile error |
|---|---|---|---|---|---|---|---|
| open field, 50 y | 22.7 | 0.46 | 6.8 | 0.96 | 0.66 / 0.44 | 0.3 | 0.066 |
| open field, 90 y | 27.4 | 1.01 | 12.4 | 0.94 | 0.53 / 0.37 | 0.3 | 0.054 |
| cohort, 50 y | 20.5 | 0.32 | 5.1 | 0.93 | 0.94 / 0.67 | 2.8 | 0.150 |
| cohort, 90 y | 25.0 | 0.62 | 9.0 | 0.92 | 0.90 / 0.51 | 2.8 | 0.106 |
| cohort, tropism 0.15, 50 y | 21.0 | 0.35 | 6.4 | 0.88 | 0.99 / 0.59 | 3.1 | 0.119 |
| cohort, tropism 0.15, 90 y | 25.5 | 0.78 | 11.8 | 0.90 | 0.85 / 0.49 | 3.1 | 0.105 |
| targets / photo | 17-24, 20-27 | 0.40, 0.55 | | 1 | about 1.0 / 0.75 | about 0.3 h | 0 |

In the cohort the birch has one leader, a trunk close to a column, and a clear lower
trunk. Height and DBH are near their targets. What is still wrong:
- **The crown is a narrow sheaf.** Its limbs are near vertical; the photo's leave at
  wider angles and arch over.
- **Spreading the limbs makes it run wide by 90 years.** With tropism 0.15, 0.10 or
  `lateral_angle` 40-60, it reaches 12-26 m against about 9 m for the photo's
  proportions. This is failure 2 of section 34: lit limbs grow as hard as the leader.
- **The crown starts too low:** about 0.15 of the height, against 0.3.
- **The crown is denser than the photo's** many thin limbs.

Tropism 0.15 is the nearest by eye at 50 years. It is not adopted, because of the
90-year width.

### Tool changes

- **`bud_sweep.py`:** variants with long names are listed as v0, v1 and so on, with a
  legend, in a fixed order.
- **`bud_sheet.py`:** rows follow the report's order.
- **Scenes by path:** `--scene` also takes a path to a scene file, so trial scenes need
  not go in `scenes/`.

## 37. Axis categories, and an outside review (2026-11-29)

Sections 34-36 kept attacking the same failures with the bud model's own levers. This
round added the missing mechanism from section 34, axis categories by physiological
age. In parallel it asked an independent review (a separate model, given the code and
this document, not the conclusions) for other approaches. Birch, seeds 42, 3 and 17,
open field throughout.

### The review

- **It agreed with the diagnosis:** branches need to be a different kind of axis.
- **It disagreed on the means.** Borchert-Honda sharing is zero-sum and local to
  each fork, so per-category sink weights only re-share one pool. Growth should be
  demand-driven by category instead:
  - The trunk extends at its own rate.
  - Branches extend at a rate that falls with age.
  - Twigs are determinate short shoots.
- **Accounting defects:**
  - **Shedding by light per internode** really measures bud density. A vigorous or
    slow-growing branch looks starved.
  - **The stem rule** sheds a living leader as a branch. This killed every
    stronger-leader trial in sections 33 and 36.
  - **Wasted resource:** `floor()` throws away the sub-unit share. At 50 years about
    60% of the resource is lost this way, against 5% to respiration.
  - **Phantom leaves:** dormant buds on bare wood cast shade and gather light.
  - **Short shadows:** they reach 3.9 m and fade every 0.58 m, so a crown 5 m above a
    low limb casts nothing on it.
- **Baseline:** the old colonization backend, untuned, scores as well on shape (birch
  at 50 years: h 18.3 m, w 8.1 m, taper 0.96 / 0.60, clear trunk 3.2 m, profile error
  0.066). It is the bar to beat, though by eye its limbs meander and do not arch.

### What was built

All of it is opt-in: with no `axis_` setting, the oak and birch grow exactly as before.
- **Categories:** `axis_sink`, `axis_max_shoot` and `axis_angle` per category (trunk,
  branch, twig). A lateral starts one category down.
- **Branch ageing:** `axis_branch_years`. After this many seasons a branch's own tip
  grows on as a twig (AMAP's ageing along an axis).
- **Determinate twigs:** `axis_twig_years`. A twig's tip stops after this many seasons
  and stays a spur: a leafy bud that adds no wood.
- **Reiteration:** if no trunk bud is left, the axis carrying most of the tips becomes
  trunk, along with the path to it from the root.
- **The trunk is not a branch:** with categories it is shed only if it gets no light.
- **Height:** with categories, the hydraulic limit cuts the internodes a shoot grows
  by (1 - height / max_height), so the leader follows h = H (1 - exp(-c t / H)). It
  is fewer internodes, not shorter ones. Shorter internodes packed about 11 leaves
  into the top light cell, and since every leaf but a bud's own shades its cell, the
  top of the tree went dark and the leader was shed as starved.
- **`shed_measure = "exposure"`:** shed by the mean light of a branch's leaf sites
  instead of light per internode.

### Results

| birch, 3 seeds | h20 / h50 / h90 (m) | DBH50 / DBH90 (m) | w50 / w90 (m) | lead50 / lead90 | t25 / t50 at 50 y | clear trunk (m) | profile error 50 / 90 |
|---|---|---|---|---|---|---|---|
| adopted (flat shedding, section 36) | 9.8 / 22.7 / 27.4 | 0.46 / 1.01 | 6.8 / 12.4 | 0.96 / 0.94 | 0.66 / 0.44 | 0.3 | 0.066 / 0.054 |
| categories, twigs 8 y, pipe 2.8 | 9.5 / 18.3 / 20.1 +- 5.2 | 0.31 / 0.45 | 7.6 / 8.0 | 0.74 / 0.98 | 1.05 / 0.73 | 2.5 | 0.082 / 0.137 |
| targets / photo | 10-14 / 17-24 / 20-27 | 0.40 / 0.55 | about 0.34 h | 1 | about 1.0 / 0.75 | about 0.3 h | 0 |

Settings for the second row:
- leaves on shoots, `max_height` 28, resource per light 2.0
- `axis_max_shoot` [5, 3, 1], `axis_sink` [1, 0.3, 0.15], `axis_angle` [0, 55, 110]
- `axis_branch_years` 14, `axis_twig_years` 8
- shedding per internode, 0.2
- pipe exponent 2.8
- no apical dominance

This is the first bud-model birch with the photo's skeleton in the open field, with
no neighbours and no apical dominance:
- one leader
- a near-column trunk, clear of limbs to 2.5 m
- subordinate limbs, and a bounded crown width
- height and DBH near their targets

The exposure measure changed little in this setup: the low limbs are cleared by the
weak branch sink, and width is held by the determinate twigs.

### Still open

- **The top is lost on some seeds by 90 years** (height 20.1 +- 5.2 m).
- **A bare whip at the top on others:** young branches high on the trunk, 1-5 years
  old, are shed by the dozens each year although they are well lit. This is the
  per-internode bias the review described, and exposure shedding did not cure it here.
- **The crown is sparse and the limbs are stubby,** against the photo's mass of fine
  hanging twigs. Twigs are short-lived and few. Birch carries most of its leaves on
  spurs and long pendulous twigs.
- **No variety between seeds:** the seed only sets azimuths.
- **Not adopted;** the oak has not been tried with categories.

## 38. The birch adopted with axis categories (2026-11-29)

Two more defects of the same kind as section 37's top cell were found and fixed:
- **Short shoots high up:** when the height curve left a shoot less than one internode
  for the season, it still grew one short internode. High branches and twigs then
  stacked a leaf in the same light cell every year until it went dark. Exposure
  shedding then removed nearly everything above 15 m, which left a bare whip at the
  top. Now a fraction of an internode grows as a whole internode that often (seeded),
  so internodes stay about one cell long.
- **Long variant names:** `bud_sweep.py` file names over 60 characters are cut and
  given a hash, because Windows refused the paths.

With those fixed, exposure shedding (the mean light of a branch's leaves) keeps the top
whole on every seed, and the lost top of section 37 is gone. The birch file now uses
axis categories. Apical dominance and `seedling_years`, flagged in section 35 as
stand-ins, are off. Settings and reasons are in `species/betula_buds.toml`.

| birch, open field | h20 / h50 / h90 (m) | DBH50 / DBH90 (m) | w50 / w90 (m) | lead50 / lead90 | t25 / t50 at 90 y | clear trunk (m) | profile error 50 / 90 |
|---|---|---|---|---|---|---|---|
| section 36 (flat shedding) | 9.8 / 22.7 / 27.4 | 0.46 / 1.01 | 6.8 / 12.4 | 0.96 / 0.94 | 0.53 / 0.37 | 0.3 | 0.066 / 0.054 |
| adopted now (5 seeds) | 9.5 / 18.2 / 23.7 | 0.34 / 0.58 | 8.3 / 8.4 | 0.69 / 0.74 | 0.87 / 0.59 | 2.5-2.8 | 0.078 / 0.070 |
| targets / photo | 10-14 / 17-24 / 20-27 | 0.40 / 0.55 | about 0.34 h | 1 | about 1.0 / 0.75 | about 0.3 h | 0 |

Seed spread is a few hundredths in every column. Leader reach below 1 comes from
upper limbs nearly as thick as the stem above them. By eye there is one leader to the
top.

Tried and not adopted:
- **A drawn vigour per axis** (`axis_vigour_spread`, lognormal): it breaks the
  regular rows of limbs, and at 50 years it looks more natural. But vigorous low limbs
  sprawl, giving 11-21 m crowns at 90 years. Left in at 0 (off).
- **Longer shadows** (`shadow_depth` 20, `shadow_b` 1.4): a slightly higher clear
  trunk (3.0 m) and a more open crown. Not adopted, because the shadow settings are
  physics shared with the oak.
- **Stricter exposure shedding** (0.45-0.5): it barely thins the limbs. In this
  narrow, open crown nearly every limb's leaves are well lit.

Still open, by eye against the photo:
- **The limbs come in regular rows,** one per season of trunk growth, all of much the
  same length. The photo has fewer, longer limbs at irregular spacing.
- **The clear trunk is low:** 2.5-2.8 m against about 0.3 of the height.
- **The crown is a column;** the photo's is widest at about a third of its height.
- **The hanging twigs** are short curtains, not the photo's long pendulous sprays.
- **The oak has not been tried with categories.**

**Longer-lived branches** (`axis_branch_years` 24-34, with or without longer shadows,
3 seeds): the crown widens to 12-18 m at 90 years, and the profile error rises to
0.08-0.19. The clear trunk barely rises (3.0 m). The column shape does not come from
branch life alone. The next candidates:
- **Branch extension that depends on light** (the review's demand-driven growth), so
  lit mid-crown limbs outgrow shaded low ones.
- **Stochastic bud break** on the trunk, so not every season's lateral becomes a limb.

## 39. Irregular, light-driven limbs for the birch (2026-11-29)

Section 38's birch had its limbs in regular rows, one per season of trunk growth, all
about the same length. Two established mechanisms were added, both opt-in:
- **`axis_light_growth`:** a branch or twig shoot's most internodes a season scale with
  its tip's light, as in light-driven shoot growth (LIGNUM). Lit limbs run long and
  shaded ones stay short. The trunk keeps its full rate.
- **`axis_branch_break`:** the chance, drawn from the seed, that a trunk node gets a
  lateral bud at all (stochastic bud fates, AMAP). Not every season adds a limb.

The schema gained a `bool` type for the first.

Adopted for the birch: light growth on, bud break 0.6, branches 24 years, twigs 10.
Five seeds:

| birch | h50 / h90 (m) | DBH50 / DBH90 (m) | w50 / w90 (m) | lead90 | t25 / t50 at 90 y | clear trunk (m) | profile error 90 |
|---|---|---|---|---|---|---|---|
| section 38, open field | 18.2 / 23.7 | 0.34 / 0.58 | 8.3 / 8.4 | 0.74 | 0.87 / 0.59 | 2.8 | 0.070 |
| now, open field | 18.3 / 23.8 | 0.30 / 0.51 | 11.8 / 12.7 | 0.73 | 0.93 / 0.64 | 3.0 | 0.087 |
| now, `--scene cohort` | 18.2 / 23.8 | 0.23 / 0.41 | 9.2 / 9.6 | 0.74 | 0.96 / 0.83 | 6.5-7.5 | 0.121 |
| photo / targets | 17-24 / 20-27 | 0.40 / 0.55 | about 0.34 h | 1 | about 1.0 / 0.75 | about 0.3 h | 0 |

By eye the limbs are now fewer, longer, irregular, thin and arching, with the trunk
visible between them. This is the photo's structure, and it was preferred over section
38's tidier column, although the open-field width and profile error are higher.
- **In the open field** the low limbs, lit from the side, sweep long and low. That is
  plausible for an open-grown birch.
- **Grown in the cohort,** the trunk clears to about 0.3 of the height and tapers like
  the photo's (0.96 / 0.83).

**The photo profile cannot judge a clear trunk.** The birch photo's base is cropped
(`base_cropped`), so its height bands do not start at the ground, and a tree with a
clear trunk scores worse than it looks. Trust the profile error for this photo only
above the lowest band or two.

Still open:
- **DBH in the cohort is low** (0.41 m at 90 years against 0.55): it carries fewer tips
  than the open-grown tree.
- **The fine twig haze** of the photo does not show in skeleton renders. The twig
  layer itself is still sparse.
- **The oak has not been tried with categories.**

## 40. Arching limbs (2026-11-29)

By eye (the user's review of section 39), the main limbs ran straight out of the trunk
at 35-45 degrees like arrows. The photo's limbs change direction along their length.
The cause: every internode is pulled toward one fixed set point, so a limb settles
onto a straight line. Two settings were added, both off by default:
- **`shoot_wander`:** each season's shoot sets off askew of its axis by a seeded,
  Rayleigh-distributed angle (degrees). With axis categories the trunk is spared.
  - At 15-25 degrees on its own, limbs curl and wandering shoots turn into shade. The
    crown shrinks and the limbs look like corkscrews (`out/sweeps/birch_e1`).
  - More droop (`wood_set` 0.4) or a weaker upward pull did not give smooth arches.
- **`axis_angle_rate`:** a branch or twig's set point sinks from its `axis_angle` by
  this many degrees per season of the axis's age, up to 150. The gravitropic set point
  changes with development (Digby and Firn 1995). Newer growth aims lower, so a limb
  rises from the trunk and then arches over and down, as in the weeping birch.
  - 2-2.5 degrees a season gives the photo's arches.
  - 3-4 flattens them into umbrella spokes (`out/sweeps/birch_e2`).

Adopted for the birch:
- limbs start at 40 degrees, sinking 2.5 a season
- a 4 degree wander

| birch, 5 seeds | h90 (m) | DBH90 (m) | w90 (m) | lead90 | t25 / t50 at 90 y | clear trunk 90 (m) |
|---|---|---|---|---|---|---|
| open field | 23.9 | 0.53 | 13.0 | 0.67 | 0.88 / 0.62 | 3.0 |
| `--scene cohort` | 23.8 | 0.40 | 9.7 | 0.79 | 0.95 / 0.85 | 9.2 |

Sizes are much as in section 39. The change is in how the limbs look.

Still open:
- **The twig haze:** the photo's crown is full of fine twigs, and the renders show
  mostly the main limbs.
- **DBH in the cohort is low** (0.40 m at 90 years).
- **The oak has not been tried with categories.**

## 41. A fine twig layer and a pill-shaped crown (2026-11-29)

By eye (the user's review of section 40), three problems remained:
- the crown was triangular, like a pine, where the photo's is pill-shaped
- limbs drooped but still ran nearly straight
- the whole layer of fine thin branches beyond the main skeleton was missing

**High-resolution renders** (`size` 16 side and front views of single trees,
about 1800 px) showed the missing layer was real, not a rendering loss. The skeleton
keeps all 178 m of live wood, and `max_order` drops nothing. The 90-year tree simply
had about 2,700 live nodes. More lateral buds per shoot did not help, so
`axis_lateral_buds` was added (lateral buds per category) and left unset: limb and
twig shoots are only 2-3 internodes long, so every node already had a bud. The limit
was light. Every leaf site darkens its light cell by `shadow_a`, so a dense twig layer
shades itself and is shed. Birch has small leaves and an airy crown, so the birch now
uses `shadow_a` 0.03 (oak 0.1016). At that value the 90-year tree carries 17-21
thousand live nodes.

With the extra tips the pipe model made the wood far too thick (DBH 0.8 m). A birch's
current-year shoot is thin, so `tip_radius` was cut to 3 mm. That brought DBH to 0.55 m.

**For the pill shape,** limbs now grow fast for a short time: 6 internodes a season
for 8 seasons, then their tips grow on as twigs. Every limb older than about 8 years
is then about the same length, and only the top tenth of the crown, still young,
narrows. Before, limbs grew for 24 years, so the oldest, lowest limbs were the longest:
a triangle.

The other adopted changes:
- **Twigs set to hang:** set point 160 degrees.
- **Twigs live longer:** they stop after 15 years.
- **Gentler shedding:** threshold 0.25.
- **More wander:** 12 degrees on limb shoots.

The limbs now bend from year to year without curling. The set point that sinks with
age keeps them arching over.

| birch, 5 seeds | h90 (m) | DBH90 (m) | w90 (m) | lead90 | t25 / t50 at 90 y | clear trunk 90 (m) | live nodes 90 |
|---|---|---|---|---|---|---|---|
| section 40, cohort | 23.8 | 0.40 | 9.7 | 0.79 | 0.95 / 0.85 | 9.2 | about 2,700 |
| now, cohort | 23.7 | 0.55 | 8.3 | 0.82 | 0.96 / 0.83 | 8.2 | about 18,000 |
| now, open field | 24.1 | 0.71 | 10.5 | 0.82 | 0.90 / 0.71 | 4.7 | about 28,000 |
| photo / targets | 20-27 | 0.55 | about 8.2 | 1 | about 1.0 / 0.75 | about 0.3 h | |

Still open, by eye:
- **The twigs stand out like bristles** rather than hanging in long sprays. They are
  too short and light to droop under their own weight.
- **The open-field tree's low limbs sweep down to the ground.** That is plausible for
  an open-grown birch, but it is not the photo.
- **The oak has not been tried with categories.**

## 42. Long hanging twigs (2026-11-30)

High-resolution renders at 90 years showed the twig layer of section 41 as bristles:
twigs a few internodes long, sticking out from the limbs. The photo's birch hangs
long, thin whips along each limb. Birch, cohort scene, seeds 42, 3, 17, 5 and 23
unless noted.

### Why the twigs were short

`bud_sweep.py` and an `inspect` trace at 50, 70 and 89 years:
- **Twig tips were starved.** Their median share was 0.3 internodes a season, so only
  12% grew at all.
- **Young limb tips were flooded:** 17 to 31 internodes' worth against a cap of 6. The
  excess was lost, as the review of section 37 found.
- **Stopped twigs still drew a share.** A twig past `axis_twig_years` cannot grow, but
  Borchert-Honda sharing gave it resource anyway.

Raising the twig cap alone made the crown wide (12.8-14 m against 8.2 m): twigs
reached outward instead of hanging. A twig turns toward its 160-degree set point by
only about 14 degrees an internode at `tropism` 0.25, so twigs branched into more
twigs and spread for years before they turned down. A stronger twig sink only took
resource from the limbs (zero-sum sharing): width fell to 4.4-4.9 m.

### What was built

All opt-in:
- **A stopped twig tip takes no share** (always, with `axis_twig_years`). This is
  accounting, not a setting. It changed the section 41 birch little: width at 90 years
  8.2 to 8.7 m, the rest within a few percent.
- **A set point beyond 150 degrees is kept:** the sinking set point (`axis_angle_rate`)
  is capped at 150 degrees, which had pulled the twigs' 160 up to 150.
- **`axis_tropism`:** tropism per category. Birch twigs at 1.5 turn at once to their set
  point and hang, so a longer twig adds length downward, not width.
- **`axis_old_max_shoot`:** an old limb's own tip grows at its own rate instead of the
  twig's, so twigs can grow long while old limbs extend slowly.
- **`axis_upright_trunk`:** the trunk does not sag under its crown (posture control: a
  stem's reaction wood rights it, Moulia and Almeras). Without it, heavy hanging twigs
  on one side bent a young stem over until its crown lay in the dark, and the tree died
  (seed 3: height fell from 10 m at 27 years to 3.6 m while it was still growing).
- **`axis_twig_break`:** the chance a twig node gets a lateral bud, for less branched
  whips.
- **`allocation = "demand"`:** Borchert-Honda sharing limited by demand. No sink takes
  more than it can grow, and what a full sink leaves is shared again at its fork.

### Results

Demand sharing grows the longest sprays: curtains of whips 1-1.5 m long. But the
resource it frees (about 60%, section 37) all becomes wood:
- **Crown width:** 23-25 m at first.
- **With less resource and slower old limbs:** 37,000-60,000 live nodes, a weeping mop
  with few thick limbs that climb and then hook over like a candelabra. The photo has
  many limbs along the trunk, with whips all along them.
- **Twig sparsity backfires:** `axis_twig_break` raised the node count. Long unbranched
  whips each keep growing.

Not adopted. It needs its own recalibration.

Ordinary sharing with hanging twigs keeps section 41's framework and hangs whips
0.5-1 m long along the whole length of every limb. That is adopted:
- `axis_tropism` [0.25, 0.25, 1.5]
- `axis_max_shoot` [5, 6, 8]
- `axis_old_max_shoot` 2, the old twig cap, so old limbs grow as before
- `axis_upright_trunk` true
- `tip_radius` 3.4 mm, restoring DBH

| birch, 5 seeds | h90 (m) | DBH50 / DBH90 (m) | w90 (m) | lead90 | t25 / t50 at 90 y | clear trunk 90 (m) | live nodes 90 |
|---|---|---|---|---|---|---|---|
| section 41 settings, this code, cohort | 23.9 | 0.30 / 0.56 | 9.2 | 0.84 | 0.96 / 0.82 | 6.7 | about 18,000 |
| now, cohort | 23.9 | 0.30 / 0.58 | 7.6 | 0.85 | 0.96 / 0.91 | 9.0 | 16,000-20,000 |
| now, open field | 23.9 | 0.46 / 0.85 | 10.6 | 0.90 | 0.91 / 0.68 | 3.3 | 40,000-51,000 |
| photo / targets | 20-27 | 0.40 / 0.55 | about 8.2 | 1 | about 1.0 / 0.75 | about 0.3 h | |

Still open, by eye:
- **Whips 0.5-1 m long:** the photo's look about 1-2 m and hairline thin. The render
  draws a shoot no thinner than its line width, so twigs look heavier than they are.
- **The open-field tree is dense:** about 45,000 live nodes, with whips hanging from its
  low limbs. DBH 0.85 m is high.
- **Crown openness is lower** (0.22 against 0.37): the hanging twigs fill the outline.
- **Demand sharing** is the route to longer sprays if it can be recalibrated.

## 43. Measuring the photo by rank (2026-11-30)

By eye, the section 42 birch looked much worse than section 41's, though its summary
numbers (height, DBH, width, leader) were as good. Those numbers do not see branch
shape, so the photo is now measured rank by rank, and the trees are measured the same
way. The birch's settings are back to section 41's (a34ad52). The section 42 options
stay in the code, unset.

### Tools

- **`scripts/branch_trace.py`** traces an image of a bare tree in two layers:
  - **Structure:** wood at least 3 px wide and darker than 170, plus the trunk's pale
    bark. It is skeletonised into a hierarchy: at each fork the widest child goes on,
    and the others start an axis one rank down.
  - **Fine twigs:** the thinner wood darker than 215, cut into segments at junctions.
    Each segment is measured for length, angle from vertical and height.
  - **Drawn limbs (`--limbs`):** on a real photo the automatic hierarchy is unreliable.
    Crossing twigs make false junctions, and the white bark drops out. So the trunk
    and major limbs are drawn by hand as waypoints, kept in `reference_local/` with
    the photo. Each limb is snapped to the darkest path between its waypoints. The
    trunk is re-centred row by row on its bark.
  - **Per limb:** origin height, length, reach, start and end angles, tortuosity
    (length / chord), turning (heading change per 0.02 h), and width just past the
    junction against the trunk's width.
- **`scripts/branch_compare.py`** grows trees and measures them the same way:
  - **The render:** each tree is drawn side on at the photo's scale, every segment at
    its real diameter, anti-aliased, so a twig thinner than a pixel is a faint line.
  - **Automatic layers:** the render goes through the same structure and fine-twig
    layers as the photo.
  - **Trunk and limbs:** these come from the model itself. The trunk is the stem as the
    eye follows it, and the limbs are the branches leaving it, at least 0.05 h long.

### The photo against the section 41 and 42 birch

Cohort scene, 90 years, seeds 42, 3 and 17 (mean):

| measure | photo | section 41 | section 42 |
|---|---|---|---|
| major limbs (at least 0.05 h) | 16 (drawn; a lower bound) | 37 | 38 |
| lowest major limb (h) | 0.12 | 0.33 | 0.36 |
| major limb start angle from vertical (deg) | 57 | 24 | 26 |
| major limb end angle (deg) | 96 | 105 | 164 |
| major limb reach from the trunk (h) | 0.11 | 0.057 | 0.052 |
| major limb length (h) | 0.17 | 0.14 | 0.14 |
| major limb width / trunk width | 0.17 | 0.38 | 0.37 |
| major limb tortuosity | 1.23 | 1.28 | 2.03 |
| major limb turning (deg per 0.02 h) | 18 | 19 | 28 |
| trunk width at 0.7 h / base | 0.40 | 0.56 | 0.55 |
| fine twig length (h) | 10.3 | 2.0 | 0.7 |
| fine twig share within 30 deg of vertical | 0.44 | 0.17 | 0.84 |
| fine twig share within 30 deg of level | 0.29 | 0.57 | 0.03 |

The table explains what the eye saw:
- **Section 42's limbs hook straight down at the end** (end angle 164), and they are
  twice as crooked.
- **Section 42's twigs hang plumb:** 84% of their length is within 30 degrees of
  vertical. In the photo the twigs hang at mixed angles.

Both settings share bigger errors:
- **Limbs leave the trunk too steeply:** 24 degrees from vertical against 57.
- **Limbs reach half as far.**
- **Limbs are twice as thick for the trunk.** Under the pipe model a limb carrying a
  share f of the tips has a width ratio of f^(1/n). The photo's 0.17, with about 30
  limbs, points to n near 2 (da Vinci's rule) rather than the birch's 2.8.
- **There are too many limbs.**
- **The fine twig layer is about a fifth of the photo's.**

### Caveats

- **The photo's base is cut off,** so heights are fractions of the visible height. The
  lowest limb is the most affected.
- **The photo's limbs were drawn by hand.** Some upper-crown limbs may be missed, so
  its limb count is a lower bound.
- **Renders have no blur or sharpening,** so fine-twig lengths compare in kind more
  than in amount.
- **The photo's trunk width profile is noisy** where limbs join.

## 44. Tuning the birch against the photo's measures (2026-11-30)

The birch was tuned with `scripts/branch_compare.py` (section 43) on seeds 42, 3,
17, 5 and 23 at 90 years. A score averages each measure's error against the photo.
It is a guide only: every candidate was also checked by eye on all five seeds. The
photo's limbs were drawn by hand, the most visible ones, so each tree's limb measures
now use its longest limbs, as many as the photo has. Limbs are followed only as far as
their wood is visible (1.5 px).

### What moved it

- **Thinner limbs: Pressler's-law wood (`radii.ring_area`).** With the pipe exponent
  at 2.8, a limb was 0.38 of the trunk's width against the photo's 0.17. Each
  tip-year now adds a fixed area of wood, which is area-preserving at a fork, while
  twigs keep their own `tip_radius`.
  - **Exponent 2 alone did not work.** It made the trunk four times too thick, and the
    `tip_radius` that fixed that (0.5 mm) killed the seedling: thin wood sags.
  - **The thinner wood needs `axis_upright_trunk`,** or the trunk sags over.
- **Wide limb angles:** set point 50 degrees, sinking 1.5 degrees a season.
  - **Branching angle:** 60 degrees.
  - **Pull toward the set point:** 0.15.
  - **Result:** upper limbs leave the trunk at 47 degrees and lower ones at 68
    (photo: 50 and 82). Before, every limb left at about 24.
- **Fewer limbs:** `axis_branch_break` 0.45, about 20 limbs of 0.05 h or more.
- **Old limbs stop sagging: `droop_load = "added"` (Fournier et al. 1991), at 0.3.**
  - **Only the load gained each season bends the wood,** because each ring locks the
    shape in.
  - **Under the total load,** the thin low limbs sagged further every year and plunged
    to the ground.
  - **Capping the sinking set point did nothing:** the plunge was sag.
- **Twigs at mixed angles:** `axis_tropism` [0.15, 0.15, 0.4]. Of the fine twig
  length, 44% is within 30 degrees of vertical and 28% within 30 of level (photo: 44%
  and 29%). At 1.5 (section 42) they hung plumb; at 0.15 they lay level.
- **A stem that can stand: `radii.buckling_safety` (new).**
  - **The problem:** foliage-driven wood made a 20-year birch 9.6 m tall on a 2 cm stem,
    because a young tree has few tips.
  - **The rule:** the stem is now at least as thick as a column that stands under its
    own weight with a margin over Greenhill's buckling height. That is
    d = (s h / (0.792 (E / rho g))^(1/3))^1.5, with h the stem above that point:
    elastic similarity (McMahon 1973).
  - **The stem:** followed from the root into the child reaching highest.
  - **At s = 2.3:** DBH is 0.13, 0.4 and 0.6 m at 20, 50 and 90 years (targets 0.20,
    0.40 and 0.55).
- **Open field instead of the cohort.** Neighbours cleared the trunk to 0.3-0.4 h and
  thinned the fine twigs. In the open field the lowest limb is at 0.18 h. The photo's
  base is cut off, so its 0.12 h of visible height is likely about 0.2 h of the full
  height.

### Results

Five seeds, 90 years, open field:

| measure | photo | section 41 settings | now |
|---|---|---|---|
| major limbs (at least 0.05 h) | 16 (drawn; a lower bound) | 40 | 20 |
| lowest major limb (h) | 0.12 (visible height) | 0.06 | 0.18 |
| limb start angle, lower / upper limbs (deg) | 82 / 50 | 23 / 28 | 68 / 47 |
| limb end angle (deg) | 96 | 138 | 87 |
| limb length / reach (h) | 0.17 / 0.11 | 0.23 / 0.13 | 0.15 / 0.09 |
| limb width / trunk width | 0.17 | 0.32 | 0.26 |
| limb tortuosity | 1.23 | 1.38 | 1.22 |
| trunk width / height | 0.020 | 0.028 | 0.024 |
| fine twig length (h) | 10.3 | 3.3 | 6.8 |
| fine twigs within 30 deg of vertical / of level | 0.44 / 0.29 | 0.29 / 0.46 | 0.44 / 0.28 |
| height, DBH (m) | | 24.0, 0.72 | 24.0, 0.58 |
| score | 0 | 1.16 | 0.32 |

Still open, by eye:
- **The upper crown is a narrow spire.** The photo's upper limbs climb long and wide.
- **Limbs sit in tiers whose ends hook down a little.**
- **On some seeds the lowest limbs reach the ground.**
- **Limbs are still thicker than the photo's,** and the trunk tapers more (0.32 of its
  base width at 0.7 h against 0.40).
- **The fine twig layer is two thirds of the photo's.**
- **The oak is unchanged.** `buckling_safety` and `ring_area` are opt-in, so it grows
  as before.

## 45. Birch: one arch instead of an S (2026-11-30)

By eye, section 44's limbs became wobbly S-curves: they left the trunk, rose, then
arched over and plunged. The limbs under the section 41 settings had the better shape,
though the new trunks and twigs were better.

### Measures of limb shape

Added to `scripts/branch_trace.py` and `scripts/branch_compare.py`, from headings every
0.03 h along each limb (angle from vertical):
- **Turning up and turning down:** the summed decreases and increases of that angle. An
  arch turns one way; an S-curve turns both.
- **Share of S-curves:** limbs turning more than 25 degrees each way.
- **Drop below the peak:** how far the tip lies below the limb's highest point (h).

The photo's limbs rise almost to their tips: they drop 0.006 h below their peak, and a
quarter turn both ways (some of that is the hand-drawn trace's wobble). Section 44's
limbs: 61% S-curves, dropping 0.036 h.

### The cause and the change

- **Young limbs sagged, then turned back up.** With `wood_set` 0.3 a young limb's thin
  base sagged under each season's new load. Its later shoots aimed back up at the set
  point, then sagged in turn.
- **The set point was steeper than the branching angle,** 50 against 60 degrees, so
  each limb also bent upward just after leaving the trunk.
- **Shoot wander of 12 degrees a season** added wobble on top.

Adopted:
- `wood_set` 0.3 to 0.15
- `axis_angle` for limbs 50 to 70
- `branching_angle` 60 to 65
- `shoot_wander` 12 to 6

### Results

Five seeds, 90 years, open field:

| measure | photo | section 44 | now |
|---|---|---|---|
| limb start angle (deg) | 57 | 57 | 55 |
| limb end angle (deg) | 96 | 87 | 76 |
| limb turning up / down (deg) | 23 / 24 | 39 / 76 | 17 / 28 |
| limbs turning both ways (S) | 0.25 | 0.61 | 0.34 |
| drop below the peak (h) | 0.006 | 0.036 | 0.002 |
| limb reach (h) | 0.11 | 0.09 | 0.12 |
| fine twig length (h) | 10.3 | 6.8 | 8.0 |
| score (with the shape measures) | 0 | 0.50 | 0.43 |

Height (23.8 m) and DBH (0.58 m) are unchanged.

Still open:
- **The lowest, oldest limbs still hump and hook.**
- **The upper crown is short-limbed and spire-like.**
- **The lower limbs leave at 55 degrees** against the photo's 82.

## 46. Birch: angular kinks along the limbs (2026-11-30)

Section 45 misread the feedback. The problem was the large swooping S-curves, not
small-scale angularity. The photo's limbs follow one broad arch but bend in short,
angular steps at irregular intervals: some stretches nearly straight, others kinked.
Section 45 kept the arch and lost the kinks.

### Measuring kinks

`scripts/branch_trace.py` and `scripts/branch_compare.py` now measure the heading
change between successive 0.01 h chords along each limb (an arch turns only a few
degrees per chord). Each limb gets a median, a 90th percentile, and the share of
chords turning more than 15 degrees.

The photo's limbs are 8-connected pixel paths snapped between hand-placed waypoints,
and pixel stair-steps add turning of their own. So each model limb is traced the
same way: waypoints every 0.04 h (the photo's spacing) are snapped through the
model's own render. Smooth model limbs then measure 9 degrees, which is the floor
for this measure. The photo's limbs measure 12.6.

### Two causes, two changes

- **The skeleton was smoothed after growth.** `refinement.smoothing` (0.6, four
  Laplacian passes) was written for space colonisation, whose shoots zig-zag between
  attractors. It rounded off every corner the bud model grew. It is now 0 for the
  birch.
- **`buds.shoot_kink` (new).** Each season's shoot sets off askew by a Rayleigh
  angle, as with `shoot_wander`. The difference is that the next season's shoot sets
  off from the axis's course, not from the askew shoot, so the kinks do not
  accumulate into drift.
  - The course is steered by light and tropism alongside the shoot.
  - With `shoot_kink_alternate` the kinks go left and right in turn, in the plane of
    the axis's azimuth. This is a sympodial zigzag, as when each season's shoot
    grows from the last season's uppermost bud.
  - Rayleigh sizes and varying shoot lengths make the kinks large in some seasons
    and slight in others, at irregular spacing.
  - The trunk is spared.
  - `shoot_wander` drifts because each season's offset carries on: at 12 degrees
    that drift made section 44's S-curves.

Adopted for the birch:
- `shoot_kink` 18, alternating sides
- `refinement.smoothing` 0

### Results

Five seeds, 90 years, open field:

| measure | photo | section 45 | now |
|---|---|---|---|
| limb kink per 0.01 h, median (deg) | 12.6 | 9.2 | 12.8 |
| limb kink, 90th percentile (deg) | 30.3 | 22.5 | 32.1 |
| chords turning over 15 deg | 0.40 | 0.26 | 0.41 |
| limb start / end angle (deg) | 57 / 96 | 55 / 76 | 54 / 77 |
| drop below the peak (h) | 0.006 | 0.002 | 0.003 |
| score | 0 | 0.52 | 0.36 |

The share of limbs turning both ways (0.43) rose because the 0.03 h turning measure
also picks up kinks. The drop below the peak, which marks a swooping S, stays small.

A test checks that kinks raise the turn between successive limb internodes while the
limbs stay straighter overall than under the same amount of wander.

## 47. Birch: a full upper crown instead of a spire (2026-11-30)

### Measures

Added:
- **Crown width by height:** the wood's width (2nd to 98th percentile across) in
  each tenth of the height.
- **Length, reach and rise by limb position:** the lower and upper halves of the
  limbs, by origin height.

The photo's crown is a pill. It is 0.28 to 0.30 h wide from 0.3 h to 0.9 h, and
0.19 h in the top tenth. Its upper limbs are the longest (0.17 h) and climb 0.10 h.
The model was a cone: 0.36, 0.28, 0.21 and 0.09 h wide at 0.3, 0.5, 0.7 and 0.9 h,
with upper limbs 0.13 h long that climbed 0.06 h. Crown width at the four heights is
now in the score.

The S-curve measure now uses headings every 0.06 h. At 0.03 h it summed the section
46 kinks, so long kinked limbs counted as S-curves.

### The cause: the height limit shortened every shoot

With axis categories, `max_height` scales each bud's shoot by 1 - y / max_height, by
its own height. At 20 m on a 28 m limit, a limb's shoots grew 29% as long as at the
base. Upper limbs, which grow while the tree is near its limit, stayed short.

`buds.axis_height_limit` (new) scales that factor by category (trunk, branch, twig).
At [1, 0.5, 1] the leader slows as before, the limbs only half as much, and twigs as
before.

The longer upper limbs then arched over and drooped: a limb's set point sank 1.5
degrees a season, so a limb that grew longer ended aiming below level. Changes:
- `axis_angle_rate` 1.5 to 0.5
- `wood_set` 0.15 to 0.1

### Results

Five seeds, 90 years, open field:

| measure | photo | section 46 | now |
|---|---|---|---|
| crown width at 0.3 / 0.5 / 0.7 / 0.9 h (h) | 0.30 / 0.29 / 0.28 / 0.19 | 0.36 / 0.28 / 0.21 / 0.09 | 0.23 / 0.25 / 0.27 / 0.16 |
| upper limbs' length / rise (h) | 0.17 / 0.10 | 0.13 / 0.06 | 0.16 / 0.06 |
| limb end angle (deg) | 96 | 77 | 58 |
| limbs turning both ways (S, 0.06 h chords) | 0 | 0.13 | 0.10 |
| major limbs | 16 | 21 | 26 |
| height, DBH (m) | | 23.9, 0.58 | 24.5, 0.60 |
| score | 0 | 0.43 | 0.46 |

The score is a little worse, but by eye the upper crown is much closer: full and
rounded, with climbing limbs. The crown widths improved most. The losses:
- **Limb ends:** they end steeper (58 against 96 degrees). The photo's ends turn out
  and down, most of all on the lower limbs.
- **More limbs.**
- **The low crown is narrower** (0.23 against 0.30 h at 0.3 h).

## 48. Birch: fewer, wider low limbs (2026-11-30)

Section 47 left 26 major limbs (photo 16) and a low crown 0.23 h wide at 0.3 h
(photo 0.30).

### Tried

- **More light steering** (`light_weight` 0.25 and 0.4): limbs turned steeper, not
  wider. In the open field the light comes from above.
- **Reaction wood toward a sinking set point.** This was a trial option: reaction
  wood pulled each limb's wood toward the limb's set point at its present age, not
  the way it grew (Digby and Firn's changing set point, applied to old wood as well
  as new shoots). It did level the old low limbs: they left the trunk at 73 to 86
  degrees against the photo's 82. But only strong reaction (2 to 3 per metre) could
  turn their thick bases, and that straightened every limb into a stiff rod in
  regular tiers. The crown also narrowed. Removed.

### Adopted

`axis_branch_break` 0.45 to 0.3: 30% of trunk nodes get a lateral bud. Fewer limbs
share the crown, and each grows longer and wider.

| measure | photo | section 47 | now |
|---|---|---|---|
| major limbs | 16 | 26 | 15 |
| crown width at 0.3 / 0.5 / 0.7 / 0.9 h (h) | 0.30 / 0.29 / 0.28 / 0.19 | 0.23 / 0.25 / 0.27 / 0.16 | 0.30 / 0.26 / 0.22 / 0.16 |
| lower / upper limbs' start angle (deg) | 82 / 50 | 51 / 50 | 49 / 46 |
| limb width / trunk width | 0.17 | 0.27 | 0.30 |
| limb kinks over 15 deg (share) | 0.40 | 0.41 | 0.35 |
| score | 0 | 0.46 | 0.49 |

The score is a little worse. The limb count and the low crown improved. The losses:
- **The crown at 0.7 h is narrower again,** since there are fewer upper limbs too.
- **Each limb is thicker against the trunk.**
- **Limbs show slightly fewer kinks.**

By eye, the crown reads more like the photo, with fewer and longer limbs. The old
low limbs still leave the trunk at 49 degrees against the photo's near-level 82.

## 49. Birch: no long limbs low on the trunk (2026-11-30)

By eye, section 48's 15 limbs were a step back: the 26-limb crown of section 47 was
better. What looked wrong there were the few very long limbs from low on the trunk,
which hang toward the ground. Section 48 is undone (`axis_branch_break` back up), and
those limbs are dealt with directly.

### What the long low limbs are

`branch_compare.py` now keeps every drawn limb's start height and length, and
reports the longest limb leaving the trunk below 0.15 h. With section 47's settings,
four of five seeds have a limb from below 0.2 h that is 0.17 to 0.30 h long. The
photo's limbs that low are 0.04 to 0.09 long. Its longest limbs start at 0.26 to
0.5 h.

All of them started before the tree was about 9 years old, under about 4.6 m.
Shedding cannot remove them. Per leaf they are better lit than the mid crown (about
0.95 against 0.7, seed 5 at 60 and 90 years), since in the open field they see the
side sky. This is why section 38's stricter shedding barely thinned the limbs.

### Adopted: weak limbs on a young trunk

`axis_juvenile_years` (new, default 0 = off): a new limb's vigour, which multiplies
its sink strength, is the trunk's age over this, up to 1. The limbs a young trunk
makes are weak, and a tree's laterals gain vigour as it ages. This is sequential
differentiation in the AMAP architectural models (Barthelemy and Caraglio 2007).
The weak early limbs draw little, stay short and are shed in time. It multiplies
`axis_vigour_spread`'s drawn vigour when both are on.

The birch takes 15 years, with `axis_branch_break` 0.5 to keep the limb count.
Five seeds at 90 years, open field:

| measure | photo | section 47 | 10 y | 15 y | 20 y | 15 y, break 0.5 (adopted) |
|---|---|---|---|---|---|---|
| major limbs | 16 | 26.4 | 24.8 | 22.2 | 17.4 | 24.8 |
| lowest major limb (h) | 0.12 | 0.12 | 0.22 | 0.28 | 0.39 | 0.28 |
| longest limb below 0.15 h (h) | 0.09 | 0.14 | 0.04 | 0 | 0 | 0 |
| crown width at 0.3 / 0.5 / 0.7 / 0.9 h (h) | 0.30 / 0.29 / 0.28 / 0.19 | 0.23 / 0.25 / 0.27 / 0.16 | 0.31 / 0.32 / 0.20 / 0.16 | 0.23 / 0.32 / 0.30 / 0.19 | 0.19 / 0.19 / 0.18 / 0.18 | 0.28 / 0.29 / 0.25 / 0.17 |
| limb kinks over 15 deg (share) | 0.40 | 0.39 | 0.42 | 0.40 | 0.40 | 0.39 |
| score | 0 | 0.46 | 0.50 | 0.46 | 0.68 | 0.45 |

At 10 years some long, sparse limbs remain near 0.2 h. At 20 the lower half of the
crown is bare. `axis_branch_break` 0.55 (28 limbs) gave a fuller crown, but fewer
kinks (0.35).

Still open:
- **The clear lower trunk is now too high:** the lowest limb starts at 0.28 h against
  the photo's 0.12. The photo's lowest limbs are short stubs, and the model sheds
  its weak ones outright.
- **A few thin, sparse limbs** remain around 0.25 h on some seeds.
- **Limb ends are too steep** (median 52 degrees against 96), and the low limbs
  leave the trunk too steeply (51 against 82).
- **Limbs are too thick against the trunk** (0.27 against 0.17).

## 50. Birch: short low limbs instead of a bare lower trunk (2026-11-30)

Section 49 left the lowest limb at 0.28 h. The photo has short limbs lower down:
0.04 and 0.09 h long at 0.12 and 0.17 h, and one 0.18 h long at 0.20 h.

### Why section 49 left no low limbs

They were not shed. On seed 42 all eight limbs below 6 m are alive at 90 years, but
each stalled within a few seasons of starting, at 2 to 24 internodes. That is too
small and thin to draw. Weak limbs gather little light, so they get little resource
and stay small. Vigour behaves like a switch: a limb with vigour 0.6 grew 8
internodes in 80 years, while one with 0.8 grew 71.

### Tried

`axis_juvenile_floor` (new, default 0): the vigour a limb on a newly started trunk
has, rising to 1 at `axis_juvenile_years`. At 0.3 and 0.5 the low limbs still
stalled. The lowest drawn limb only moved down to about 0.2 h, and some long ones
returned (up to 0.29 h). It is kept as an option, unused.

### Adopted: short-lived limbs on a young trunk

`axis_juvenile_effect` (new): "vigour" (as in section 49) or "span". With "span" a
young trunk's limbs keep full vigour but grow for fewer years: the limb's
`axis_branch_years` and `axis_twig_years` are scaled by the trunk's age at the time
over `axis_juvenile_years`. They grow and thicken for a few seasons, as real limbs
do, then stop. This is the same sequential differentiation, read as short-lived
early laterals rather than weak ones.

The birch takes "span" with 25 years. Five seeds at 90 years, open field:

| measure | photo | section 49 | span, 15 y | span, 25 y (adopted) | span, 25 y, break 0.45 |
|---|---|---|---|---|---|
| major limbs | 16 | 24.8 | 29.6 | 26.2 | 27.0 |
| lowest major limb (h) | 0.12 | 0.28 | 0.20 | 0.26 | 0.25 |
| longest limb below 0.15 h (h) | 0.09 | 0 | 0.05 | 0.09 | 0.07 |
| crown width at 0.3 / 0.5 / 0.7 / 0.9 h (h) | 0.30 / 0.29 / 0.28 / 0.19 | 0.28 / 0.29 / 0.25 / 0.17 | 0.28 / 0.32 / 0.29 / 0.19 | 0.24 / 0.31 / 0.31 / 0.18 | 0.23 / 0.31 / 0.29 / 0.19 |
| limb kinks over 15 deg (share) | 0.40 | 0.39 | 0.46 | 0.45 | 0.41 |
| score | 0 | 0.45 | 0.48 | 0.47 | 0.46 |

The lowest major limb counts only limbs 0.05 h or longer. The short low limbs
measure 0.07 to 0.12 h long between 0.08 and 0.17 h, in four or five seeds. At 15
years one seed grows long low limbs again.

Still open:
- **The low limbs are bushier than the photo's,** tufts of hanging twigs rather
  than bare stubs. The photo's lowest two look dead.
- **Limb ends are too steep,** and the low limbs leave the trunk too steeply.
- **Limbs are too thick against the trunk.**

## 51. Oak: limbs drawn on the winter photo, and limb types tried (2026-11-30)

Back to the oak, last tuned in section 31. On five seeds (42, 1, 3, 7, 17) it forks
near the ground into a broom of upright limbs at 80 years. At 200 years the crown is
about 1.6 times as wide as tall, with limbs on the ground. Clear goals come first, so
the winter photo is now measured as the birch's was (section 43).

### The photo

`reference/quercus_robur_winter.jpg` is 387 x 516 px, with a grey sky and trees, a
fence and snow behind the lower crown. `reference/quercus_robur_winter_clean.png` is
the tracing copy:
- **Sky:** divided by its local brightness (a 25 px maximum, smoothed), so it is
  white.
- **Background:** blanked below the crown, except the trunk's bark and the oak's own
  low limbs. The trees behind on the right are blanked too.
- **Scale:** 2.8 times larger (1083 x 1444), so the tracer's pixel settings, tuned on
  the birch photo, apply.

`reference/quercus_robur_winter_limbs.json` holds the hand-placed trunk and limbs.
Only limbs leaving the trunk are drawn, as the model's are measured, so the right
stem's own limbs are not. The trunk follows the central stem to the top. It is
snapped to the darkest path like the limbs (new `trunk_snap`): the birch's
pale-bark tracing does not suit a dark trunk in a dense crown.
`branch_compare.py` now renders as wide as the photo, not the birch's fixed 835 px.

| goal (photo) | value |
|---|---|
| drawn limbs (a lower bound) | 10, from 0.14 h up |
| limb length, median / upper quartile (h) | 0.31 / 0.48 |
| lower / upper limbs' start angle (deg from vertical) | 85 / 68 |
| limb end angle (deg) | 46 |
| crown width at 0.3 / 0.5 / 0.7 / 0.9 h (h) | 0.49 / 0.72 / 0.66 / 0.21 |
| trunk width at 0.5 / 0.7 h, of the base | 0.58 / 0.49 |

Caveats:
- **Limb width and kinks are not reliable here.** At 2.8 times enlargement the snapped
  paths step in large pixels, and the limbs are 2 to 6 px wide in the original.
- **The right lower crown is partly blanked** with the trees behind it.
- **The fine-twig measures** suffer from the photo's resolution.

### Limb types on the oak (trial, not adopted)

The birch's axis categories with the oak's own settings gave a bare pole: every limb
was shed. Internode shedding judges limbs on light per internode. The birch moved to
exposure shedding with axis categories (section 38), and so does this trial.

The limbs a young trunk grows were still a problem. Under "span" (section 50) their
tips stopped, but their twigs went on budding new twigs. In the open field they grew
into a skirt of up to 31,000 shoots on three seeds of five. A third
`axis_juvenile_effect`, "life", fixes it:
- **The whole limb stops:** when a young-trunk limb's growing years are up, its
  twigs stop with it and lose their buds.
- **It is then shed:** with this mode, wood with no leaves or buds left is shed.
- **Dating:** the limb's youth is dated by the season the trunk node bearing it grew,
  so a low bud that breaks late still makes a short-lived limb.

These rules apply only under "life". The birch's "span" setting is unchanged, and
gives the same five trees as before (score 0.468).

The closest trial, at 80 years, uses these settings:
- `axis_sink` [1, 0.8, 0.2], `axis_angle` [0, 60, 80], `axis_max_shoot` [4, 4, 2]
- `axis_branch_years` 80, `axis_twig_years` 10, `axis_branch_break` 0.4
- `axis_upright_trunk`, exposure shedding
- `axis_juvenile_effect` "life", `axis_juvenile_years` 20

| 80 years, five seeds | photo | oak now | limb-type trial |
|---|---|---|---|
| major limbs | 10 | 15 | 22 |
| lowest major limb (h) | 0.14 | 0.04 | 0.26 |
| longest limb below 0.15 h (h) | 0.19 | 0.86 | 0 |
| limb start angle, lower / upper (deg) | 85 / 68 | 27 / 28 | 28 / 29 |
| limb end angle (deg) | 46 | 24 | 13 |
| crown width at 0.3 / 0.5 / 0.7 / 0.9 h (h) | 0.49 / 0.72 / 0.66 / 0.21 | 0.55 / 0.60 / 0.56 / 0.17 | 0.14 / 0.30 / 0.47 / 0.48 |
| height (m) / DBH (m) | - | 20.3 / 0.60 | 22.5 / 0.57 |
| score | 0 | 1.52 | 2.24 |

The trial gives every seed a clear trunk and its own limbs, but the crown is a narrow
V. Its limbs leave the trunk at about 28 degrees against the photo's 68 to 85, and
end nearly vertical. That is the next goal: limbs that leave wide and spread.

The right stem's own big limbs were then drawn too, as `sublimbs` in the limbs file
(each names the limb it leaves; drawn green). They are measured apart, so the trunk
limbs stay comparable with the model's limbs off the trunk. Four of them, all leaving
the right stem at 0.52 to 0.59 h: three reach out right (length 0.39 to 0.47 h, reach
about 0.4 h, leaving at 52 to 58 degrees from vertical) and one climbs the middle of
the crown (C565up). They carry much of the crown's right half, so a model oak needs
limbs that fork into big limbs of their own, not only limbs off one trunk.

## 52. Oak: a clear trunk on the adopted oak (2026-11-30)

Tuning the limb-type oak toward the drawn goals (wider limb angles, the birch's kinked
shoots, and a new `axis_reiteration`, partial reiteration after Halle and Oldeman, by
which a limb's lateral starts a limb of its own) brought its score from 2.24 to 1.10.
By eye, though, it moved away from the adopted oak, whose few big forking stems read
as an oak. Its one weakness is a short trunk: the big forks start at 0.04 h against the
photo's 0.14 h. So the adopted oak was kept and only the low trunk was worked on.

- Juvenile apical dominance (Stava et al. 2014; `apical_dominance`, `seedling_years`)
  clears the trunk (4 m over 12 years: lowest limb 0.156 h), but it changes the whole
  tree to one leader with many thin limbs, a pear-shaped crown. Stronger, the young
  tree has no laterals, no leaves, and starves into a pole.
- Temporary branches (Barthelemy and Caraglio 2007): `axis_juvenile_effect = "life"`
  now also works without axis categories. A lateral the main stem grew when it was t
  years old (t under `axis_juvenile_years`) lives t more years (at least the floor x
  `axis_juvenile_years`) and is then shed, twigs and all. The young tree's low limbs
  feed it, then the crown base rises. It keeps the adopted oak's character with a
  clear trunk: 6 years puts the lowest limb at 0.13 h, 10 years with floor 0.5 at
  0.21 h. The crown is narrower than the adopted oak's (0.42 to 0.50 h at mid
  height against 0.60; photo 0.72), since the young tree loses leaf area.

Adopted in species/quercus_buds.toml: `axis_juvenile_years = 6`, `axis_juvenile_effect =
"life"`. At 200 years the trunk stays clear, and the low limbs that lay along the ground
in the old oak's 200-year crowns are gone. At 80 years the crown is narrower than
before, and seed 17 is thin and leans to one side.

The crown was then widened: `branching_angle` 45 to 52 and `tropism` 0.05 to 0.03.
The faster tree passes the old clear-trunk height sooner, so `axis_juvenile_years` went
from 6 to 9 to keep the trunk clear (lowest limb 0.137 h). At 80 years the crown is
0.63 h wide at mid height (was 0.50; photo 0.72), rounder, with limbs drooping at the
sides; score 1.41 (was 1.77). At 200 years some seeds sprawl, limbs reaching the
ground. Chosen by the user over the weaker pull alone (0.60 h, 8 years).

The user found 52 degrees a bit wide, so `branching_angle` is now 48. At 80 years the
crown is 0.55 h wide at mid height (52: 0.63) and the lowest limb is at 0.151 h; score
1.45. At 200 years one seed (3) still sprawls to the ground.

Later trials, none adopted (the user judged the oak done as it stands, 2026-11-30):
- `lateral_angle` 60 (side shoots pulled toward 60 degrees from vertical instead of
  straight up): wider and more spread, but the user saw no improvement.
- `apical_control` 0.58 with `wood_set` 0.3 or 0.4: base opens, crown 0.72 to 0.81 h;
  at 0.60 the tall thin leader sags to the ground in some seeds.
- `axis_upright_trunk` and `shoot_kink` now work without axis categories (on the main
  stem). Upright trunk, 15 degree alternating kinks, and less reaction wood (0.15) with
  `wood_set` 0.3 so old low limbs keep sagging: more angular limbs, low limbs a little
  more sideways, score 1.37. The trunk still wanders, since the visible trunk is often
  a side stem that outgrew the leader, which the upright rule does not hold.
- `refinement.phototropism` has no effect on bud trees.

The adopted oak: the settings above with `branching_angle` 48, `tropism` 0.03,
`axis_juvenile_years` 9 (`life`), and then, chosen by the user from the plausible
variants, `axis_upright_trunk` with 15 degree alternating `shoot_kink` (no extra sag).
The variant that also let old limbs sag (reaction wood 0.15, `wood_set` 0.3) collapsed
by 200 years: with `droop_load = "total"` the whole load bends the wood again every
season, and with weak reaction wood nothing pulls it back, so the old limbs lay on the
ground. `droop_load = "added"` (each ring locks the shape in) kept it standing, with a
more upright, vase-shaped old crown; not chosen. With kinks and the upright trunk the
200-year crown spreads wide; one seed (7) sprawls low and one (17) is lopsided.
