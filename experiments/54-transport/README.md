# 54 · Where did the winding go?

**The bright-circle detector sometimes stopped seeing a turn while a smaller loop still carried one.** At the first such miss in [52](../52-isolation/), we found a winding square inside the radius-8 core in six of twelve spontaneous copies. In four we could exclude zero everywhere inside. Two were unresolved.

By elapsed time 120 all twelve core balls excluded zero, as in [53](../53-zeros/). Ten had a winding square in the surrounding shell at the very same time. This shows where winding could still be measured. We have no way to identify those squares with the original turn.

## Was it one outward passage?

We repeated all 16 isolated launches of 52. Each starts with a spatial turn of v at radii 4, 5 and 6 in a plane fixed at transfer. We compared the circles in that plane with circles translated by the displacement of the centroid weighted by |v|⁴. We kept their orientation fixed. Charge measures rotation **in time**. Winding here measures spatial turns along a path at a single instant.

The [plan](PLAN.md) predicts a simple sequence if a turn passes straight out. The smallest fixed circle should lose its turn first. Each circle should show a single negative crossing, all in roughly the same direction. We also tested whether translation alone would explain losing the turn.

* Nine of twelve copies passed the single-passage test with the primary sampling and diagonal. Seven passed with every sampling and both diagonals. Only seeds 2 and 1 at cut 18 also passed the timing and direction comparisons across grids. **No seed passed both cuts.**
* All twelve moving circles at radius 5 lost their initial +1 at least once. Following the centroid does not explain the changes. The centroid can itself shift as different parts brighten or fade.
* The four prepared controls kept +1 on every circle in both frames. Neither triangulation found any crossing in those controls.

Each row below uses the main grid (spacing 1) or fine grid (2/3). Cut is the outer radius of the initial taper. The first negative crossing at radius 5 lies in the listed time and angle bins. The time bin starts at the listed time rounded to three decimals and lasts 1/4 or 1/6 on the main or fine grid. Angular bin j spans j/128 to (j + 1)/128 of a turn in the basis of [10](../10-cloud/winding.py). Directions are comparable across repeats of the same seed. Counts include both signs on the primary diagonal through time 120.

| ID | Seed | Grid | Cut | Time bin start | j | Crossings at 4 / 5 / 6 | Single passage on all samplings |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | --- |
| 2 | 2 | Main | 14 | 10 | 105 | 1 / 1 / 1 | Yes |
| 3 | 2 | Main | 18 | 9.75 | 104 | 1 / 1 / 1 | Yes |
| 10 | 2 | Fine | 14 | 9.667 | 105 | 1 / 1 / 1 | No |
| 11 | 2 | Fine | 18 | 9.667 | 104 | 1 / 1 / 1 | Yes |
| 4 | 1 | Main | 14 | 17.25 | 47 | 1 / 1 / 1 | Yes |
| 5 | 1 | Main | 18 | 15.5 | 45 | 1 / 1 / 1 | Yes |
| 12 | 1 | Fine | 14 | 17 | 46 | 1 / 1 / 1 | No |
| 13 | 1 | Fine | 18 | 15.333 | 44 | 1 / 1 / 1 | Yes |
| 6 | 4 | Main | 14 | 32.5 | 21 | 3 / 7 / 14 | No |
| 7 | 4 | Main | 18 | 27.25 | 25 | 1 / 3 / 3 | No |
| 14 | 4 | Fine | 14 | 32.667 | 21 | 3 / 9 / 9 | No |
| 15 | 4 | Fine | 18 | 27 | 26 | 1 / 1 / 1 | Yes |

### How a crossing can change while the winding stays the same

We summed the principal phase differences at 128 points on each circle at each solver step, with no amplitude cutoff. We sampled the 3D field by trilinear interpolation. Between two readings, two neighboring angles form a patch with four complex values. Order them as A (old, j), B (new, j), C (new, j + 1) and D (old, j + 1). Join A to C and linearly interpolate on each triangle. If its three values enclose zero, count +1 for counterclockwise order and −1 for clockwise order.

Across a strip, shared edges cancel. The sum of the signs must equal the new winding minus the old. The phase calculation and triangle calculation agreed for all 144,000 intervals across the different resolutions and frames. We flagged edges whose complex endpoints pointed in opposite directions with normalized cross product at most 10⁻¹², including zeros. No patch was flagged.

This checks a boundary identity. It cannot tell us how many actual crossings occurred between solver steps. Changing the diagonal to BD can add a pair with opposite signs. For ID 12 at radius 6 the two diagonals gave **1 and 3** crossings. Using 64 angles gave **3 and 9**. Keeping 128 angles and taking every second time step gave **3 and 3**. In ID 10 the corresponding pairs were 1 and 1, 3 and 1, then 3 and 1. Both cases failed the robustness test even though all these signed sums were −1. Counts varied across samplings or diagonals on 5 of 36 spontaneous fixed circles and 7 of 36 moving circles.

## Where was the field free of zeros?

Every two time units we repeated the [full ball test of 53](../53-zeros/). One ball follows the brightest site with 12 units of clearance from damping. A second stays at the grid vertex nearest the original transferred probe. These centers can be far apart. On each ball of radius 8 we checked every touching cube for a strict exclusion of zero. We looked for winding around whole lattice squares inside the ball and separately in the shell beyond 8 through 12. A grid vertex serves as center, so both distance extrema on a square occur at corners. Both tests allow a rounding error of one unit for each field component scaled by 10⁷.

The second column gives the first time 52 saw no strong three-circle face anywhere. The following columns score the balls. **Clear** means zero was excluded throughout. A **witness** proves winding on at least one square. A question mark means neither test settled the issue. The intervals list the **first consecutive clear samples**, with both endpoints included. A single value means just one sample. The last columns in each group give the last winding witness and the start of an uninterrupted sequence of clear samples through 120. A dash means there was no such final sequence.

| ID | Miss | Peak ball at miss | Peak first clear | Last witness | Clear through 120 from | Fixed first clear | Last witness | Clear through 120 from |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 4 | Witness | 26–44 | 22 | 64 | 30–44 | 120 | — |
| 3 | 4 | Witness | 14 | 22 | 100 | 30–44 | 120 | — |
| 10 | 4 | Witness | 26–60 | 18 | 64 | 26–60 | 120 | — |
| 11 | 2 | Witness | 8 | 6 | 26 | 28–100 | 120 | — |
| 4 | 32 | ? | 30 | 22 | 80 | 54–60 | 34 | 118 |
| 5 | 44 | Clear | 26 | 22 | 78 | 38 | 32 | 50 |
| 12 | 34 | Clear | 30–34 | 20 | 80 | 38–64 | 32 | 76 |
| 13 | 44 | Clear | 34–62 | 22 | 76 | 34–120 | 22 | 34 |
| 6 | 34 | Witness | 32 | 34 | 86 | 48–76 | 120 | — |
| 7 | 36 | Witness | 24–26 | 36 | 112 | 44–76 | 120 | — |
| 14 | 38 | Clear | 24 | 36 | 50 | 50–80 | 120 | — |
| 15 | 40 | ? | 0 | 18 | 52 | 48–76 | 120 | — |

The four prepared controls had inner witnesses at every sample in both frames. For ID 15, the peak ball was already clear at transfer while the fixed ball contained **47 winding squares**. Their centers were 7.72 units apart. One strand can pierce many squares. A change in the brightest site can move the ball to another structure. The table cannot establish continuous absence of zeros between samples, strand identity, or whether a particular strand moved away, reconnected or disappeared.

### One difference in the power comparison

All 976 eligible peak positions and total charges agreed with 52. We recorded power at the chosen site. Experiment 52 recorded the maximum within eight units of that site. The two readings agreed except for ID 6 at time 72. At (−11.5, 10.5, 1.5) the site power was 0.19274. The neighborhood maximum in 52 was 0.20269. That neighborhood extends outside the eligible search box. We retained the difference. All final peak-ball exclusion and winding counts agreed with 53.

## Reproduce

Run `python run.py 54` to regenerate [the two balls](balls.csv), [circle histories](paths.csv) and [crossing patches](events.csv). Each history block lists windings in temporal order since the previous block. The first block contains just time zero. The event tick is the solver step at the start of a patch. The stride is its duration in steps. The ball table counts both signs using cyclic coordinate order and gives one example per region as four flat indices in the centered crop of half-width 12, followed by four real and four imaginary integer components.

Run `python experiments/54-transport/check.py --details` for per-copy results. [The checker](check.py) reconstructs every saved crossing from barycentric coordinates, checks the winding changes, validates the saved square examples and compares the histories with 52 and 53. Full intermediate fields are regenerated by [the driver](transport.py).
