# 86 · A distant slip depends on the grid

**The split launch at strength 3.95 retained −3 turns in all 20 runs with spacing 1/16 or smaller.** On the coarsest grid, all four runs ended at −2. A positive slip far from the initial rise erased one of the three negative turns. Refinement moved the threshold for this distant slip above 3.95.

The [earlier comparison](../83-thresholds/#the-one-mesh-disagreement) had only two grids at this setting. Here we [specified](PLAN.md) six spacings, two time steps per spacing and two grid shifts. We also tested whether measurements near one edge could predict part of the answer when we changed the launch far away.

## Which answer survives?

All 24 runs had three local negative slips by 20.8. The extra positive slip near x = 128 occurred at time 64 for the coarsest spatial grid with d/h = 0.4, and at 60.1 with d/h = 0.8. Here h is spatial spacing and d is the time step. The other five grids had no extra slip. Both shifts agreed. Every run retained its winding from 120 through 640.

For each grid we asked when increasing the launch strength first produced a positive **net** change outside the 12-unit neighborhood of the rise. Starting at the original shift, we tested five strengths from 3.85 to 4.05 and bisected the first transition 14 times. No sampled reversal occurred. The table shows the lower and upper strengths rounded to eight decimal places.

| h | Bracket with d/h = 0.4 | Bracket with d/h = 0.8 | W at 3.95 |
| --- | --- | --- | ---: |
| 1/8 | 3.94938354–3.94938660 | 3.94801941–3.94802246 | −2 |
| 1/16 | 3.95067444–3.95067749 | 3.95033569–3.95033875 | −3 |
| 1/32 | 3.95099792–3.95100098 | 3.95091248–3.95091553 | −3 |
| 1/64 | 3.95107727–3.95108032 | 3.95105591–3.95105896 | −3 |
| 1/128 | 3.95109863–3.95110168 | 3.95109253–3.95109558 | −3 |
| 1/256 | 3.95110474–3.95110779 | 3.95110168–3.95110474 | −3 |

The four brackets on the two finest grids fit inside 3.95109252–3.95110779. The distance from 3.95 to that interval exceeds 71 times its width. At d/h = 0.4, successive midpoint shifts as we halved h were about 0.001291, 0.000323, 0.000079, 0.000021 and 0.000006. At 0.8 they were 0.002316, 0.000577, 0.000143, 0.000037 and 0.000009. The two time-step choices differed by about 0.001364 at h = 1/8 and 0.000003 at h = 1/256.

These changes give numerical evidence for which side of the transition 3.95 falls on. The last time-step discrepancy is already comparable to our bisection width. The enclosing interval measures the spread among these runs. It gives no rigorous error bound on a continuum threshold, and a search along one bracket can miss other narrow transitions.

## A late slip can defeat an early reading

We replayed each bracket's endpoints through time 640 on both grid shifts. All 24 lower endpoints kept −3 and all 24 upper endpoints kept −2. The remote net classifications agreed at 120, 240 and 640. At the upper endpoints the extra positive slip occurred between 78.3 and 84.2625. **Eighteen of those 24 slips occurred after time 80.** Reading only through 80 would have missed a turn in those cases. This matters for the separate prediction below.

The [restart bound from 72](../72-slips/PLAN.md#can-the-field-ever-erase-the-record) applies to all 24 runs at 3.95 and all 48 endpoint replays. At time 640 each final energy was below 0.693 even using an upper estimate on each interpolated edge. A zero on this ring would cost at least 0.929138. A continuous solution restarted from the computed piecewise-linear displacement and velocity cannot unwind if energy never increases. This includes the **coarse** fields with the extra slip. A protected final winding can still depend on the numerical path that produced it.

## Can the two regions predict a combined launch?

The original angular velocity has two steps near zero and a broad return near 128. We changed each region independently. The replacement rise has one step. The replacement return is narrower. All four combinations use the original scale and subtracted mean, so changing one region leaves the initial values elsewhere exactly intact. Energy can change. The [launch definitions](PLAN.md#can-one-edge-know-about-the-other) give the full profiles.

For example, at strength 3.95 the single rise with the original broad return gave five negative turns near zero. The original rise with the narrow return gave four positive turns near 128. Combining those two **local readings** predicted −5 + 4 = −1 when we used both replacements. The combined run gave −1.

| Strength | Near change with original rise | Near change with replacement rise | Distant change with original return | Distant change with replacement return | Both replacements, forecast and observed |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3.85 | −3 | −5 | 0 | +3 | −2 |
| 3.95 | −3 | −5 | 0 | +4 | −1 |
| 4.05 | −3 | −5 | +1 | +4 | −1 |
| 4.55 | −4 | −5 | +2 | +4 | −1 |

Each row held on all three control grids, h = 1/16 through 1/64, with both time steps. The signed parts and their sum were correct in 24 of 24 tests. No other slips occurred through 640. The tested windows extended to time 30 within 12 units of the rise and to time 80 within 12 units of the return. The upper endpoint replays above show why these windows can miss a slip near a transition.

### How much of this prediction follows from the solver?

One numerical update reaches at most one neighboring grid point. At d/h = 0.8 the near observation can depend on initial values at most 49.5 units from its center. The altered return begins at 60. The distant observation reaches at most 112 units from its center. The altered rise begins 119 units away. The finite stencil therefore **guarantees identical local histories** in these windows after the opposite region changes. It does not guarantee that the rest of the ring or the rest of the run contributes zero.

The minimum site magnitudes at every step, detected patches and their corner values agreed exactly in all 48 comparisons protected by this argument. At d/h = 0.4 the nominal numerical reach is twice as wide. The other 48 comparisons also agreed exactly in the recorded precision, beyond what the stencil bound guarantees. This finding describes the measured signals. It is insufficient to infer the full wave speed or permanent independence of the regions.

## Reproduce and inspect

Run `python run.py 86` from the project root with NumPy and a C++17 compiler. The [driver](cones.py) uses the unchanged [72 kernel](../72-slips/ring.cpp) and [83 profiles](../83-thresholds/thresholds.py). It ran 384 trajectories plus 96 short cyclic translations for the distant measurement. All 384 trajectories passed the resolution tests. The largest absolute half-step energy accounting error was below 1.05 × 10⁻⁸. Peak absolute charge agreed with initial absolute charge to within 4.5 × 10⁻¹⁰.

* [trials.csv](trials.csv) contains every run, including the scan, bisection and endpoint checks. Scan and bisection runs stop at 120. Other measurements stop at 640.
* [events.csv](events.csv) gives all 1,842 detected patches with their four field values and winding readings. Multiply tick by h and d/h for the end of each crossing step.
* [snapshot.csv](snapshot.csv) saves 128 final vertices, half-plane projection minima and upper bounds on energy per arc. On each edge the driver bounds squared radius below by the smaller endpoint square minus one quarter of the squared displacement difference. The upper radius comes from the larger endpoint. These bound the potential. Convexity bounds kinetic energy by the endpoint trapezoid. The linear gradient term is exact.
* [cones.csv](cones.csv) gives paired magnitudes every quarter unit and the maximum discrepancy over every solver step. The full set of interpolation corners is in the event table. The shifted replay check returns each distant event to the corresponding original bond.

Run `python -B experiments/86-cones/check.py --details` to verify event signs, endpoints, scan decisions, saved arc checks and combined forecasts. Rerun the solver to recompute within-arc extrema, energy bounds or intermediate samples omitted from the compact tables.
