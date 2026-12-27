# 83 · A stronger launch can leave fewer turns

**The best of eight forecasts got 196 of 288 final windings right on both grids. It missed the [required 216](PLAN.md#measurements-and-falsification).** It also identified only 24 of 54 transition brackets, below the required 36. What happened far from the initial sharp rise often decided how many turns survived.

In [81](../81-excursions/) every directed launch retained −3 turns. We now varied the angular velocity profile, its strength and the damping. The field again started with zero winding and received no later input. Each of the six new shapes produced at least three different final counts. We wrote all [forecasts](predictions.csv) before any of the 756 new evolutions.

## Two local slips, two different answers

At damping γ = 0.08, the short return profile gave these results on both main grids.

| Launch strength A | Net change near the rise | Net change elsewhere | Final winding |
| ---: | ---: | ---: | ---: |
| 2.15 | −2 | 0 | −2 |
| 2.55 | −2 | +2 | 0 |
| 2.85 | −2 | +2 | 0 |
| 3.25 | −3 | +2 | −1 |

The stronger launch at 2.55 kept both local slips. Two new slips elsewhere canceled their effect on the final winding. The same local count can therefore give different answers even with exactly the same profile shape.

The initial energy also left the answer undetermined. At A = 3.95 and γ = 0.08 the matched-energy profiles gave −5 for cosine, −2 for skew, −4 for wide, −1 for short and −5 for remote. The split profile was the one case where the two main meshes disagreed. Energy differences among the six profiles at fixed settings were below 1.2 × 10⁻¹² simulation units.

## Where the forecasts worked

The [model](PLAN.md#a-reduced-model) first approximates each point as a separate rotating oscillator with damping. An oscillator that can expand as it spins accumulates less angle than one held at unit radius. The model estimates a local angle from this motion. It then limits the spatial phase gradient at the maximum-current point of a static twist. The resulting signed change is integrated around the ring and rounded. **The gradient limit is a hypothesis.** The derivation of the current maximum cannot tell us how a time-dependent zero will form.

The main candidate, Blend, lets the radius adjust only partially and smooths the angle over nearby points. We fit two parameters on the 24 earlier main settings of [72](../72-slips/). The smallest mean absolute error before rounding was 0.428 turns at a weight of 0.6 on the fixed-radius angle, 0.4 on the expanding rotor angle and a smoothing length of 0.5/γ. Those 24 settings informed the design and the fit. The new tests used six other shapes, 16 new strengths and three damping values, including the new intermediate value 0.12.

| Forecast | Correct on both grids / 288 | Mean absolute error at h = 1/8 | At h = 1/16 | Transition brackets / 54 |
| --- | ---: | ---: | ---: | ---: |
| Blend | 196 | 0.392 | 0.389 | 24 |
| Nearest earlier setting | 161 | 0.722 | 0.719 | 19 |
| Interpolated earlier winding | 159 | 0.736 | 0.733 | 22 |
| Expanding rotor | 87 | 0.927 | 0.924 | 4 |
| Always 0 | 74 | 1.778 | 1.781 | 0 |
| Always −3 | 47 | 1.674 | 1.670 | 0 |
| Fixed radius with gradient limit | 32 | 1.660 | 1.656 | 0 |
| Full velocity contrast | 0 | 3.524 | 3.521 | 0 |

Each exact match required the signed integer on **both** meshes. The fitted model beat the two history-based forecasts by 35 and 37 exact answers, above the required advantage of 15. At the new damping it got 67/96, against 57/96 from the nearest setting and 55/96 from interpolation. Changing the separate forecast mesh from 1/64 to 1/32 altered no rounded mechanistic prediction.

| Profile | Common winding range | Blend / 48 | Nearest / 48 | Blend brackets / 9 | Correct nonzero remote changes |
| --- | --- | ---: | ---: | ---: | ---: |
| Cosine | −6 to 0 | 36 | 38 | 6 | 2/8 |
| Skew | −4 to 0 | 31 | 30 | 5 | 7/15 |
| Wide | −6 to 0 | 37 | 32 | 5 | 4/7 |
| Split rise | −3 to 0 | 33 | 13 | 6 | 3/13 |
| Short return | −2 to 0 | 39 | 16 | 0 | 20/27 |
| Two remote returns | −5 to 0 | 20 | 32 | 2 | 0/15 |

Short and split profiles explain most of the improved accuracy. The short profile also shows how misleading the total can be. Blend got 39/48 final readings but **no** transition bracket for that family. Each bracket is the interval before the first sampled strength reaching at least one, two or three negative turns. Across all shapes the model located 9, 6 and 9 of 18 brackets respectively. Four of the 54 thresholds were never reached within the scan, all with the short return. They count as failures. These are sampled intervals, with no claim that there is exactly one transition inside.

The recorded magnitude of winding fell between adjacent strengths at 19 places on both meshes, plus one more on the finer main mesh. The table gives the higher strength of each such pair. The [plan](PLAN.md#unseen-shapes-and-matched-inputs) lists the strengths in order.

| Family | γ = .08 | γ = .12 | γ = .16 |
| --- | --- | --- | --- |
| Cosine | 5.15, 7.65 | 6.85 | — |
| Skew | 3.95, 5.95, 7.65 | 5.95 | — |
| Wide | 7.65 | — | — |
| Split | 4.55 on h = 1/16 only | 5.95 | 7.65 |
| Short | 2.55 | 2.85, 5.15 | 4.55 |
| Remote | 4.55, 5.95, 7.65 | 6.85 | 7.65 |

## What failed away from the rise

Count a slip as local if both ends of the spatial bond lie within 12 units of the sharp rise. The remaining slips are remote. Blend got the remote net change right in 226/288 settings. That clears 75% overall. When at least one grid saw a nonzero remote net change, it got just **36/85**, far below 75%. The raw rotor got 14/85 and the fixed-radius gradient limit got 25/85. In 11 cases Blend got the total right on both grids while missing the remote change.

On the finer main mesh 105 settings had local slips of both signs and six had remote slips of both signs, using diagonal AC. Four final zeros hid nonzero local and remote changes that canceled. Counting the separate positive and negative slips can depend on the interpolation. Six of 756 runs gave different local or remote unsigned totals under the other diagonal. Both diagonals agreed on every signed change. This checks the boundary accounting, without establishing a unique microscopic interpretation of each crossing.

## The one mesh disagreement

On the split rise at γ = 0.08 and A = 3.95, three local negative slips occurred by 20.75 on each mesh. Only h = 1/8 then gave a positive slip near x = 127.8 at time 64. It ended at −2. The h = 1/16 run ended at −3. The fitted forecast was −3. This counts as a failure. These two runs alone cannot settle which winding survives further refinement.

The other 287 settings agreed. At four prespecified strengths, all 72 additional h = 1/32 results agreed with h = 1/16 and all 72 shorter-step checks agreed with h = 1/8. Those checks did **not** include 3.95. The 36 spatial reflections at 4.55 reversed their matched winding. Reflections were controls outside the primary denominator.

## Evidence and limits

Run `python run.py 83` at the project root with NumPy and a C++17 compiler. [thresholds.py](thresholds.py) reuses the [72 kernel](../72-slips/ring.cpp). Every run reached 640 and cleared the planned numerical checks. The last recorded slip was at 64. From 120 onward the minimum chord magnitude exceeded 0.911. Absolute charge stayed below 4.9 × 10⁻¹¹ and half-step energy accounting errors below 4.4 × 10⁻¹⁰. These checks support a late finite-time measurement.

* [predictions.csv](predictions.csv) lists every model by setting. The two history-based methods read only [72's old table](../72-slips/trials.csv).
* [trials.csv](trials.csv) links each grid run to its setting and includes the largest winding discrepancy over all monitored steps, computed while the solver ran.
* [events.csv](events.csv) gives each detected patch and the winding readings bracketing it. The time step times the tick is the upper end of that event interval.
* [snapshot.csv](snapshot.csv) saves 128 final vertices per ring and the minimum projection on each intervening arc. All minima exceeded 0.932. A positive value puts each arc in an open half-plane. It allows winding recovery from the shorter phase changes between saved endpoints.

Run `python -B experiments/83-thresholds/check.py --details` to refit the predictions with an independent cubic solver, verify the 4,260 patch records and recover the winding and threshold scores. The saved arcs retain the minimum projections computed at run time. Recalculating those minima or every intervening no-event step requires replaying the solver. The tests concern these deterministic settings. Predicting an integer sometimes is a weaker result than explaining why a particular region changes its winding.
