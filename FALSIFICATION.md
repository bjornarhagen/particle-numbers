# Attempts to disprove the wave results

We set the following tests before generating the corresponding new trajectories or root counts. The earlier measurements of cloud decay, wave speeds and collision windows were available when we chose the tests. This is a challenge to specific interpretations of those data. It is an internal research record with no independent preregistration service.

## Decision rules

### 46 · Are the two clocks universally locked?

The meaningful quantity is the growth rate divided by the angular frequency, λ/σ. Multiplying by 2π to use full periods introduces π by definition. The nontrivial claim is that the rates approach one another as the steady shapes merge.

* Replace the cube method by counting roots of the spherical linear equations with a fixed wall at 128. Use coupling 4.45, 4.50 and 4.55 with (spacing, time step) = (0.25, 0.10) and (0.125, 0.05). Use δ = 4⁻ʲ at j = 3 through 8. Scan nine geometrically spaced frequencies from 0.0002 to 0.0064 before bisection. Seek one targeted crossing in each channel. Keep any failure to bracket a crossing.
* At j = 7 and 8 require |λ/σ − 1| < 0.01 for both equal charge excess δ and equal distances √(δ/A) on either side of the minimum in w. If only the diffuse excess is quadrupled, the fourth-root law predicts √2. Require |λ/σ − √2| < 0.015. A success for the last prediction rejects an unconditional 2π ratio.
* Test whether the matched-charge ratio stays below one in every case. Challenge a possible exact 3/8 correction by requiring |C − 3/8| < 0.005 on **every** grid and coupling at j = 7, 8, where C = (1 − λ/σ)/√δ. This conjecture goes beyond [43](experiments/43-linear/). With A = Q″/2 and B = Q‴/6 the predicted difference between the equal-charge and equal-distance corrections is B/(2A^(3/2)). Require agreement within 0.02 at j = 7, 8.

### 47 · Are the collision bands numerical or detector artifacts?

Use the four selected bands of [33](experiments/33-zoom/) and the **zero-spacing intercepts** of its two edge fits. Freeze these speeds before running the new solver. No recentering or searching on the test grids.

* Change to an eighth-order spatial stencil and sixth-order time method. Set spacing 1/32, step h/5, half-width 256 and initial half-gap 8. Use the center and both signs of 40%, 48%, 52% and 65% of each full band width. Repeat all nine seven-meeting probes at spacing 1/48. The closer probes leave only a 2% width margin to the edge.
* For the original test, require separation to x = 6 by time 240 on the predicted meeting at all inner probes. An outer probe reaching x = 6 by time 240 on that meeting refutes the predicted exclusion. Separately report any other outer separation and whether the original strict prediction of no outer separation holds.
* For the stronger interpretation, require the same excursion to reach x = 12 by time 420 and check if any outer probe separates later. A new hit before reaching 12 invalidates the earlier x = 6 event as evidence of continued separation. The time limit still applies.
* Repeat the four centers at half-gap 10 on the first grid. Keep the original speeds. A change refutes portability of the speed across launch separations. This is a change of physical preparation, separate from the discretization test. The selected bands do not establish a fractal dimension.

### 48 · Does the first open harmonic actually carry the charge?

A transient can mimic a power law. For example, a leftover disturbance of order amplitude cubed can carry charge of order amplitude to the sixth power. A doubling factor of 64 by itself cannot distinguish that from the third harmonic.

* In spherical symmetry use h = 0.25, d = 0.1, outer radius 896. Test w = 0.9875, 0.98945 and 0.98985, where the first open orders should be 2, 3 and 4. The first two frequencies are new to the decay test. The fourth harmonic is a control with the third channel closed. Use nominal center amplitudes 0.0004, 0.0006 and 0.0008 and all four starting quadrants, including the two omitted by [44](experiments/44-start/). Use the linear launch of [40](experiments/40-emission/) for order 2 and the same second-order preparation as 44 for orders 3 and 4.
* Fit the power of the **measured** amplitude by log regression separately for each quadrant. Do not specify the exponent in the fit. Test whether the raw fractional breathing drop scales with power 2n − 2 and the absorbed charge rate with power 2n. The tolerance for each power is 0.25. Require positive observations. Flag a nonpositive measurement as a failure to resolve the law, with no deletion or replacement. Compare the original doubling claims separately at the two endpoint launches.
* Measure each frequency's signed current directly from adjacent spatial sites at radii 224, 256, 288 and 320, without inserting the predicted wave number or direction. Use the first two intervals 32,000–160,000 and 160,000–288,000. Fit the charge slope and center drop using four 32,000-unit windows per interval. The second interval is primary. For each launch require that the first open line carries positive net flux, agrees with the total absorber slope and small-amplitude prediction within 10%, and has at least ten times the absolute current of the next lower line and the two nearby controls at ±0.25 of the breathing frequency. Check its fitted power against 2n as well. For n = 4 the central drop can be too small for a reliable measurement. Keep the failed tests visible.
* Try to break the rule near a propagation edge. Use w = 0.989073 just inside the second-harmonic region of [37](experiments/37-spectrum/). Use both displacement signs and the two endpoint amplitudes at radii 896 and 1,280. Keep the nominal order from the linear theory. Check whether the frequency measured at finite amplitude actually clears the same threshold. These eight runs are a separate challenge to using the small-amplitude prediction near an edge.
* These tolerances are practical decision rules for these runs. The two time intervals, phases and sensors are correlated controls. No statistical significance is inferred from counting them.

## What survived?

The rules above were recorded in the local research log before computing the new results. We kept the original cutoffs and failed measurements. The additional checks below the table were chosen after seeing the data.

| Claim tested | Outcome | Evidence |
| --- | --- | --- |
| The two rates converge for matched partners | Supported in the tested range | Both matching methods passed 12/12 near the minimum in [46](experiments/46-pairing/). All 36 equal-charge ratios stayed below one. |
| A cycle always takes about 2π growth times near the minimum | Counterexample | Giving only the diffuse partner four times the excess charge moved the ratio of rates toward √2. That prediction passed 12/12. |
| The first correction has coefficient 3/8 | Rejected as a universal fit here | 0/12 passed. The predicted **difference** between the two matching methods passed 12/12. |
| The collision intervals predict the event by time 240 | Supported | [47](experiments/47-escape/) changed the solver. All 36 main probes, nine finer-grid probes and four centers with changed initial separation agreed. |
| The edges separate trajectories that escape from those that stay together | The time limit matters | Seven outside probes reached 6 by time 420. Six inside probes were still short of 12 then. No new meeting had interrupted their travel. |
| The first open wave accounts for the measured loss | Supported at two new frequencies | [48](experiments/48-loss/) found agreement with the total absorber rate within 0.08% for all 24 second- and third-harmonic launches in the primary interval. The drop, absorber and line powers passed for all four phases at each frequency. |
| The same explanation accounts for the fourth-harmonic runs | Mixed | All four line powers passed. Only two absorber powers and no drop powers passed. Six of twelve launches passed all direct current tests. |
| The linear threshold reliably picks the first open frequency at finite amplitude | Counterexample near the edge | In both boxes and both directions the larger vibration shifted the second harmonic below threshold. The outgoing charge rate remains unresolved there. |

### Follow-up checks

* **Waiting longer.** In [49](experiments/49-duration/) every one of the 27 main-grid pairs seen at 6 also reached 12 by time 800. This includes all seven late arrivals. Of these seven, six kept the meeting count of the nearby interval. No finite cutoff settles permanent escape, and four selected intervals cannot establish fractal scaling.
* **A misleading power.** In [48](experiments/48-loss/) a quantity calculated before any propagation already gave factors close to 64. At the fourth harmonic the excess of absorbed charge rate over the measured line also scaled roughly as the sixth power. A fitted exponent alone cannot identify the source of a loss.
* **Equal-energy clouds.** Rechecking [34](experiments/34-open/) showed that the early difference in central charge was far larger than the net charge removed by damping. Later, 30–39% of the launch charge could be back within radius 30 while the peak power stayed under 1.6% of its initial value at the rebound. The distinction between a compact cloud and diffuse charge survives this check. Permanent dispersal remains open.

Run `python verify.py` to check the stored measurements, including the negative outcomes. Run `python experiments/48-loss/report.py` for the individual power fits and lists of failed current tests. A successful verification means the saved evidence matches the report, including cases where a prediction failed.
