# 190 · Is the late signal a wave returning from elsewhere?

[182](../182-saddle/) measured a signal near x=185 about 63 equation time units **after** the last winding agreement of two nearby launches. An alternative to a long local delay is that an earlier decision elsewhere sends a signal to that window. Propagation at speed one around the seam points roughly toward x=32. A second equally distant candidate is x=122. Those positions come from data already used. We will locate the source by a separate measurement on the ring and challenge the travel interpretation away from the old window.

Use the same 3,456-site recurrence, the same fixed pulse calibration, q₀=423503255033/549755813888 and the same six symmetric pairs q₀±10⁻ᵖ, p=5,…,10. Position is measured relative to site 0, x=j/16, on a ring of length 216. Time is tick number divided by 40. Use binary64 for this experiment. The single-tick midpoint discrepancy reported by 182 is a reason to keep all predictions based on that trajectory separate from the measurements on the offset pairs.

## Find a source before counting events

At the single reference gain q₀, evolve both the field U and its [derivative in q](../165-fold/PLAN.md#a-prediction-about-timing) Z. Take the site with largest |Z| at tick 2,000 (time 50), before any of the six recorded last separations. Break ties in favor of the lowest index. Fix its position b as the candidate source for **all** tests, even if the maximum subsequently moves. Other choices made after inspection are exploratory.

* Predict b within 12 of x=32 by shortest ring distance, closer to 32 than to 122. Report the fraction of the squared norm of Z within distance 6 of b at time 50 and at each last separation in 182. Predict more than .75 at every one.
* For each offset launch determine the signed events in the step of its pair's final separation. Use the exact integer ticks in [182's control table](../182-saddle/controls.csv). Reconstruct both winding histories independently and check every agreement used. Identify events by locating bilinear zeros or by excluding the origin and using the signed boundary degree of a convex cell as in [119](../119-launch/). Resolve opposite orientations separately. Reject a location if a boundary or multiple-zero ambiguity cannot be cleared, or if the signed counts fail to match the observed change.
* Predict exactly one event across both waves at each final separation, within 6 of b using the center of its bond. Check that this is closer to b than to 32, 122 and 185 separately. Test the same at the first disagreement after tick 1,688 as an additional comparison. The event causing a separation need not be the last event of either wave.

## Predict the local clock from one launch

At b, every slot center x=4+8j for 0≤j<27, and x=185, take 193 sites within distance 6. Let R be half the RMS difference of the two perturbed waves on this window. Sample every .25 equation time units, and linearly interpolate the first rising crossing of .005 from launch through time 150. Retain all misses. Repeat with .002 and .01. Predict this clock independently using the same procedure on **10⁻ᵖ RMS(Z)** there. This uses no observed crossing time or anchor. The derivative describes infinitesimal response to the gain. It can lose accuracy after a distant perturbation grows large enough to become nonlinear.

For p=6 through 9 predict that the measured .005 clock at b precedes the final separation in every pair. Test whether derivative predictions at b and 185 have absolute error below .25 in every case. At all 27 slot centers together report the number of measured and predicted arrivals, joint coverage, mean and worst absolute error. Require at least 90 percent of observed arrivals predicted within one time unit to call the derivative useful across the ring. Report unobserved arrivals predicted by it too. Use p=5 and 10 as larger perturbation and numerical stress comparisons.

## Travel test

For each pair use its own **measured departure at b** as the clock origin T. For distance d from b predict the first arrival at

    T + max(0,d−6).

The subtraction accounts for the window extending toward the source. This is a simple prediction. A threshold at the source need not launch a sharp wave. Damping, dispersion, a moving source or amplification elsewhere can spoil the comparison.

Score slot centers at distances from 16 through 72 with target times T+d−6≤145. Freeze eligibility by this test and report every missing arrival. Compare to a flat T, an origin at the last separation time with the same travel law, speed 2.5 using T+(d−6)/2.5, and the uncorrected T+d. Speed 2.5 is the outer limit of the grid stencil measured in equation units. Speed one is the wave speed of the principal part of the continuum equation. Neither is a theorem about threshold arrival in this nonlinear grid solution.

Predict at .005 over p=6 through 9 at least ten eligible centers per pair, **all** arrivals observed, pooled mean absolute error below 6, with at least twofold improvement over both flat T and speed 2.5. Report this same comparison on both directions separately. Test the old x=185 window separately using the same predictions. Also use as candidate origins x=32 and x=122, predicting by each one's distance formula but with the **same T**. Require b to beat both on pooled mean absolute error to claim extra value for its precise location. The reference direction is increasing x for the shorter path, with half-ring ties assigned to increasing x. The 27 centers serve as spatial tests. The 182 results at x=185 and its winding clocks already informed the hypothesis.

## Did we look for the dip in the wrong place?

Repeat the [182 shape tests](../182-saddle/PLAN.md#departure-before-the-integer-changes) around b at times 46.25 to 62 in steps of .25. Use the fitted minimum power in a radius of 4, rejecting a boundary optimum or invalid curvature or power as in 182. Test both signs of k=±√(minimum power/2). Fit the center phase to the predicted imaginary value at z=0 separately for each sign. Compare the actual wave to the two dip profiles and Z to their growing modes over the full radius-6 window. Include the phase direction iU of the fitted dip as a control. Also compare the local |k| with .044213128933962, the value predicted by global phase quantization in 182. The interval contains the known p=6 separation at time 54.275 and was chosen without looking at new wave data.

Report coverage, means and worst cases. Predict mean relative RMS profile error below .20, mean absolute cosine with Z above .90, better mean cosine than the phase direction and mean absolute discrepancy in |k| below .05 for the **negative** sign, requiring all samples valid. Give the positive sign the same tests as a control. Also allow the sign with lower profile error at each sample as an explicitly fitted diagnostic. A fit cannot prove the origin of the growing signal.

## Evidence

Save `slips.csv` for the first and last disagreements, `offsets.csv` for source selection, concentration and separation checks, `clocks.csv` for measured and derivative departure times, and `shapes.csv` for the dip tests. Check source location and every scored bond, sign and tick independently. Reconstruct U,Z on the reference and both waves in every pair using the other real or complex formulation of the recurrence. Require agreement on timing within .1, profile diagnostics and concentration to .005 absolute error. Report discrepancies separately, including the stress probe. A failure withdraws the affected numerical comparison. Require full replay and separate verification against the archived 182 clocks. This study cannot certify exact zeros, permanence or a continuum propagation speed.
