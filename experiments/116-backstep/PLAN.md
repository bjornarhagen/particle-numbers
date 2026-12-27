# 116 · Force a winding change, then work backwards

The [certificate in 115](../115-protect/PLAN.md) is a sufficient condition on two adjacent time layers. In exact arithmetic it rules out every future zero of the spatial polygons and their straight interpolation in time. A collection of quiet trajectories would be a weak challenge. Here we prescribe a future zero and a change of winding, solve backwards for the earlier layers, and test the certificate before that change.

All inputs below are synthetic. We set the families and ranges by the energy estimates before generating their outcomes. We also include wound fields without a forced slip and a family in which the half-step energy can **increase**. The driver and checker use no saved wave trajectories and import no code from 115.

## Exact update and measurements

Take L = 256, damping γ = 2/25, grid spacing h and time step d with c = d/h. Number the time layers u₋₁,u₀,…,u_T. Use the exact [72 update](../72-slips/ring.cpp), without rounding between steps. With spatial vertex index j and adjacent time layers b,u,v, it reads

    (1+γd/2)vⱼ + (1−γd/2)bⱼ
      = 2uⱼ + c²(uⱼ₋₁−2uⱼ+uⱼ₊₁) + d²(1−|uⱼ|²)uⱼ.

Our dγ is strictly below two. Given u and v, solve this equation for b. This is a convenient way of choosing starting data for a forward trajectory. It makes no assumption that reversing a damped evolution preserves its energy.

Use integers with common denominators for the layer coordinates. All winding, chord and energy decisions use exact rational arithmetic and directed square-root bounds. The first two prescribed layers use a common grid of 10⁻⁸ per coordinate, rounded to nearest with ties to even. Input conversion happens only once. Round displayed values separately. To specify an arc on the unit circle, put

    A(t) = ((1−t²)/(1+t²), 2t/(1+t²))  for 0 ≤ t ≤ 1.

For an argument q+t with integer q and 0 ≤ t < 1 rotate A(t) by q quarter turns counterclockwise. This rule is consistent at the endpoints.

For each checkpoint i = 0,…,T−1 take H equal to the exact half-step ledger of (uᵢ₋₁,uᵢ). For the remaining finite trajectory check the following.

* Apply both sufficient conditions from 115 with J = 1.04 H, 10⁻⁶ margins on the energy and initial chord tests, and the fixed rational lower bound on π of 106. Use the full spatial chord minimum on the current layer. Mark an undefined initial winding separately. Check each passing energy induction against every later ledger, even if neither geometric test passes.
* A positive protection decision before a later forced zero rejects that certificate. Any actual change in the signed winding of a protected trajectory also rejects it. For the wound controls, require a direct check that every later space-time cell stays away from zero. It suffices that its four corner vectors all have positive dot product with one of those corners. This puts the whole bilinear patch in an open half-plane.
* Test two intentionally weakened decisions separately. Omit only the initial chord requirement of the **direct** rule, still requiring a defined current winding. Then restore that requirement and instead omit only its spatial interpolation factor 1+h²/6. In both cases keep all the ledger assumptions, margins on the retained tests and other factors. On a forced change a positive decision is a counterexample to the weakened version.

## Forced transitions

1. **Small rotating plateau.** Use h = 1/4, 1/8, 1/16, c = 2/5, m = 3, 5, 7 and amplitude e = 1/1000, 1/100. At T−1 with T = 1, begin at (1,0), descend linearly in two units of length to (e,0), then take 4m successive edges tracing the square through (0,e), (−e,0), (0,−e), (e,0) exactly m times. Return linearly in two units to (1,0) and keep the rest there. At T replace the square with the constant (e,0). The two windings are m and zero. A negative real corner must pass through zero halfway through the step. Predict at least one false certificate on omitting only the initial radius condition. This tests the actual update, extending the static path of [106](../106-barriers/).
2. **Near-diameter edge.** Use h = 1, 2, 4, 8, d = 1/16, e = 1/1000, 1/10000 and T = 1. At time zero take first vertices (−1,e),(1,e). For n = L/h, vertices j = 2,…,n−1 follow the return arc A(2(j−1)/(n−1)). At time one move the first two heights to −e. Winding changes from zero to one. The middle of the first edge crosses zero halfway through the step. Although both vertices are near unit radius, a long chord between them can carry substantial potential energy. Predict a false certificate at h = 4 or 8 on dropping only the spatial interpolation factor.
3. **Smooth dip.** Use h = 1/4, 1/8, 1/16 with the corresponding ratio b = 7/10, 21/25, 11/12. Use c = 1/10, 2/5, T = 1, 3, e = 1/10000, 1/40 and σ = ±1. Over the first 16 units of length the vertices lie at integer offsets j = −k,…,k from the middle, where k = 8/h. For j ≠ 0 use the real coordinate

       sign(j) [(1−b^|j|)/(1+b^|j|)] / [(1−b^k)/(1+b^k)]

   with imaginary part zero. This approximates the shape of a low-energy dip. At j = 0 put the imaginary coordinate σe at T−1 and −σe at T, with real part zero. Complete the ring with A(2s/240) at distance s along the remaining 240 units. Hold all other vertices fixed between the two prescribed layers. The penultimate and final windings must be (1−σ)/2 and (1+σ)/2. The center passes through zero. For T = 3 the earlier layers are determined by three inverse steps. Keep all earlier checkpoints, even if the inferred trajectory already changed winding. Report the closest approach to an erroneous direct pass among checkpoints that meet its induction and radius conditions.

## Positive controls and an energy trap

* **Wound controls.** Start u₋₁ = u₀ at the rounded A(4mj/n), j = 0,…,n−1, with m = 1, 3, 5, h = 1/4, 1/8, 1/16 and c = 2/5. Evolve forward three steps. Predict a full certificate at the initial checkpoint of at least one wound control and unchanged winding on all nine trajectories. This prevents a rule that simply rejects every nonzero winding from passing the checks.
* **Uniform fields.** At the same three fine grid spacings, take c = 1/10, 2/5 and real u = 19/20, 99/100, 51/50 on every slot. Write F = 1−u². Prescribe a centered speed z, and set

      z* = −d²F²u/[4γ(1−d²F/2)]
      v₋ = z−d(Fu−γz)/2,    v₊ = z+d(Fu−γz)/2
      u₋₁ = u−dv₋,    u₀ = u,    u₁ = u+dv₊.

  These three layers are exact rationals, without initial coordinate rounding. Compare z = k z* for k = −1, 0, 1, 2, 3. The 72 defect identity gives

      (H₁−H₀)/L = −γd(1−d²F/2)z² − d³F² u z/2.

  This parabola has its maximum at z*. Predict strict increases exactly at k = 1 in this set, exact ties at 0 and 2 and decreases on either side. Require at least one strict increase with both the energy induction and a geometric certificate satisfied. This would refute monotonicity while retaining the stronger test's upper bound. Every uniform step must obey the forward update.

## Records and independent checks

In `transitions.csv` save the construction parameters, checkpoint, windings, exact-comparison flags and numerical margins of the spatial cases. In `uniform.csv` record the energies, exact difference and decision flags for the uniform cases. Repeated checkpoints, reversed signs and neighboring grids are dependent. Do not interpret their proportions as probabilities for an uncontrolled launch.

The checker will reconstruct the prescribed states and test the recurrence, winding, ledgers and both bounds with separate arithmetic. A forced zero is an exact geometric property of the chosen future layers. A finite number of successful controls cannot establish a perpetual result. That still rests on the proof in 115.
