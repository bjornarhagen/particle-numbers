# 170 · What shape does a protected wave approach?

**Once the continuum energy is at most .939 on a ring of length at least 25, the winding determines the final shape up to a single phase.** The velocity tends to zero. The shape is a circle traversed at a constant rate, or a unit constant for winding zero. This holds for every positive damping γ in the [model](PLAN.md).

Write L for the circumference, m for the winding at the energy checkpoint and κ=2πm/L. The final field has the form

    Q(x)=√(1−κ²) exp(iκx+iφ).

The constant φ can depend on the launch. The profile and its derivative converge in L², as does the velocity. There is no requirement on the initial internal charge. In particular the result does not need reflection symmetry to select a unique limiting phase.

## Consequences for earlier waves

| L | γ | Possible m at E≤.939 | Guaranteed decay exponent in norm |
| ---: | ---: | --- | ---: |
| 8π | 1/2 | −1, 0, +1 | 1/3072 |
| 216 | 160 | −3 through +3 | at least 625/15383789568 |

Every listed m occurs for a stationary solution. Some earlier launches realize specific members of this list.

* [147](../147-continuum/) put two pulses on the 216 ring. Two positive pulses approach the m=2 twist, a positive and a negative pulse approach a constant, and a single active positive pulse approaches the m=1 twist. The low-energy checkpoint is at time .075.
* [156](../156-persist/) proved a permanent negative turn at time 13. It follows that the radius converges to √(15/16) and the phase gradient to −1/4 in L².
* The same conclusion applies to sufficiently fine [binary launches](../160-binary/) derived from the 8π example whenever the continuum energy test succeeds. Reflection reverses m. The symmetric comparison tends to a constant. The proof permits arbitrarily large second derivatives of the input within the stated smoothness class.

This result does not cover the short ring of circumference 2π in [158](../158-phase/). It also gives no convergence test for the discrete time update. The estimates apply from the low-energy checkpoint. There need be no common bound on the waiting time to reach it, as [161](../161-delay/) illustrates.

## Why the phase settles

The [proof](PLAN.md) has three parts.

1. **Classify stationary shapes.** At a stationary state, low energy forces the maximum radius above .96. A nonconstant radius would need angular energy exceeding √2 times its minimum radius. The two paths between minimum and maximum would then push the total past .939. Only the uniform twists remain. Each winding has one possible stationary energy.
2. **Show uniform approach.** Separate a free linear wave with decaying energy. The remaining wave has bounded second spatial derivatives even across different launches, in the L² sense. This permits taking limits of solutions observed arbitrarily late. Such a limit has the same protected winding at its two temporal ends, and thus the same stationary energy at both. Dissipation forces it to be stationary throughout. This rules out a sequence of late excursions away from the stationary family.
3. **Follow the phase.** Remove the known spatial rotation exp(iκx). Use the direction of the spatial mean as a moving reference. The motion of that reference adds a nonpositive term to the derivative of the corrected energy. Near the stationary family the correction gives exponential decay of the velocity and the spatial variation. The remaining travel of the mean is finite, so its direction converges.

More precisely put P=(L/(2π))² and ε=min(γ/2,1/(8(1+γ)P)). At time t after a protected checkpoint, the H¹ error in the field plus the L² norm of its velocity is at most C exp(−εt/16). The **rate** ε/16 is explicit. We prove existence of a finite C depending only on L and γ. Without an estimate of C this gives no numerical settling time.

## What breaks if the assumptions change?

* Without damping there is an exact counterexample. The constant-in-space field √1.01 exp(it/10) on length 8π rotates forever. Its energy is below .128.
* A fixed phase chosen in advance cannot work for all launches. The constant states 1 and −1 are both stationary with zero energy and different phases.
* Nonzero radius alone does not guarantee the local energy estimate. On length 8π, perturb the three-turn stationary field as in the [control](PLAN.md#rational-checks-and-attempted-counterexamples). The perturbation preserves winding and lowers energy per unit length by 101037/3200000000. That initial state cannot converge to the original twist because energy cannot increase.
* Replacing .96 by .95 in the angular comparison with π bounded below by 25/8 gives 361/256, below √2. This weaker estimate does not close the proof.

## Verification

Run `python run.py 170` from the project root. Run `python -B experiments/170-settle/check.py --details` for the independent check. The [bounds](bounds.csv), [winding sectors](sectors.csv), [rates](rates.csv) and [controls](controls.csv) use exact rational arithmetic. The checker tests polynomial identities on interpolation grids of sufficient size for their degrees. It also recomputes the three-turn energy change from the three Fourier coefficients. The compactness and convergence arguments are analytic.
