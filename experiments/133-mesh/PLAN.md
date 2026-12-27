# 133 · Can the exact permanent integer depend on the grid?

When [115](../115-protect/) refined the grid, the observed winding changed on four of 28 inputs. Its proof began at late boxes around computed states. We will challenge the stronger claim that **exactly the same continuous initial profile**, sampled on different grids, selects a common permanent winding under the discrete update. A single verified disagreement disproves that claim. It would leave open what happens in a limit of finer grids.

## A recurrent last event

This study is selected from prior numerical evidence. The even-pulse cases with ids 12/13, 16/17, 20/21 and 24/25 in [115 trials](../115-protect/trials.csv) are the four disagreements. The order is coarse then fine. Orient the second case backwards to align its last signs with the others. In this orientation each coarse run after time 42 loses one turn at 44.45 and gains it back at 46.4. Each fine run only loses one at 44.3. Read out every three-mark subset up to translation, **keeping** orientation. Exactly one shape is shared by all four. Its offsets are 0,7,10. This is also the shortest active triple in [120](../120-exact/), with a different pulse and slot width.

Choose the first two cases, one with each physical sign. Test a proposed local cause by deleting every mark beyond the common triple. Keep the background and speed of every remaining pulse. The presence of the same triple is only a lead. Matching event locations and timings after deletion is a separate test. This plan precedes the new exact launches.

| Name | Marked slots | Map of triple slot j | Orientation |
| --- | --- | --- | ---: |
| A | 0,2,6,8,17,24 | 17+j | +1 |
| B | 0,2,5,12,20,23 | 12−j | −1 |
| P | 0,7,10 | j | +1 |

Slots wrap modulo 27. P can also be obtained by deleting three marks of A then translating, or of B then translating and reflecting.

## Hold the launch fixed

Take a length-216 ring with 27 slots, each of length 8. For fractional position x within a slot, let

    t = 2 min(x,1−x),    f(x) = t³(10−15t+6t²).

For the main test the physical speed depends only on x and the slot bit b. Use

    γ = 61/1000,    A₀ = 447/200,    p = 2/9,
    μ = p ∫ f dx = 1/9,
    V = p ∫ f² dx − μ² = 466/6237,
    s = A₀ (b f(x) − μ)/√V.

Both integrals use x from 0 to 1. By symmetry they equal the integrals of the displayed polynomial and its square over 0 ≤ t ≤ 1. The second integral is 100/7−300/8+345/9−180/10+36/11 = 181/462. P uses this same reference density, so deleting marks changes the total charge and energy.

At grid spacing h = 1/q each slot has M = 8q sites with x = (j+1/2)/M. For time step d = 1/r initialize u₀ = 1 and u₋₁ = 1−i d(1+dγ/2)s. The centered velocity at time zero is exactly i s under the update. In particular the older layer changes with d. There is no claim that identical discrete arrays describe the different spatial meshes.

As a control run A also under **sampled** normalization as in 115. Replace the two integrals by sample means on each mesh. The sampled mean of f is exactly 1/2 since the paired taps t and 1−t have complementary values. Check the change in the second moment. Distinguish a grid effect at fixed physical normalization from a change when the pulse itself is rescaled.

## Forecasts and attempts to break them

Use the following twelve trajectories. Each group of letters in a cell names one run per letter. For each A and B entry the prediction concerns the actual signed winding, without reversing B.

| Grid | q | r | Integral normalization | Sampled normalization | Predicted permanent A | Predicted permanent B |
| --- | ---: | ---: | --- | --- | ---: | ---: |
| C | 8 | 20 | A, B, P | A | 0 | 0 |
| C₂ | 8 | 40 | A, P | | 0 | |
| F | 16 | 40 | A, B, P | A | −1 | +1 |
| F₂ | 16 | 80 | A | | −1 | |
| G | 32 | 80 | A | | −1 | |

1. At time 120 require exact protection of the winding on each stated grid by [115](../115-protect/). Record inconclusive decisions. Apply the additional [125](../125-limits/) convergence test without changing its conditions. The primary comparison is C versus F at fixed physical normalization on A and B. Predict both disagreements with the signs shown. Check the sampled control separately on A.
2. To distinguish space and time steps, compare A on C₂ versus F at the **same d = .025**. Predict that this difference persists. Test changing d alone on C versus C₂ and F versus F₂. Predict no change. Compare F₂ versus G at d = .0125 and predict agreement. Even if these pass, this small set cannot establish eventual stabilization or identify a unique discretization error term.
3. For the individual events on C and F predict exactly the old signed sequence after time 42 on A and B, **including ticks**, under the common physical profile. For A under sampled normalization test this same timing too. For P predict the late sequence of A at each of those two grids. On C₂ predict one loss and one gain for P and A, in order. On F₂ and G predict one loss for A. For these three additional grids the prediction covers signs and multiplicities without specifying exact ticks. Include any unexpected late zeros in the assessment. The prediction on P concerns its late changes. It assumes no particular winding at 42 or 120.
4. On C, C₂ and F test whether P reproduces the **places** of every late event on A and, where tested, B. Use only the common physical normalization in this test. For every P event require the same tick, mapped bond and mapped sign on the full mask. Require no extra late zeros on the full mask. Use [127](../127-sites/PLAN.md) to make the stricter prediction that the normalized coordinates within the cell also move by less than 2⁻²⁰ in time and space. Score a deliberate shift of one additional slot as a negative control. Reflection maps a bond with left index v to 13M−2−v on B and negates its sign. It maps the spatial fraction x to 1−x. Translation to A adds 17M. All site indices wrap modulo 27M. Compare all zero counts, including cancellations. Do not infer exact equality from overlapping brackets.

## Computation and checks

Use the exact [119 recurrence and error proof](../119-launch/PLAN.md), updating the coefficients for the stated grids. Define

    D = 4000r,   N = 4000q²/r,   k = 4000/r.

For current value w, neighbors l and v and previous value y the new complex value is

    [(2D−2N+k)w + N(l+v) − (D−122)y − k |w|² w] / (D+122).

The factor 122 is Dγd/2. N,k are integers on all five grids. Round each component of this single expression to the next precision, ties towards positive infinity. Use exact integer arithmetic. The coefficient of y is even, so it allows the older layer one additional fractional bit.

Use a deliberately weak 128-bit fixed-precision control. Try initial precision b = 1,280 then 1,664 then 2,176 until the first complete enclosure. Take bᵢ = b−floor(8 max(0,i)/r), Sᵢ = 2^bᵢ. Preserve failed attempts. At i=0 round the imaginary part of u₋₁ to nearest by comparison of exact rational squares. Take λ = 6 before time 20, 4 before 40 and 2 thereafter. With Sᵢ√Eᵢ bounded by Rᵢ in the energy of 119, use

    a = 1−(d/h)²−d²λ/4,   U² = 1/λ + d²/(4a),
    B = max(1+λ, 3Mᵢ²−1−λ),
    R₀ = ceil √(216/(8d²)),
    Rᵢ₊₁ = ceil[(1+d B U/√a) Rᵢ Sᵢ₊₁/Sᵢ] + ceil[(1+dγ/2)√(216/(4a))/d].

At each decrease from λ to λ′ multiply the new bound by √(1+d²(λ−λ′)/(4a)), rounding upwards. Bound square roots in multipliers from above in units 2⁻⁴⁰. For Mᵢ² use the reference squared-amplitude maximum rounded up on the 2⁻¹⁶ grid plus one grid step. Require Mᵢ² < 256 and pointwise enclosure √(2/h) U Rᵢ/Sᵢ ≤ 2⁻⁸⁰ on every step. The decisions apply to exact arithmetic on the grid, without assuming that rounded dynamics follow the same path.

Use the [119 bilinear test](../119-launch/PLAN.md#how-many-zeros-intervene) on reference corners rounded down to 2⁻⁴⁰ with two units allowed per component. Require all zeros resolved for claims about history, with signed totals equal to winding read directly on the terminal polygon. Round the last two layers to nearest multiples of 2⁻⁴⁰, enclose both in complex balls of that radius and apply both 115 tests, requiring at least one to pass for a permanence claim. A transient cell failure alone does not exclude a terminal proof.

Save `controls.csv`, `trials.csv`, `envelope.csv`, `states.csv` and `patches.csv` with the verification records, and `contacts.csv` with every zero after time 42 and its location bounds. The fast audit checks these records conditional on trajectory ceilings and candidate completeness. Require independent `--replay` with every trajectory step reconstructed for a full launch claim.
