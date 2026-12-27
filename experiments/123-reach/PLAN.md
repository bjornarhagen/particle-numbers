# 123 · Can a distant mark change the winding before a wave reaches it?

At h = 1/16 and d = 1/40 the [72 stencil](../72-slips/) can move information by one spatial site per tick, a speed of 2.5. Yet [103](../103-neighborhoods/) saw several winding contrasts wait much longer. Try to prove a longer interval of identical windings, even after fields can differ, using the exact energy and chord bounds from [119](../119-launch/) and [121](../121-decks/).

This plan uses earlier floating-point timings from 103. It precedes inspection of the output of 119 and 121. The proof is for the exact recurrence and the stated discrete launch. The selected examples give verification tests.

## Comparisons and predictions

Write A,B,C,D for the four launches in each study. R reflects a launch in space and therefore negates winding. The two sides below have identical combined counts of cyclic k-slot words. Treat each side as a collection of rings. Sum the windings within each side before comparing.

| Study | k | Left | Right | Stencil through time | First difference in 103 |
| --- | ---: | --- | --- | ---: | ---: |
| 119 | 6 | A | B | 8.0 | 24.175 |
| 119 | 6 | C | D | 8.0 | 24.175 |
| 119 | 7 | A,D | B,C | 9.6 | 28.925 |
| 121 | 8 | A | B | 11.2 | 34.325 |
| 121 | 8 | C | D | 11.2 | 34.325 |
| 121 | 9 | A,RC | B,RD | 12.8 | 39.775 |

Each slot has 128 cells and width 8. Use a primary spatial weight ratio of 5/3 per cell. Also test 9/8, 5/4, 4/3, 3/2, 2, 9/4, 5/2, 3, 4 and 5. Report the primary weight separately from the best of this list. Require every primary proof to reach at least 1.75 times the guaranteed stencil time and 60% of the observed first separation. Test every tick through the exact first difference, including that tick. A passing proof at an actual disagreement would refute the calculation. A failure before then is inconclusive at that tick. Report the longest consecutive guarantee from the start, the last passing tick, and the remaining interval to the observed split. Report any disagreement between the old timings and the exact signed cell records.

## Weighted differences on an infinite line

Consider two launches whose marked cells agree on a slot window. Lift the two periodic fields to the integer line. Their difference obeys a linear equation after the trajectories are fixed. Indeed the nonlinear force F(u) = (1−|u|²)u has mean derivative I−Cᵢ on the segment between the two current fields. Here Cᵢ is a pointwise symmetric real matrix obtained by averaging |u|²I+2uuᵀ. It satisfies

    0 ≤ Cᵢ ≤ Jᵢ I,    Jᵢ = 3 Mᵢ²,

where Mᵢ² bounds the squared magnitudes on all compared rings at the current tick. Take the largest certified cap from the input records at each tick. Reflections do not change these caps.

The initial difference at time zero vanishes. The preceding layer can differ outside the shared window. Split this initial discrepancy into a left and a right part, solving the **same linear equation with the same Cᵢ** for each. Their sum recovers the actual difference. For a fixed horizon one can truncate these initial data outside the exact stencil reach and work on finitely supported sequences. No estimate for a new third nonlinear trajectory is required.

For the contribution from the left, multiply the difference at each site j by r to the power of its signed distance in grid indices from the first exterior site. The multiplier is one there and grows towards the window. Reverse the direction for the right contribution. Use r > 1. Denote the weighted field by φᵢ. Put

    χ = (r+1/r)/2,    η = (r−1/r)/(2h),    λ = 1+2(χ−1)/h²,
    L = −Δₕ,          A = χL+λI,             P = A(I−d²A/4),
    p = λ(1−d²λ/4).

Write D for the centered spatial difference divided by 2h, vᵢ = (φᵢ−φᵢ₋₁)/d and zᵢ = (vᵢ₊₁+vᵢ)/2. Conjugating the spatial operator by the exponential weight gives

    (vᵢ₊₁−vᵢ)/d + γ zᵢ + A φᵢ = (2λI ± 2ηD − Cᵢ) φᵢ = Yᵢ.

The sign depends on which exterior supplied the data. The additional λ and centered-difference terms are essential. Use the real inner product on the two components with spatial weight h. Since 0 ≤ L ≤ 4I/h², the conditions

    p > 0,    1−d²λ/2−d²χ/h² ≥ 0

give P ≥ p I by expanding as a polynomial in L.

### Energy growth

Define the energy on two layers and complete the square.

    Eᵢ = (‖vᵢ‖²+⟨φᵢ₋₁,Aφᵢ⟩)/2
       = (‖vᵢ−d Aφᵢ/2‖² + ⟨φᵢ,Pφᵢ⟩)/2.

In particular every weighted component vector has norm at most √(2Eᵢ/(hp)). Pairing the update with d zᵢ gives

    Eᵢ₊₁−Eᵢ = d⟨zᵢ,Yᵢ⟩ − dγ‖zᵢ‖².

Expanding the sum instead gives

    Eᵢ₊₁+Eᵢ = ‖zᵢ‖² + ‖vᵢ₊₁−vᵢ+d Aφᵢ‖²/4 + ⟨φᵢ,Pφᵢ⟩.

If ‖Yᵢ‖ ≤ 2√b √⟨φᵢ,Pφᵢ⟩ then Eᵢ₊₁−Eᵢ ≤ ρ(Eᵢ₊₁+Eᵢ) with ρ = d√b. For ρ < 1 the energy grows by at most (1+ρ)/(1−ρ). This step ignores damping and discards the middle square. Both choices can make the time bound conservative.

### Two bounds for the weighted force

For a nonnegative scalar w seek

    λ²‖φ‖²+w‖Dφ‖² ≤ b ⟨φ,Pφ⟩.

Since D is skew and D*D = L−h²L²/4, it suffices to check all three coefficients of the difference.

    b p ≥ λ²,
    b χ(1−d²λ/2) ≥ w,
    w h² ≥ b d²χ².

For w = η² take b₀ = λ²/p and require the three tests. The triangle inequality then gives a conservative bound on the full force with b = (λ+Jᵢ/2)²/p.

A stronger estimate uses the sign of Cᵢ. Expand the squared norm of Yᵢ. Compared with the square omitting Cᵢ, the extra terms are at most

    −(4λ−Jᵢ) a² + 4η√Jᵢ a ‖Dφᵢ‖,    a² = ⟨φᵢ,Cᵢφᵢ⟩.

Indeed ‖Cᵢφᵢ‖² ≤ Jᵢ a². If 4λ > Jᵢ, maximizing the quadratic over a bounds the total by 4(λ²‖φᵢ‖²+w‖Dφᵢ‖²) with

    w = η² · 4λ/(4λ−Jᵢ).

Use b = max(λ²/p, w/[χ(1−d²λ/2)]) if all three coefficient tests pass. Choose the smaller valid b at each tick. Keep the triangle-only estimate as an ablation.

## From a field bound to an integer identity

The reference launch has gain G = (11/5)/√V and its one-slot pulse takes values f₀,…,f₁₂₇ as in 119. The difference in speed at each exterior vertex is at most G times its local pulse. The two pulse directions agree by reflection. At time zero only the kinetic term contributes to the weighted energy, so for **one side** the complex error at a site m steps inside the window is at most

    r^(−m) U √Pₜ,    Pₜ = product of the energy growth factors through t steps,
    U² = (1+dγ/2)² G² [Σⱼ₌₀¹²⁷ r^(−2j) fⱼ²] / [p(1−r^(−256))].

The geometric series extends beyond the actual truncation. For a cruder test replace every fⱼ here by one while keeping G unchanged.

For each spatial bond from site j to j+1 choose the nearest k-slot window center to the center of that bond. Break ties so

    τ = j+1 − 128(s+k/2) ∈ {−64,…,63},

where s is the first slot index of the window. The nearest endpoint distances to the left and right exterior sites are 64k+τ and 64k−τ. These distances are at least 64(k−1), giving the hard stencil guarantee. For each τ the matched histograms give a bijection of windows and therefore of the corresponding bonds. The bijection may change with τ. Both endpoint errors within one matched bond are bounded by

    δ(τ) = [r^(−64k−τ)+r^(−64k+τ)] U √Pₜ.

Use Rₜ equal to the smallest certified chord lower bound across the compared rings from 119 or 121. For time zero use R₀ = 1. If δ < Rₜ, straight interpolation from one matched edge to the other cannot hit zero. Its principal angle increment varies continuously. Each endpoint's argument moves by at most asin(δ/Rₜ) ≤ πδ/(2Rₜ). The increment therefore changes by at most πδ/Rₜ.

Let n = 27 times the number of rings on **one** side of the aggregate comparison. Each τ occurs n times. If

    n Στ δ(τ) < 2 Rₜ,

then each δ is below Rₜ since n ≥ 27. The aggregate angle sums differ by less than 2π. Both are integer multiples of 2π, so their windings are equal. A cruder test replaces the bracket in every δ by 2r^(−64(k−1)). Neither argument assumes that the matched fields agree exactly.

## Verification and failure controls

Use exact rational comparisons. Round ρ upwards to the 2⁻⁸⁰ grid and after each step round the accumulated energy multiplier Pₜ upwards on the same grid. Square the final test to compare rational numbers. Stop a weight's guarantee if its hypotheses fail. Record the independent effects of the triangle-only, flat-pulse and worst-distance bounds at the primary ratio. At every ratio report whether the force and growth tests remain valid. Exclude r = 8 by the conditions on P and the force coefficients.

Test the weighted identities on an explicit one-step example. At sites j = 0,…,63 take the real current field uⱼ = 2^(−20−j) and the preceding field (1−11d)uⱼ. Both fields are zero elsewhere. Compare the exact next step with the zero solution, using r = 2 and the multiplier 2^j. Check the difference and sum identities exactly. Test the proposed energy inequality. Then intentionally ignore the change of spatial operator under the weight, using A = L+I and b = (1+3/2)²/(1−d²/4) as if the unweighted magnitude bound 1 were enough. Require the resulting growth inequality to fail. This is a separate synthetic test on a finite-support launch.

The checker must independently verify the word matches, signed timing, scalar inequalities, rounded products, margins and synthetic control. The main claim is conditional on the upstream exact amplitude, chord and signed cell certificates, which themselves require full integer replay. This argument does not claim a sharp propagation speed, a continuum limit, or a proof that these interactions cause the observed first winding contrast.
