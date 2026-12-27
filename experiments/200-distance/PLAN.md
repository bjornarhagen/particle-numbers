# 200 · Does a discarded energy term explain the failed distance estimates?

At fixed spacing from 14 through 17, [184](../184-longer/) found a pair of extra zeros outside the single-group template. Each gain had a reflected loss at the same tick. At 15 through 17 the distance estimate failed to guarantee this reflection. In particular, at spacing 17 it missed by **35 sites**. Can the energy calculation itself be tightened?

Use the exact recurrence of [119](../119-launch/), the [weighted estimate of 123](../123-reach/PLAN.md#weighted-differences-on-an-infinite-line) and the [contact geometry of 184](../184-longer/PLAN.md#is-the-extra-activity-symmetric). All signed-cell results, including the failures at 13, are known before this study. No new trajectories. The tests ask whether a single new comparison can recover the observed symmetries without using one zero as independent evidence for its partner.

## Keep the square

Take the spatial weight ratio r=2 and the same notation as 123. Here h=1/16, d=1/40, γ=.06 and X=Y−γz. For each weighted contribution from one side of the launch, the identities in 123 give

    E₊−E = d ⟨z,X⟩,
    E₊+E = ‖z‖² + d² ‖X‖²/4 + Q,
    Q = ⟨φ,Pφ⟩,         ‖Y‖² ≤ 4b Q.

In the sum identity, the expression in the middle square is v₊−v+dAφ=dX by the equation. Earlier we dropped that square entirely. If ⟨z,X⟩≤0 there is no energy increase. Otherwise

    4b Q ≥ ‖X+γz‖² ≥ ‖X‖²,
    E₊+E ≥ ‖z‖² + (d²+1/b) ‖X‖²/4
          ≥ √(d²+1/b) ⟨z,X⟩.

Thus E₊−E≤ρ(E₊+E) with

    ρ = d√[b/(1+d² b)].

This is smaller than d√b for every d,b>0. The argument allows γ=0. Keeping the damping terms gives a further estimate

    E₊+E ≥ (1+γ²/(4b)) ‖z‖² + (d²+1/b) ‖X‖²/4
           + γ ⟨z,X⟩/(2b),

    ρ = 2db / ( √[(4b+γ²)(1+d² b)] + γ ).

Apply each comparison through the step ending at tick t. The upper bound for E at that step is its initial value times Rᵗ with R=(1+ρ)/(1−ρ). It controls both the earlier and later time layers since R≥1. We still require the same hypotheses on the force. For a squared modulus cap of 16 the constants are

    χ=5/4, η=12, λ=129, p=λ(1−d²λ/4), w=η²·4λ/(4λ−48), b=133.

Recheck the inequalities in [139](../139-contact/PLAN.md#why-a-local-transfer-proof-might-work) for this choice, including p>0, positivity of the polynomial in the spatial Laplacian and all three force coefficient tests. As a control, taking b=132 should fail at least one force test at this cap.

## One changed term at a time

Compare these estimates with the same r, b, amplitude cap and cell tolerance.

1. Use the exact old rational choice ρ=.289 and the upper bound one on the initial prefactor U for each side.
2. Round d√b up to a multiple of 10⁻⁷. Keep U=1.
3. Keep the middle square, using the first new estimate for ρ rounded up to the same mesh. Keep U=1. This is the primary test.
4. Keep damping too, with the same upward rounding. Keep U=1.
5. Repeat all four replacing the unit prefactor by the [pulse prefactor of 123](../123-reach/PLAN.md#from-a-field-bound-to-an-integer-identity). For one incident side its square is

       U²=(1+dγ/2)² (11/5)² Σ_{j=0}^{127} 4^(−j) fⱼ² / [V p (1−4⁻¹²⁸)],

   where fⱼ is the symmetric sampled pulse and V its usual reference variance at marked density 2/9. The possible first disagreement at each side of the reflected comparison begins at the edge of a slot. Thus the pulse bound applies even if the first several candidate slots actually match. Also verify that the more generous all-ones pulse prefactor is below one.

For each test find the smallest integer D with

    2 U · 2⁻ᴰ · R^(t/2) < 2⁻⁴¹.

Squaring gives the exact integer comparison. This field difference bound fits the remaining 119 cell tolerance as in 139. For every spacing g=13,…,18 consider the ++, +− and −+ sectors of the one-group and alternating references used in 184. Reversing and flipping ++ covers −−. Their extra events are those beyond the isolated template of [124](../124-triples/). Check counts against 184 and compare every signed extra event at its tick. Use relative bond index r₀ from the cut at 447, with 0≤r₀≤128g. In the reflection comparison the available distance is

    d₂=min(r₀,128g−r₀)−192.

A pass d₂≥D transfers the event to the reflected cell on the same tick with opposite sign, by 123 and 184. An observed failure to match despite passing the bound would refute this argument. Keep the checks for unlike groups, which already have exact reflection in the alternating references, separate from the key test for like groups.

## Predictions and rejection

* Predict that the primary test passes **every** extra event at spacings 14,…,17 including both orientations of the pair, even at 17. This prediction uses the known locations from 184 and the size of the improved growth factor. Predict that unrounded precision alone, as approximated by test 2, will still fail at 17. At 18 require that there are no extra events to test.
* At spacing 13 predict the known unpaired loss of the ++ sector at tick 1,593 remains beyond every bound. Test the −+ sector separately, where a signed pair exists at that tick despite failing the old clearance test. Require no guarantee of a missing partner there or elsewhere.
* Compute D through tick 6,000 at the last tick, and the corresponding smallest spacing g with 64g−448≥D. This is a distance sufficient to compare within half a spacing of the nearest group, **conditional** on having the necessary wide reference and amplitude bound. It does not yield a new family theorem by itself. Predict a saving of at least one whole slot by the primary test alone. Record also D at 2,100 and the reduction in required distance there.

Save `rates.csv` for ρ and prefactors, `events.csv` for every extra event and `widths.csv` for the distance comparisons. Require two independent exact arithmetic checks. Full verification uses the archived launches and transfer arguments of 124, 139, 148, 154 and 184. This study bounds how far away contributions can safely be ignored in a specific signed-cell comparison. It does not identify the exact speed of information or guarantee any outcome when that bound fails.
