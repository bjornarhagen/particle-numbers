# 266 · Can shared errors explain the unresolved integer?

[259](../259-single/) missed two forecasts. With unknown additive offset and substitutions at two different denominator zeros the shifted interval ran from about 1.99911 to 2.00654, straddling 2. The predicted .01 margin is already ruled out. We ask if a narrower estimate separates the actual wave from that integer.

This is a follow-up selected **after** seeing the 259 comparison and the slope and trace intervals of [258](../258-amplitude/) and [251](../251-gramrate/). Both alternative bounds below use the same data. We selected q=11/12 from the known ratio 3Z₂/Z₀ and estimated the size of the change from the recorded norm and error bounds. No new PDE integration is involved.

## Preserve the first test

The frozen plan in [262](../262-threshold/) requires strict positivity of all integer gaps. The recorded signed lower endpoint for the unknown offset, exceptional positions (1,2), m=0 is negative, so that prerequisite fails. Before scoring 262, change the two scripts there to report each original strict check as a test, with a failed check saved instead of terminating at the first one. Keep the unmodified input from 259 and keep the original plan.

For each shifted interval [l,u] recover k by flooring its midpoint, as in 259. Check the recorded signed endpoints against

    min(l−k,k+1−u),    min(u−k,k+1−l,1/2).

The first can be negative for a straddling interval. Test it strictly positive before replacing a negative lower bound by zero for the actual distance. The upper endpoint is valid since dist(x,ℤ)≤min(x−k,k+1−x,1/2) inside [k,k+1], and if the interval crosses k the portion left of k is no longer than the portion right of k by choice of midpoint. Similarly for k+1. Equivalently dist(x,ℤ)≤|x−k| and ≤|x−(k+1)| everywhere, with each absolute value maximized on the farther endpoint.

Retain the resulting zero lower bound in 262 and every failed positivity check. That study alone cannot certify the positive threshold with two substitutions for unknown offset. Its other cases remain independently testable. Any correction using a tighter derivative belongs here.

## A single derivative instead of separate error budgets

Follow [258](../258-amplitude/PLAN.md#differentiate-the-mixed-inner-product) and its fixed-interval trace convention. Dots are derivatives in the first sine amplitude. We need the derivative in λ=T/(4π)

    κ_o = (4π/Ṫ)[Δ̇/Δ + K̇/K − Ṫ/(2T) + Ż₂/Z₂ − 3Z₁/Z₀].

Here Z₀=⟨H,H⟩, Z₁=⟨H,Ḣ⟩, Z₂=⟨H,B⟩ and the inner product on the nominal interval is 2π∫fg. Use the old Z₀,Z₁,Z₂ enclosures. With constant q=11/12 set

    C = B − qH,     P = ⟨Ḣ,C⟩+⟨Ḃ,H⟩.
    Ż₂/Z₂ − 3Z₁/Z₀ = [P + (q − 3Z₂/Z₀)Z₁]/Z₂.

This is exact, even though q approximates the ratio. The largest uncertainty in both differentiated inner products comes from the **same** Ḣ. It acts against C in the combined expression. Test also the independent-product calculation at q=0 using the 258 Ż₂ interval, grouping the final formula directly as above. Predict that rearrangement alone leaves the shifted interval containing 2.

### Two enclosures of P

Use the same six traces x=(X,Y,U,Ẋ,Ẏ,U̇), the bounds for G,κ,ν and their derivatives from [250](../250-rayrates/), and

    B = Y−κ X,
    H = U−G Y+(Gκ−ν)X,
    Ḃ = Ẏ−κ Ẋ−κ̇X,
    Ḣ = U̇−G Ẏ+(Gκ−ν)Ẋ−ĠY+(Ġκ+Gκ̇−ν̇)X.

Use hats for nominal quantities and n_R for upper bounds on ‖R̂‖. Use the midpoint â_Ri of each **collected** interval coefficient a_Ri above, so R̂=Σâ_Ri x̂_i exactly as in 251 and 258. Use the stored norm errors ε_R for the four rows and ε_i for the raw traces. Reproduce each stored nominal norm enclosure and compute n_C for Ĉ=B̂−qĤ. The triangle bound for C is ε_C=ε_B+qε_H.

1. For each inner product ⟨D,E⟩ in P add n_D ε_E+n_E ε_D+ε_D ε_E to the absolute error allowance around its nominal version. Call this the grouped bound.
2. For a second bound put e_i=x_i−x̂_i. The true error in a row is Σâ_Ri e_i plus a term of norm at most

       ω_R=Σ radius(a_Ri)(n_i+ε_i).

   Thus the linear contribution of e_i in P is ⟨e_i,F_i⟩ where

       F_i = â_Ḣi Ĉ + â_Ḃi Ĥ + (â_Bi−q â_Hi) Ĥ̇ + â_Hi B̂̇.

   Bound these terms by Σ ε_i ‖F_i‖. Include the full coefficient allowance

       ω_Ḣ n_C + ω_Ḃ n_H + (ω_B+qω_H)n_Ḣ + ω_H n_Ḃ.

   Include the quadratic error ε_Ḣ ε_C + ε_Ḃ ε_H. Call this the shared bound. The errors may have arbitrary signs and dependence. No cancellation between distinct e_i is assumed.

Both methods must overlap the signed quantity Ż₂−qZ₁ from 251 and 258. Report each independently and check the common intersection with the original κ_o. Use 3.14159<π<3.14160 throughout. Integrate the 79 exact nominal polynomial pieces on [−D₀,D₀] as in 251, checking widths, endpoints and degree. Use two rational implementations, one forming a Gram matrix before row combinations, the other forming nominal polynomial combinations directly. Output outward endpoints at spacing 2⁻⁸⁰ in `bounds.csv` and signed test margins in `controls.csv`. Inputs are 250 bounds as `scalar.csv`, 251 bounds as `gram.csv` and its `traces.csv`, 258 bounds as `amplitude.csv`, and 259 constants as `lattice.csv`. Require all upstream replay checks behind the quantities used.

## Signed exclusion and threshold test

For exceptional indices (1,2), m=0, take t=−cot α, u=cot(2α), α=πλ at λ₀ as in 259. Write R for the saved right side of the **undivided** equation (3), ω=κ_o+rate₁ and

    d = R/ω − (2+λ₀),      J = R−(2+λ₀)ω.

Check both expressions, with no assumption that their errors are independent. For the original derivative and the q=0 control we expect d to include zero. For both q=11/12 estimates expect ω>0, J>0, 0<d<.01, and κ_o strictly below the artificial slope making J vanish. Predict the shared bound reduces the grouped allowance on P by at least 10% and gives .0005<d<.006. The .01 miss in 259 stands under every outcome.

For the threshold comparison use the intersection of the two valid derivative bounds with 258. If 0<d<1/2, 2 is the nearest integer and the 262 coefficient in original units is

    b₂(1,2,0) = (a/4) |(t−u)ω| d = (a/4) |t−u| |J|.

Require overlap and use the intersection of these price intervals. Recheck the other five b₂ for offset by the 262 formula using the original unaffected ω and distance bounds from 259. Recheck each shared exception r with the original 258 slope, using the 259 triple denominator Σw_m t_m and critical slope c_r,

    b₃(r) = (a/2) |(Σw_m t_m)(κ_o−c_r)| / Σ|w_m|.

Use w from 259 with exact cancellation for opposite labels. Derive sin²α=1/(1+cot²α) and cos α=cot α √(sin²α) to check b₄=aπ sin²α/(1−2cos²α+cos α). Predict .005<b₂(1,2,0)<.04 and strict separation below all nine alternatives and b₄, with at least a factor of three.

Only if the signed gap holds and the remaining proofs and checks of 259 and 262 pass for their respective inputs can this replace the missing strict inequality. In that case it restores the four-reading fine-error conclusion in 259 and gives the positive threshold in 262 for an unknown additive offset **allowing** two substitutions. The m=0 construction uses two exact zeros of B at different locations, one for each candidate. It does not give two matching genuine cost lists. The coefficient here is c(λ₀), obtained as the neighborhood shrinks, while the limit of N²e_N(I) on a fixed small interval is the minimum of c there. Keep every miss and withhold any conclusion needing a failed strict inequality or identity.
