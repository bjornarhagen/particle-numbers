# 258 · How fast does the oscillation amplitude change?

The [three-reading criterion](../249-calibrated/) concerns the common cost L_g. If one calibration constant is lost, an observer can still use differences or ratios of readings. What information survives there?

Consider the same launches, costs and phase λ=T/(4π) as in [232](../232-subsequences/), with λ increasing as the crossing time T increases. At ordinary frequencies [242](../242-trace/) gives

    L_n = L_g + a cot(πnλ)/n + O(n⁻²),       a>0.

A common unknown **offset** leaves differences intact, and the leading amplitude for differences is a. An unknown **positive scale** instead leaves differences of logarithms intact when both measurements are positive. The ordinary cost stays positive here, so this second leading amplitude is a/L_g. We predict opposite signs for their logarithmic derivatives at the original launch.

These predictions were informed by the [249 numerical pilot](../249-calibrated/PLAN.md#prior-calibration), and the slopes and error budgets of [250](../250-rayrates/) and [251](../251-gramrate/). No new launch will be simulated. The calculation requires the verified full replays of 250, 251 and their prerequisites. Use exact rational arithmetic, including outward interval operations, and use the stated data at c=0. A dot means derivative in c, the change to the first sine amplitude. We need the numbers

    κ_o = d(log a)/dλ,     κ_s = d(log(a/L_g))/dλ.

Here the subscript says which calibration is unknown. The unsubscripted κ=k/s keeps its [250 meaning](../250-rayrates/PLAN.md#scalars-for-the-next-test).

## Differentiate the second frequency coefficient

On the right ray use exactly the [250 notation and quadrature](../250-rayrates/PLAN.md#differentiate-the-integrals). Put u=a_r+i b_r along the ray, reserving a for the amplitude. Let ξ=c,x indicate respectively the partial derivative of the physical wave at fixed coordinates and the partial spatial derivative. For integration variable t fixed use a_c+i b_c=χ and a_x+i b_x=u_x. Thus the full change of the wave there is χ+Ṫ u_x. Use

    R_ξ = −6a_r a_ξ−2b_r b_ξ,
    J_ξ = −2(a_ξ b_r+a_r b_ξ),
    Q_ξ = −2a_r a_ξ−6b_r b_ξ.

As in 250 a bar is a primitive from zero in the variable t. Since its upper limit is t, the partial derivatives under this bar receive no further term. Form the integrals up to T,

    D_ξ=∫ Q_ξ,    P_ξ=∫ J_ξ,
    L_ξ=∫ (R_ξ J̄+R J̄_ξ+J_ξ Q̄+J Q̄_ξ),
    F_ξ=∫ m (a_ξ Q̄+a_r Q̄_ξ+b_ξ J̄+b_r J̄_ξ).

Reuse the two respective implementations of 250's ray transformation, absolute coefficient bounds, exact cumulative primitives, step scaling and last endpoint allowance. Keep D,P and the two pairs of their partials for primitive transfer. Check P,D,P_c,P_x at the endpoint against the existing intervals. The physical upper limits also move. There u=0 so R=Q=17/16 and J=0. Thus

    Ḋ = D_c+Ṫ(D_x+17/16),
    L̇ = L_c+Ṫ(L_x+17 P/16),
    Ḟ = F_c+Ṫ F_x.

Use the stored 250 scalars to take

    ḃ₂ = ḋ(κD/2−L/4)+d[(κ̇D+κḊ)/2−L̇/4],
    i̇₂ = Ḟ+(ν̇dD+νḋD+νdḊ)/2,
    Δ̇ = (i̇₂−Ġ b₂−G ḃ₂−Δ ḃ₁)/b₁.

As a negative control, suppress just the two nonzero upper-limit terms in Ḋ,L̇. Their **true minus omitted** contribution to Δ̇ is

    −17 M Ṫ/(16 b₁).

Indeed their changes to ḃ₂,i̇₂ are −17 b₁ Ṫ/32 and 17 ν d Ṫ/32 respectively. Use G b₁=−2M−νd. Require a signed interval overlap with the control obtained by direct substitution.

## Differentiate the mixed inner product

Use the nominal traces and norms on the fixed interval of [251](../251-gramrate/PLAN.md#a-scalar-test-on-traces). Its H=I−G B and B=Y−κ X represent the relevant functionals before physical rescaling. In trace notation X,Y,U are the three components specified there. The physical inner products have a common factor ρ=T/D₀. Define

    Ḃ=Ẏ−κ Ẋ−κ̇ X,      Ḣ=U̇−G Ẏ+(Gκ−ν)Ẋ−Ġ Y+(Ġκ+Gκ̇−ν̇)X,
    Z₂=⟨H,B⟩,              Ż₂=⟨Ḣ,B⟩+⟨H,Ḃ⟩,      Z₃=⟨B,B⟩.

Keep the other Z₀,Z₁ of 251. Use **the same nominal coefficients** for B,H,Ḣ as in 251, the midpoint of each full scalar interval after collecting terms in a given trace. Use the same rule for Ḃ. Reuse the corresponding functional errors of 251 and bound the added Ḃ error by summing

    max|z| ε_R + radius(z) ‖R_nom‖

for each coefficient z multiplying trace R. Reintegrate all required products from the degree-16 trace coefficients using nominal inner product 2π∫fg and 3.14159<π<3.14160. Enlarge each inner product between nominal vectors of norms at most n,m with errors e,f by n f+m e+e f. For Ḃ obtain the nominal norm bound by outward square root. For the other three reproduce their 251 norm bounds and require overlap of Z₀,Z₁,Z₂ with the 251 bounds. Use the stored 251 intervals for these three.

## Two different calibration effects

By 251 we have L_g=K/√(ρ Z₀) and a/L_g=4Δ Z₂/Z₀, so

    κ_s = (4π/Ṫ)[Δ̇/Δ+Ż₂/Z₂−2Z₁/Z₀],
    κ_o = κ_s + (4π/Ṫ)[K̇/K−Ṫ/(2T)−Z₁/Z₀].

The derivative of the common norm scaling cancels in the first line. The second line includes its effect. Independently check κ_o−κ_s=σ a/L_g by interval overlap. For the later near-node calculation also store

    D★=Z₂/Z₃,    E★=Δ/(2D★),    J★=1−Z₂²/(Z₀ Z₃).

Here D★=γ★−G, J★=(L_g/C₀)² in [242 notation](../242-trace/PLAN.md#setup) by projecting H onto B. Verify 0<J★<1, E★>0 and a/L_g=8 E★ (1−J★).

## Forecasts and disproof

1. Predict κ_o in (−12,−9) and κ_s in (12,15), both interval widths below .1. Test the two signs separately. Also predict E★ in (1.08,1.14) and J★ in (.08,.11). These targets assess whether the bounds might be useful for the one-unknown calibration problem.
2. Predict a **positive** omitted endpoint contribution to Δ̇ exceeding 2 and a **negative** change to each true logarithmic derivative relative to that omission, with magnitude exceeding 2. Check by both substitution and the analytic identity. As a separate control freeze the common value in a=L_g(a/L_g), predicting that this reverses the sign assigned to κ_o.
3. Use the two respective 250 implementations to reproduce the polynomial ray factors. Check all 78 steps against its error ledger and save the cumulative integrals in `rays.csv`. Record all final enclosures in `bounds.csv` and comparison margins in `controls.csv`. Store endpoints outward at 2⁻⁸⁰, keeping ray errors exact until output. Use independent polynomial operations and trace integrations in the two implementations.
4. Preserve missed forecasts. A failure of the input certificate, differentiability argument, product bounds or signed identities withdraws the dependent claims. A sign or precision miss can leave useful enclosures. This study does not itself establish whether four readings suffice, nor specify a finite starting frequency.
