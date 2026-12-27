# 263 · First ambiguity in five costs with neither scale nor offset known

[245](../245-five/) identifies a crossing time from five consecutive costs with an unknown common positive scale and unknown additive offset at errors up to 1/N². Can a genuine pair of waves defeat this rule at a larger constant times 1/N²? Could four ordinary positions miss a match hidden by the fifth, especially if a near-node reading can be replaced? The answer would also test the shared-exception argument of [262](../262-threshold/) under a different calibration.

Use [245 data](../245-five/PLAN.md#what-the-observer-knows) at indices N through N+4, error ≤ε in original units before calibration. For a sufficiently small fixed closed interval I about the original λ₀=T(0)/(4π), let e_N(I) be the infimum error allowing the same measured list at λ_N,λ′_N∈I with N|λ_N−λ′_N|≥1/100. Test two policies, requiring every cost defined, or permitting an arbitrary value or erasure at B_n=0. We predict **the same sharp coefficient** in both policies. Its local value should be between 3 and 4. We also predict that either knowing the gain or knowing the offset would raise this coefficient strictly for these five positions.

The earlier 245 and 251 runs and the algebraic estimates behind 258, 259 and 262 guided the tests. These predictions use no scored data from those last three studies. Require the earlier proofs of smoothness and the ordinary and special expansions in 239, 242, 245. Use the full checked amplitude a of 251. Only the tests with a calibration held fixed require the two logarithmic derivatives κ_o, κ_s of 258.

## Reducing all possible explanations to four regular positions

Take any compatible sequence with N²ε→b finite and the specified separation. Use the first [245 comparison](../245-five/PLAN.md#two-candidates-must-share-four-ordinary-positions). Its constants may depend on a fixed upper bound for N²ε. Three positions are ordinary for both lists by spacing. The ratio of their differences cancels both calibration constants and determines N(λ_N−λ′_N) modulo one up to O(|λ_N−λ′_N|+1/N). Shrink I once so that any exceptional positions must agree for large N, leaving at least four positions ordinary on both lists.

Take any four such positions i<j<k<l with three gaps d. As in 245 write

    R(x)=log |(x_i−x_j)(x_k−x_l)/[(x_i−x_k)(x_j−x_l)]|,
    ψ_d(λ)=log |sin(d₁α) sin(d₃α)/[sin((d₁+d₂)α) sin((d₂+d₃)α)]|,
    α=πλ.

The leading ordinates t_j=cot(π(N+j)λ) give R(t)=ψ_d(λ). The error of R on the noisy readings is O(1/N), and ψ_d′ stays away from zero. Thus |λ_N−λ′_N|=O(1/N). Pass to subsequences with common parameter limit λ and starting phases Nλ_N,Nλ′_N tending to the same point modulo one. Then H=lim N(λ_N−λ′_N) along a further subsequence is a nonzero integer. There is either no limiting exceptional index or exactly one common r.

Choose four limiting ordinary positions. The 242 expansion gives, separately for each list and up to affine normalization of its readings,

    t_j + [−j t_j + (B+C t_j²)/a]/N + ξ_j/N + O(N⁻²),
    |ξ_j|≤b/a+o(1).

Here B,C denote the two smooth second-order coefficients in 242, and a>0 is the first-order amplitude. In the deterministic terms use each actual candidate's parameter and phases. Differences are bounded away from zero, so the first correction to R from the deterministic terms has the same limit in both lists after multiplication by N. With w=∇R(t) evaluated at the limiting ordinates we must have

    |H ψ_d′(λ)| ≤ (2b/a) Σ |w_j|.

If all five positions are ordinary use the first four. By the 242 gradient estimate this gives

    b ≥ b₄(λ) = a π sin²α /(1−2 cos²α+cos α).

No gain, shift or phase perturbation model was imposed on the fifth reading in this bound.

## A common exception leaves one contrast

If the common exceptional position is r, write m=j−r at the other four positions and use limiting ordinates t_m=cot(mα), h_m=1+t_m², v_m=−π m h_m. Use w=∇R(t) in this order. Its entries sum to zero and annihilate both t and t² by the divided differences in 242. Also

    w·v = ψ_d′(λ).

This follows by differentiating R at t_m along λ with the exceptional phase held fixed at zero. In particular

    b ≥ c_r(λ) = (a/2) |w·v| / Σ|w_m|.

All four w entries are nonzero since the t values are distinct. At H=1 the error e_m=sign(w_m)(w·v)/Σ|w_j| is the unique least-maximum residual of v modulo the span of 1,t,h. Indeed it attains the bound, since w annihilates v−e and these three columns are independent by polynomial interpolation. Equality in the absolute sum bound forces every entry with its given sign. Thus there are unique z,B₁,d₀ such that

    v_m − e_m = z + B₁ t_m + π d₀ h_m.                         (1)

The constants need not match the second-order bias coefficients of the wave. They describe a relative offset, a relative scale and a small phase change between the two explanations.

## A genuine pair realizes the bound

Take a fixed interior target λ, n=N+r, k=floor(nλ), and

    λ_N=(k+1)/n+4z_A/(πn²),    λ′_N=k/n+4z_B/(πn²).

Then H=1 and the limit of N times the difference of phases nλ_N,nλ′_N represented near zero is d=4(z_A−z_B)/π. Start with d=d₀ if nonzero, otherwise approximate it by nonzero d. Use separate centering and scaling in the two lists. Write X for the list with the first parameter and Y for the second, after individually subtracting the respective L_g and dividing by the respective positive a.

Use X and z/N²+(1+B₁/N)Y as the two calibrated predictions. They are admissible for large N. At each regular position

    N² [X_m − z/N² − (1+B₁/N)Y_m] → v_m − π d h_m − z − B₁ t_m.

Indeed the difference of the two cotangent arguments in radians modulo π is π(m+d)/N+o(1/N). The second-order biases converge to the same values. These limits approach e_m as d approaches d₀.

At the exceptional position the two limiting transformed readings must agree, but they need not vanish. Use the [245 scaled response](../245-five/PLAN.md#four-genuine-costs-can-be-indistinguishable). Put x=z_A+β, y=z_B+β and E=Δ/(2D)>0 with D=γ★−G in 242. The original costs have equal finite limits on opposite sides of the maximum if x,y>0 and

    xy=E(x+y),     x−y=q=πd/4.

Take y=(2E−q+√(4E²+q²))/2, x=y+q. These points straddle 2E with nonzero profile derivatives. This uses the same construction as 262. The difference of the special transformed costs, including the new relative gain and shift, converges uniformly in z_A near the indicated point to a function with a simple zero. The 245 expansion applies before division on any compact finite displacement interval, and the limiting denominators at these points are nonzero. Choose z_A varying with N and tending to its indicated value so the match is exact, keeping z_B fixed. This leaves all four regular limits unchanged.

At the regular positions report the midpoints of the two predictions. Undoing each candidate's calibration to express its error in original units multiplies by a+o(1). This reaches c_r as a limiting upper bound, taking d→d₀ afterwards when necessary. Each actual cost was defined. A mere replacement cannot do better by the lower bound.

## Threshold and tests against a missed match

Let c=min_r c_r. Require c<b₄ at λ₀. This persists locally by continuity. Then on every sufficiently small fixed closed interval I about λ₀ we predict

    N² e_N(I) → min_{λ∈I} c(λ).

The lower bound follows on all subsequences using infima to within N⁻³. The construction works for every interior point and these approximate endpoints. With symmetric neighborhoods shrinking more slowly than 1/N the limit instead equals c(λ₀). The predicted minimizing positions are r=1 and r=3, tied by reversing the indices, changing t and v to their negatives in reverse order. In (1) this leaves B₁ unchanged and negates z,d₀.

**Could either calibration constant be held fixed without increasing c?** If the exact threshold were approached on a sequence with one known constant, the all-ordinary bound would rule out five regular positions. At a minimizing shared r the integer H has magnitude one and can be taken as one by exchanging candidates. The triple phase estimate above makes d bounded along the sequence. More explicitly, with θ,θ′ the phases nλ_N,nλ′_N represented near zero, N(θ−θ′) is bounded, and we can take its limit d.

After converting both predictions to X units the comparison has the form X against U+VY, including transformed errors O(N⁻²). On regular positions the two normalized lists differ by O(N⁻²) while their internal differences have size at least a constant times 1/N. Therefore V=1+O(1/N) and U=O(1/N²). Take limits of N(V−1) and N²U. The same ordinary comparison now forces (1), including the unique values of B₁ and d₀. In physical units the relative gain and shift are

    V_phys = V a(λ_N)/a(λ′_N),
    U_phys = L_g(λ_N) + a(λ_N) U − V_phys L_g(λ′_N).

Thus N(V_phys−1)→B₁+κ_o and N U_phys/L_g→−(B₁+κ_s), using [258](../258-amplitude/). Both limits must be nonzero for the strict increase claim.

As an independent challenge take each triple among those four regular positions. For fixed gain use κ_o and for fixed offset use κ_s. By the same difference argument as 262, with f respectively the identity and logarithm, their transformed discrepancies after removing common terms and scaling have leading vector v+κ_f t−πd h at H=1. For a triple i,j,k of offsets m use weights W=(h_j−h_k,h_k−h_i,h_i−h_j). Its necessary coefficient is at least

    (a/2) |W·(v+κ_f t)| / Σ |W_m|.                             (2)

This lower bound is multiplied by |H| if that integer differs from one in magnitude. Positions forming a consecutive four with the exception within them must reproduce 262's three-regular formula. We rederive it here using the 259 cotangents and no stored 262 outputs. Dropping the shared exception itself would leave four generally nonconsecutive observations. Applying the four-consecutive lower bound b₄ to those would be incorrect. These checks target two possible errors, overlooking a calibration constraint and transferring a contrast to different labels.

## Predictions and rejection

Use two exact rational interval calculations, outward endpoints at spacing 2⁻⁸⁰ for stored results. Use 236 sine and cosine, 251 a, 258 κ_o and κ_s for the known-constant challenge, and the 259 cotangents for indices 1…3. Form cot(4α) by doubling cot(2α). Use 3.14159<π<3.14160. Record coefficient intervals in `cases.csv` and margins in `controls.csv`.

1. Predict b₄>6. For all five r check all denominators and evaluate w by the signed divided differences +,+,−,− of 245. Compare w·v with ψ_d′ computed directly for the corresponding gaps, requiring overlap. Also check annihilation of 1,t,h. Predict the reversal ties and strict separation of the two interior minima r=1,3 from every other c_r. Predict 3<c<4.
2. Solve (1) on the first three rows and check the fourth by residual inclusion. Compare the maximum absolute residual with the direct contrast optimum. Verify the explicit equal-height profile identity at the fitted d₀ for r=1 and 3, predicting nonzero d₀.
3. At r=1 and 3 predict |B₁+κ_f|>5 for each instrument. Test (2) on every triple in each case. Predict that at least one triple per r and instrument strictly exceeds c_r, and that at least one triple overall gives a weaker bound than c_r. This would illustrate why selecting only one subset in advance can miss a constraint. The lower bound for the fully uncalibrated list and its attainment do not require these tests.
4. A failed fit or separation takes precedence over a predicted ranking. Preserve every miss. The formula for c survives a missed ranking if some rigorously attainable bound is below the all-ordinary bound. If a required regularity, calibration, phase or existence argument fails, withdraw its dependent claims. No finite starting index or reconstruction procedure is asserted. This comparison uses limits of optimal perturbation costs, with the limits taken separately for each fixed harmonic.
