# 262 · Critical error in four partially calibrated costs

[259](../259-single/) predicts two error regimes separated by an unknown multiple of 1/N². We ask how much error is needed before distinct periods can agree. We also test whether allowing a reported value at a zero of the denominator can change the answer.

Use the same [observation model and conventions](../259-single/PLAN.md#predictions) with four consecutive costs, unknown offset **or** unknown positive scale. Let I be a sufficiently small fixed closed interval with λ₀ in its interior. Compare two rules.

* With substitutions, at each B_n=0 permit an arbitrary real value or erasure, as in 259.
* For genuine readings require B_n≠0 in both explanations at every one of the four indices.

Define e_N(I) as the infimum budget ε in original cost units allowing two compatible candidates in I with N|λ−λ′|≥1/100. This fixed cutoff is smaller than any competing nonzero phase separation below. The use of an infimum does not assume attainability. We predict a positive limit

    N² e_N(I) → min_{λ∈I} c(λ).

Our prediction uses a finite list of candidate coefficients c(λ) at each λ. Near λ₀ the minimum should change with the substitution policy, even though the 1/N² scale stays the same. The calculations at the original launch estimate c(λ₀), also the limit as the neighborhood shrinks after N tends to infinity. No starting N or width for I is asserted.

## Put the noise in common units

Use f(t)=t for unknown offset or f(t)=log t for unknown scale at true positive costs. Write a for the ordinary amplitude in original units, A=f′(L_g)a and κ_f=d(log A)/dλ as in [258](../258-amplitude/). Calibration becomes an additive shift after applying f. If N²ε tends to b<∞ and the true cost tends to L_g, the error after applying f is at most

    [f′(L_g)b+o(1)]/N².

Conversely a signed adjustment bounded by (d+o(1))/N² in these transformed units can be realized by original-unit errors at most (d/f′(L_g)+o(1))/N². Both statements follow by the mean value theorem uniformly near the positive ordinary value. Thus at common ordinary positions one can shift the differences by a common constant and split any remaining discrepancy equally between the two transformed lists. A factor a/2 will appear in the necessary and achievable original-unit budget for a residual measured in units A/N².

Use [259](../259-single/PLAN.md) with its full checks. For a lower bound take compatible sequences with the prescribed separation and N²ε→b bounded. The coarse upper bound makes |λ_N−λ′_N|=O(1/N). Take a subsequence with common parameter limit λ∈I, limits of Nλ_N,Nλ′_N modulo one and

    N(λ_N−λ′_N)→H,      |H|≥1/100.

Write α=πλ. The phase argument of 259 applies at this λ by the short spacings and continuity of the strict derivative inequalities. There are only three cases. At four or three common ordinary positions the starting phases coincide, hence H is a nonzero integer. In the last case the limiting exceptional positions are (0,3) or (1,2).

## Four common ordinary positions

Use the [242 log cross ratio](../242-trace/PLAN.md#which-part-of-the-bias-survives) on the transformed readings. Its leading value is −log(4 cos²α), with derivative 2π tan α. The deterministic first correction at scale 1/N is continuous in the parameter and starting phase away from nodes, so its difference between the candidates is o(1/N). The observation error on each transformed entry, after normalization by N/A, is at most (b/a+o(1))/N. Write S=sin α and C=cos α. The gradient of the logarithm at the cotangents has absolute sum at most M=(1−2C²+C)/(S C) by 242. Thus

    2π tan α |H| ≤ 2 M b/a,        b ≥ b₄=a π tan α/M.

We will require some other attainable coefficient to be strictly below b₄. We do not need to show this bound is attainable.

## One shared exceptional position

At common exceptional position r use θ=(N+r)λ_N mod one and θ′=(N+r)λ′_N mod one, represented near zero. The [contrast argument of 259](../259-single/PLAN.md#three-common-ordinary-positions) gives θ−θ′=O(1/N) by the same inverse bound. Take a subsequence with N(θ−θ′)→d. For the remaining m=j−r set

    t_m=cot(mα),      h_m=1+t_m²,      v_m=κ_f t_m−π m h_m.

By the ordinary expansion, after subtracting the common terms f(L_g) for each candidate, the three transformed discrepancies multiplied by N²/A converge to

    H v_m − π d h_m.

Indeed the derivatives of the leading cotangents give those two terms, and the next-order coefficients tend to equal values. Take w from (1) of 259, orthogonal both to constants and to h. Then

    b ≥ b₃(r) = (a/2) |w·v| / Σ|w_m|.

This uses |H|≥1 and one error budget per list. With H=1 it is the exact best approximation by a constant and h. The error vector with entries sign(w_m)(w·v)/Σ|w_m| has the required inner product with w. The remaining vector is in the span of those two independent columns.

### Realize the bound using only genuine costs

Take a fixed interior target λ and any d≠0. We can approach the minimizing d arbitrarily closely in case it is zero. Write n=N+r and take

    λ_N=(k+1)/n+4z_A/(πn²),     λ′_N=k/n+4z_B/(πn²),     k=floor(nλ).

Use constants with z_A−z_B=πd/4 so the desired H=1 and d result. We need two distinct near-node positions of equal limiting cost. Write E=E★, β as in 259 and x=z_A+β, y=z_B+β. For x,y>0 the [245 profile](../245-five/PLAN.md#four-genuine-costs-can-be-indistinguishable) has equal values on opposite sides of its maximum exactly when

    1/x + 1/y = 1/E.

Indeed the two signed displacements Δ/x−D★ and Δ/y−D★ are then opposite. For any nonzero prescribed difference q=x−y take y=(2E−q+√(4E²+q²))/2 and x=y+q. Both are positive and neither equals 2E, so the profiles there have nonzero derivatives. They need not equal L_g.

Use a relative shift of the transformed lists cancelling g(λ_N)−g(λ′_N) and the optimal common constant times A/N² for this d, where g=f(L_g). Vary z_A near its selected value and keep the shift defined by the same rule. The shifted difference at the exceptional index converges uniformly to the difference of the transformed profiles with a simple zero there. The shift tends to zero uniformly. Thus we can choose z_A tending to the selected value with that difference exactly zero. Both costs stay defined since x,y>0. Split the three remaining discrepancies equally in transformed units. This attains b₃(r) in the limit, including the approximation by d≠0 if needed.

## Two different exceptional positions

Use the notation of (2)–(3) in [259](../259-single/PLAN.md#two-common-ordinary-positions). Let r<s be the two exceptional positions, i<j the other two, t=cot((i−r)α), u=cot((j−r)α), ω the derivative from (2). Use h_m for the value from (3), where m counts **defined** special costs in this case. This h_m is distinct from the three-position h above. Then

    H ∈ ℤ+(s−r)λ,
    b ≥ b₂(r,s,m) = (a/4) |(t−u)ω| dist(h_m−(s−r)λ,ℤ).

Indeed the mismatch of the two ordinary transformed differences multiplied by N²/A tends to (t−u)ω(H−h_m) by the expansion giving (3). Four original errors can affect this contrast. The bound therefore uses 1/4 instead of 1/2. If both special costs are genuine, m must be 2. Permitting replacements adds m=0,1. A special cost approaching a defined return has displacement E★−β. Only an actual zero B_n=0 allows the other limiting displacement −β. A blank at a distinct exceptional position cannot match the ordinary other list.

### Realize every permitted m

Choose k∈ℤ with k+(s−r)λ nearest h_m. Take n_A=N+r, n_B=N+s, k_A=floor(n_A λ), k_B=k_A−k. Use

    λ_N=k_A/n_A+4z_A/(πn_A²),     λ′_N=k_B/n_B+4z_B/(πn_B²).

Then H=k+(s−r)λ for bounded z_A,z_B. Its magnitude exceeds 1/100 by spacing. For each replacement position choose z tending to −β so B_n=0 **exactly**. Such a root exists by the scaled [245 response expansion](../245-five/PLAN.md#four-genuine-costs-can-be-indistinguishable), which tends to b₁(z+β) uniformly there before division, with b₁>0. For each genuine position start near E★−β, where its limiting cost equals L_g with a nonzero derivative.

Shift one transformed list by the mean discrepancy at i,j. This leaves residual discrepancies there equal and opposite. The shift tends to zero in C¹ as a function of any genuine special displacements, since those two positions are ordinary and the derivatives of the actual parameters in z are O(N⁻²). At each genuine special position require equality after shifting. The limiting equations are independent in their own z variables and have simple roots. The convergence is C¹ on small compact neighborhoods by 245. Existence follows, for example, by subtracting the residual vector multiplied by the inverse limiting Jacobian at the root from the current z vector. On a fixed small closed ball this is eventually a contraction into itself. Thus all genuine special readings can be matched exactly with displacements tending to their intended values.

At each B_n=0 use the allowed arbitrary value to agree with the other list. At i,j split each remaining transformed discrepancy equally. Its magnitude per list is one quarter the ordinary contrast mismatch. This gives the stated limit for every permitted b₂. The same reasoning applies if neither special position requires a displacement adjustment. All relative shifts tend to zero, so in the scale case the relative gain tends to one.

## The threshold and proposed controls

Define c as the minimum of the four b₃ and the permitted b₂ entries for the instrument. These quantities are continuous near λ₀, using distances to integers rather than nearest integers themselves. All required denominators are separated from zero by [259](../259-single/), and c is positive there. Require c<b₄ at λ₀, which persists locally. Every sequence of compatible pairs with bounded N²ε then has liminf of N²ε at least the minimum c on I, by the preceding alternatives along convergent subsequences. Approximate infima suffice, for example within N⁻³. The constructions give the matching limsup at any interior target. Approximation by interior targets gives the same bound at an endpoint of I. The same proof works for I shrinking symmetrically about λ₀ with half-width going to zero slower than 1/N, giving limit c(λ₀).

### Forecasts before 258 and 259 scoring

These predictions use rough hand estimates based on the [249 exploratory calculation](../249-calibrated/PLAN.md#prior-calibration), 251, and 259's formulas. The numerical margins, especially the unknown offset cases, could be too narrow. Require all prerequisites including both replays of 258 and 259 for any dependent result.

1. Predict b₄>6 and a verified smaller attainable coefficient for each rule. For unknown scale with genuine readings predict a minimum at the shared exceptional position 1 or 2, tied by reversing the three offsets m and negating v. Predict the value between 1 and 3. For unknown offset with genuine readings predict a minimum at distinct positions 0 and 3, with value below 1.
2. When arbitrary substitutions are allowed predict a **strict reduction** for each instrument. Expect the unknown offset minimum at (1,2) with m=0 and below .4, and the unknown scale minimum at (0,3) with m=1 and below 1. Check the intermediate policy allowing at most one substitution between both candidates. Predict it already reaches the substitution threshold for scale but stays strictly above it for offset.
3. Use 236 `constants.csv` for sine and cosine, 251 `bounds.csv` for a, 258 `bounds.csv` for κ and E★, and 259 `constants.csv` for cotangents, ω and distances. Use 3.14159<π<3.14160. Verify that every recorded distance bound used here is positive. Recompute each from the shifted interval and its adjacent integers. Compare the b₃ formula against the direct three-row minimax problem via overlap of an independent two-column fit with prescribed weighted residual. For a shared special position check the positive equal-height construction numerically at q=1 and q=−1 using the identity xy=E(x+y) and verify the two positions straddle 2E. Test the incorrect choice y=2E with each q and predict different heights.

4. Use independent rational interval implementations, with outward stored bounds at spacing 2⁻⁸⁰, recording `cases.csv` and `controls.csv`. For the fit use H=1 and the error vector given above, fitting the two rows with the greatest nominal difference of h, breaking ties lexicographically. Check inclusion of the third row and overlap of the resulting maximum absolute error with the dual optimum. Identical h values for opposite labels are algebraically equal. Treat their difference in w as exact zero. Test strict separation of predicted winners from every alternative apart from the stated symmetry. Keep all misses. A missed ranking can leave the formula and broader intervals valid. Failure of c<b₄, a required lower bound, or attainability withdraws the corresponding sharp conclusion. This calculation concerns the onset of ambiguities separated by at least 1/(100N). It does not give a finite-noise reconstruction algorithm or the complete uncertainty at other separations.
