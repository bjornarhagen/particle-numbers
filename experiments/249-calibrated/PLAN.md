# 249 · How much would calibration buy?

[245](../245-five/) needed five consecutive costs when the instrument had an unknown positive scale and unknown offset. Here we predict three would suffice **if** both are supplied, under one explicit derivative test on the original launch. We also try to prove two cannot suffice even then. The derivative test itself will remain open in this study.

## Data and claims

Use the same [232 family](../232-subsequences/PLAN.md#background-and-claims), order of limits, frequency labels N+j and convention for B_{N+j}=0 as in [245](../245-five/PLAN.md#what-the-observer-knows). In particular T is the crossing time of the unperturbed reference for that member of the family, λ=T/(4π) varies in a sufficiently small closed interval around λ₀, and α=πλ. Each further-perturbation cost L_n is taken at fixed n before comparing frequencies. If that cost is defined by the earlier formula we observe L_n plus an error bounded by ε, in original units. At an undefined cost allow an arbitrary real value or an erasure.

Use the [242 expansion](../242-trace/PLAN.md#the-exact-traces-give-one-more-order) at ordinary indices, where nλ stays a fixed positive distance from integers,

    L_n(λ)=L_g(λ)+a(λ) cot(π nλ)/n+O(1/n²),     a>0.

Let σ(λ)=L_g′(λ)/a(λ), with derivative in **λ**, not in the sine amplitude c. All scalar functions are smooth by [239](../239-unwrap/PLAN.md#smooth-scalar-costs-on-the-varying-family).

* **Unconditional lower bound.** Two consecutive calibrated readings can be exactly equal on two real launches whose crossing times approach distinct targets, even using defined costs everywhere. If either the scale alone or the offset alone is unknown, the same is possible with three readings. All lower bounds allow calibrations arbitrarily close to the identity in a fixed open neighborhood.
* **Conditional upper bound.** If σ(λ₀)<−2.6, predict that three consecutive calibrated readings identify λ exactly at zero error. For any sufficiently small positive ε the worst admissible parameter uncertainty is then bounded above and below by positive constants times ε. This applies for all sufficiently large N, uniformly even when ε depends on N. There is no restriction to ε≤1/N² here.

Uncertainty is the supremum of diameters of the compatible parameter sets, as in 245. We assume the entire cost model known and ideal access to these limiting optima, without claiming an effective search or starting index.

## Prior calibration

A short exploratory binary64 calculation informed the derivative threshold and choice to investigate three readings. At c=±10⁻⁴ in i[(2+c) sin(x/4)+sin(x/2)] it used 128 spatial sites, Fourier second derivatives with nodal cubic, and classical fourth-order Runge–Kutta on field and velocity. Use M=128 or 256 time steps through T. Estimate T initially by 4.8707084491−2.212c, perform one Newton correction from R=Re u and R_t at that endpoint, then integrate again. Interpolate spatially by the Fourier sum at x=jT/M.

Use trapezoidal sums for the [230 ray coefficients](../230-resonance/PLAN.md#a-two-term-expansion) and the edges of the [221 characteristic triangle](../221-adjoint/PLAN.md#characteristic-coordinates-and-greens-identity), with D=T, no time rescaling, M subdivisions per side. Update each cell by the mixed difference with the mean of the four matrix-times-vector corner values, solving the last corner implicitly. Use trapezoidal trace products. With H=I−G B the estimates use L_g=K/‖H‖ and a=4Δ L_g ⟨H,B⟩/‖H‖² from 232 and 242. Take the secant in λ divided by the mean a.

| M | Mean L_g | Mean a | Secant | Ratio |
|---:|---:|---:|---:|---:|
| 128 | .330325 | 2.65636 | −8.05365 | −3.03184 |
| 256 | .330990 | 2.66080 | −8.07585 | −3.03513 |

This pilot has **no rigorous error bounds**. A future test of σ requires genuine derivative enclosures. Its apparent margin motivated the sufficient threshold −2.6 and the stricter challenge to it below.

## Fewer readings really can coincide

For two readings use the [endpoint construction](../245-five/PLAN.md#four-genuine-costs-can-be-indistinguishable) with n_A=N, n_B=N+1. Aim at distinct interior targets λ_A,λ_B near λ₀. On path X take

    λ_{X,N}(w_X)=floor(n_X λ_X)/n_X+4w_X/(π n_X²),    w_X∈J_X.

As in 245, at its own special position s_X=n_X−N the cost converges in C¹ to the increasing H_X(w_X) of [232](../232-subsequences/PLAN.md#the-cost-as-a-function-of-phase), here distinct from the functional H in the pilot. Its endpoint values straddle L_g(λ_X) strictly. Every other reading converges in C¹ to L_g(λ_X), since the λ derivatives at ordinary positions are bounded and ∂λ_{X,N}/∂w_X=O(N⁻²). All costs stay defined for large N.

By continuity, for targets close enough to λ₀ each special profile also straddles the other target's ordinary limit strictly. For each w_B solve equality of the first readings, obtaining a continuous w_A(w_B) by strict monotonicity. Then the second readings agree for some w_B by opposite endpoint signs. Both exact equalities hold in original units, with the two times approaching the two distinct targets.

For three readings take n_A=N, n_B=N+2. Write L_j^X for the cost at N+j on the corresponding path. In the offset-only case subtract L₁^X from every reading in each list. In the scale-only case divide by L₁^X, which tends to the positive value L_g(λ_X). The middle transformed entries agree exactly. Each ordinary endpoint tends uniformly to 0 or 1 respectively, and the special endpoint still straddles it with strict positive derivative. The same two equations therefore admit a solution by monotonicity and continuity. For actual measurements leave the first calibration unchanged. Give the second offset L₁^A−L₁^B or scale L₁^A/L₁^B respectively. Those calibrations can stay as close to the identity as desired by first selecting sufficiently close distinct targets.

## Why three calibrated costs should work

Assume σ(λ₀)<−2.6 and shrink the interval to keep that strict. Then L_g′ is negative and bounded away from zero. Keep λ in (.387,.388) and the strict spacing of 245 for m=1,…,4. Use δ=1/50. Each candidate has at least two ordinary positions with phase at distance ≥δ from an integer. Thus the median of three reported values, replacing an erasure by zero, differs from L_g by at most ε+M/N with a uniform M. Two compatible candidates λ and λ′ must satisfy

    |λ−λ′| ≤ C(ε+1/N).

We claim that for **every sequence** of compatible pairs as N→∞ with N ε→0,

    N(λ−λ′)→0.

Take subsequential limits of the bounded scaled differences and of both parameters and phases. Write λ̄ for the common parameter limit and D for the limit of N(λ−λ′). Set ᾱ=πλ̄. Write p and q for limits modulo one of Nλ and Nλ′, so D=p−q modulo one.

Among j=0,1,2 call a position exceptional for p if p+jλ̄=0 modulo one. There is at most one such position, and similarly for q. At every common nonexceptional position both phases stay a fixed positive distance from integers on this subsequence. The ordinary expansion works with any such fixed positive distance. Subtract the two costs and multiply by N/a(λ̄). The measurement errors vanish at this scale. We obtain

    σ(λ̄) D + cot(πp+j ᾱ) − cot(πq+j ᾱ)=0.                 (1)

If p=q then D=0 since σ≠0. Suppose p≠q. Equality of the cotangent differences at any two common nonexceptional positions j,k implies

    p+q+(j+k)λ̄=0 modulo one.

Indeed the common numerator sin(π(q−p)) is nonzero, so the two products of sines in the denominators agree. Expanding as cosines gives the displayed congruence since (j−k)λ̄ is not an integer. This rules out three common positions.

When only one position r is exceptional, exchange candidates if necessary so that p=−rλ̄ modulo one. The other two positions have sum 3−r. The congruence forces q=−sλ̄ modulo one with s=3−2r. Thus r=1 would imply q=p. For r=0,2 the unordered pairs are {0,3} and {−1,2}. With two distinct exceptional positions we simply have two different r,s from {0,1,2}. Sort every pair as r<s by exchanging p,q if needed. In all cases write t_m=cot(m ᾱ) for nonzero m used below. Then

    D∈ℤ+(s−r)λ̄,        −σ(λ̄) D=t_{j−r}−t_{j−s}.

Since −σ is positive, the sign of the difference fixes the sign of D. The smallest allowed magnitude in that direction gives the largest possible value of −σ.

| (r,s) | Allowed j | Difference | Smallest possible magnitude of D |
|---|---|---|---|
| (0,1) | 2 | t₂−t₁<0 | 1−λ̄ |
| (1,2) | 0 | t₂−t₁<0 | 1−λ̄ |
| (0,2) | 1 | 2t₁>0 | 2λ̄ |
| (0,3) | 1,2 | t₁+t₂<0 | 2−3λ̄ |
| (−1,2) | 0,1 | t₁+t₂<0 | 2−3λ̄ |

We predict at the original parameter that every ratio of absolute difference to smallest permitted magnitude is <2.6. The strict inequalities persist on a sufficiently small interval. This contradicts the assumed derivative condition in every remaining case. Therefore all subsequential limits D equal zero.

## Uniform error bounds

The sequence argument implies there are η>0 and N₀ for which ε≤η/N and N≥N₀ force N|λ−λ′|<δ/4. Otherwise choose counterexamples with η tending to zero and N tending to infinity. Take an ordinary position of the first parameter. On the entire segment between candidates its phase is at least δ/2 from an integer for large N. By [239](../239-unwrap/PLAN.md#uniform-identification-on-the-correct-branch),

    L_n′=L_g′−π a csc²(π nλ)+O(1/n).

So it is strictly decreasing there with derivative bounded away from zero. The mean value theorem bounds |λ−λ′| by a uniform constant times ε, including equality at ε=0. For ε>η/N the initial median bound suffices with a larger constant.

For completeness the matching lower bound extends beyond the noise regime in 239. Choose λ in the interior with Nλ=1/10 modulo one, within 1/N of λ₀. All three phases stay at distance >.09 from integers. For ε≤1/N use a second parameter λ+hε, with h>0 small enough that all three phases stay at distance ≥δ throughout. Their uniform derivative bound permits a fixed h for which each cost changes by at most 2ε.

For larger noise choose h small enough also that h sup|L_g′|≤1. For ε≥C₁/N with C₁≥max(2/h,2M), take displacement floor(hN ε)/N. It is at least hε/2. The phases are ordinary at both parameters since their starting phases are identical and the parameters stay in (.387,.388). We restrict ε to a sufficiently small fixed interval to keep the second parameter within the allowed neighborhood. Each cost differs by at most ε+2M/N≤2ε. For intermediate ε use the first example with 1/N in place of ε. Its separation h/N is at least hε/C₁. In all cases giving the componentwise midpoints as readings provides two compatible candidates at least a constant times ε apart.

## Arithmetic checks and failure rules

Use [232](../232-subsequences/constants.csv) λ₀ and [236](../236-ordinal/constants.csv) sine, cosine and a. Use two independent rational implementations. Round stored bounds outward at spacing 2⁻⁸⁰. Keep the complete intervals in `constants.csv` and margins and failures in `controls.csv`. These arithmetic tests involve the true original parameter enclosures. They do not test the derivative assumption.

1. Verify the branch, positivity of a, spacing m=1,…,4 with distance >5δ and the 1/10 construction with distance >.09 for j=0,…,2. Recover t₁,t₂ from sine and cosine and check t₂−t₁=−1/sin(2α) by interval overlap.
2. Enumerate all exceptional pairs and common positions from the argument. Check the exact signs at λ₀, the adjacent integers bracketing each allowed shift, and the ratio in the table for every eligible position. Predict the largest ratio in (2.5,2.55), attained only for adjacent exceptional positions. Predict that each of the other ratios is below 1.1.
3. Compare two possible sufficient thresholds for −σ. Predict 2.6 strictly above every upper endpoint. As a negative control, 2.5 should fall below at least one lower endpoint. For that row, substituting exactly the largest allowed ratio for −σ should make (1) consistent with the nearest signed shift. Test zero inclusion. This illustrates where the leading-order exclusion would fail. It does not construct an actual launch with that derivative, or show that equality of the leading terms forces equality of the costs.
4. A missed magnitude stays recorded. If any ratio reaches 2.6 or if the corresponding analytic argument fails, withhold the three-reading conclusion with that threshold. The two-reading and one-unknown-calibration lower bounds depend only on the limiting endpoint argument and the earlier studies. Record the derivative criterion as an **unresolved prerequisite**, irrespective of the numerical controls.
