# 242 · Why one group of twelve can be enough

In [239](../239-unwrap/) we expected a direct rounding method to fail somewhere on the synthetic sweep. That prediction missed. A possible explanation arose **after 239 was frozen but before seeing its data**. Fourier coefficients of the exact backward traces have a structured next term. It might cancel out of the cross ratio, leaving only a small phase bias.

The new prediction is stronger than a fit to that sweep. For the original wave and its nearby family, a single group of **twelve consecutive limiting costs** should give an estimate of the crossing time with error O(1/N²), even with arbitrary observation errors bounded by **5/N²**. The value 5 was chosen using the size of the estimates in [236](../236-ordinal/constants.csv). We also predict a precise cancellation and test how a different kind of second-order term would break it.

## Setup

Use the same family, branch, order of limits, undefined-entry convention and local minimax setting as in [239](../239-unwrap/PLAN.md). Write

    λ=T/(4π),    α=πλ,    S=sin α,    C=cos α,
    F(r)=K/√[S₀²+A²(r−γ★)²],    L_n=F(I_n/B_n).

Here A=‖B‖* and all coefficients refer to the chosen member of the [232](../232-subsequences/) family. Use its notation G=i₁/b₁, β=b₂/b₁, Δ=(i₂−G b₂)/b₁>0, D=γ★−G>0, L_g=F(G), a=4Δ F′(G)>0. The letter C here denotes the cosine. Write C₀=K/S₀ for the unrestricted peak cost.

Take y_n for n=N,…,N+11 with |y_n−L_n|≤η/N² at defined entries and arbitrary values or erasures at B_n=0. Keep a small closed parameter neighborhood as in 239, on which 0<α<π/2, sin(3α)<0, and mλ stays at least 3δ from integers for m=1,…,11 for some δ>0. At most one of the twelve indices has phase nλ within δ of an integer. Call the others ordinary.

## The exact traces give one more order

Apply the [221 identity](../221-adjoint/PLAN.md#characteristic-coordinates-and-greens-identity) to the exact backward solutions on the fixed triangle from [239](../239-unwrap/PLAN.md#smooth-scalar-costs-on-the-varying-family). For either B or I, including its moving-event term, the cosine response has the form

    V_n=∫_{−T}ᵀ v(x) cos(qx) dx,      q=n/4,

with v(x) one half the second component of the corresponding trace at z=x/T. We may replace v by its even part. All needed derivatives on the **closed support interval from inside** are uniformly bounded. Indeed the solution is the sum of smooth corner and edge primitives and a rectangular integral of a smooth coefficient times the continuous solution. Differentiating once on each axis gives continuous first derivatives up to the edges. Repeating this argument inductively gives pure derivatives from one boundary integral and mixed derivatives from the equation. Bounds are uniform on compact sets of parameters by the integral estimates of 239. The same argument applies to parameter derivatives. The trace need not match zero continuously outside this interval.

Repeated integration by parts now gives

    V_n=v₁ h/q + v₂ g/q² + v₃ h/q³ + O(q⁻⁴),
    h=sin(qT),    g=cos(qT),
    v₁=2v(T),     v₂=2v′(T),     v₃=−2v″(T).

Use four integrations so the remainder consists of an endpoint term and one bounded integral of order q⁻⁴. The first two constants necessarily match [230](../230-resonance/PLAN.md#a-two-term-expansion), by first comparing q times the two expansions on a subsequence where |h| stays bounded away from zero, then comparing q² times the difference on a subsequence where |g| stays bounded away from zero. Both exist since consecutive phases differ by α, separated from multiples of π. For the same reason, differentiating the trace expansion gives an alternate justification for the derivative estimate of 239. In fixed coordinates x=Tz a parameter derivative costs at most one factor q on the remainder. The identities of the coefficients hold throughout the small neighborhood.

For ordinary phases let t_n=cot(πnλ). Dividing the B and I expansions by h/q, then dividing one by the other, gives

    I_n/B_n=G + Δ t_n/q + (J−βΔ t_n²)/q² + O(q⁻³),
    J=(i₃−G b₃)/b₁.

Since b₁>0, Taylor expansion of the scalar cost gives

    L_n=L_g+a t_n/n+(b+c₂ t_n²)/n²+O(n⁻³),
    b=16 F′(G) J,
    c₂=16 [−βΔ F′(G)+Δ² F″(G)/2]
      =4a [−β + Δ(2−3(L_g/C₀)²)/(2D)].

The last equality uses F″(G)/F′(G)=[2−3(L_g/C₀)²]/D. We need neither the value nor the sign of b or c₂.

## Which part of the bias survives?

Take one ordinary group at m=N,N+4 or N+8. Within this group use j=0,1,2,3, θ=mα, t_j=cot(θ+jα). Write y_{m+j}=L_{m+j}+e_j/N², |e_j|≤η. Scaling the observations about L_g by m/a gives

    x_j=t_j+[−j t_j+(b+c₂ t_j²+e_j)/a]/m+O(1/m²).

The scale and offset do not affect the cross ratio

    r(x)=(x₀−x₁)(x₂−x₃)/[(x₀−x₂)(x₁−x₃)].

At t this equals r₀=1/(4C²)>1/4. All relevant differences are bounded away from zero uniformly on ordinary groups, so log r is smooth near t. For a perturbation vector v, the first variation of log r is

    Q(v)=d₀₁+d₂₃−d₀₂−d₁₃,     d_ij=(v_i−v_j)/(t_i−t_j).

Constants, t and t² all give Q=0. In particular d_ij=t_i+t_j for v=t², so the cancellation is exact in the first variation. In contrast Q(t³)=(t₀−t₃)(t₁−t₂)≠0 for the present α.

Put u=2θ+3α and p=−sin(3α)/S=1−4C²>0. For v_j=−j t_j,

    d_ij=−(i+j)/2 + (j−i) sin(2θ+(i+j)α) / [2 sin((j−i)α)],
    Q(v)=−2S sin u.

Indeed the constant parts cancel, leaving sin u times cos(2α)/S−2C/sin(2α). For the noise let h_j=sin²(θ+jα). Collecting coefficients of v_j in Q and using the difference of cotangents gives

    ∇ log r(t) = (h₀, p h₁, −p h₂, −h₃)/sin(2α).

The sum of absolute coefficients is

    [1−2C²+C cos u]/(S C).

Here one uses h₀+h₃=1−cos(3α)cos u and h₁+h₂=1−C cos u. Thus the signed noise contributes at most η times this sum divided by a to the coefficient of 1/m.

The inverse λ=arccos(1/(2√r))/π has derivative 1/(2π tan α) with respect to **log r** at r₀. Combining the two first-order estimates, and maximizing the sine and cosine terms together by Cauchy–Schwarz, gives

    N |λ̂−λ| ≤ W(η)+O(1/N),
    W(η)=[η(1−2C²)/(a S C)+√(4S²+(η/(a S))²)]/(2π tan α).

This is a sufficient bound for each ordinary group. It need not be the best threshold for a median. We predict W(1)<.20 and W(5)<.49 at the original wave, and hence W(5)<.5 on a small neighborhood.

## One-window reconstruction

Use exactly the group ratios, median r, L_g-independent estimate E_N and circular phase p_N of [239](../239-unwrap/PLAN.md#a-direct-estimator). Only the first twelve observations are used. The median lies between the two valid ratios, and the inverse above is increasing, so the W bound holds for E_N. The phase argument gives that p_N differs from Nλ modulo one by O(1/N), since that argument only requires errors O(1/N²) at the twelve entries. Thus when W(η)<.5 the estimate

    [p_N + round(N E_N−p_N)]/N

has error O(1/N²). This is exactly the direct control in 239. The margin may be small, so no effective starting index is asserted. The uniform proof includes the case of one arbitrary entry at an undefined cost. No guarantee is made with additional erasures.

For the family with its full cost model known, any two compatible parameters are now within O(1/N²) by the first-window estimator. The final derivative argument of 239 needed only three well-spaced ordinary observations in that first group of twelve. Hence the same exact injectivity and error O(ε_N) follow here for observation errors at most ε_N≤5/N². The [separate lower bound of 239](../239-unwrap/README.md#further-deduction-after-the-plan-was-frozen) extends to this larger fixed factor by taking the separation a sufficiently small multiple of ε_N.

## Numerical tests

Use two independent exact rational implementations. All precision decisions and prior calibrations stay as stated. Keep every failed forecast and all unavailable ratios.

1. From [236](../236-ordinal/constants.csv) use S,C,a for the original wave. Verify 1−4C²>0, the required branch and spacing and the W predictions. Include η=0 and 6, predicting W(6)'s upper endpoint exceeds .5 under the existing enclosures. That comparison is about the limits of this calculation. Use the [232](../232-subsequences/constants.csv) D, Δ, β, G, C₀ and L_g enclosures. Check overlap with the values of Δ,β,G recomputed directly from [230](../230-resonance/bounds.csv) by interval operations. Evaluate c₂ from the final expression above. Expect its interval to contain both signs. Use 230's π endpoints. Save in `constants.csv`.
2. Test the first-variation identities on rational cotangents. Let v=cot α=3/8, so p=(1−3v²)/(1+v²) and sin(2α)=2v/(1+v²). Take t₀ in {−3,−1,−1/4,0,1/2,1,7/3}, building the remaining three by t_{j+1}=(vt_j−1)/(t_j+v). Check all denominator differences and the leading cross ratio. Test Q on the first four powers starting at exponent zero. Require the predicted nonzero value at exponent three and compare the coefficients of each coordinate to the gradient formula. Check Q(−j t_j) and the noise coefficient sum against the trigonometric expressions. All are rational, for example S sin(3α)=(3v²−1)/(1+v²)² and S cos(3α)=v(v²−3)/(1+v²)².
3. In `trials.csv` use the same seven starting values. Take m=N at 4096 and 2²⁴, a=9/4 and

       y_j=1/3 + a t_j/(N+j) + [2−3t_j²+e_j]/(N+j)².

   At each setting test e=0 and all sixteen corner vectors e_j=±5. As a negative control include one more trial with all e_j=0 and an extra 32 t_j³ in the square bracket. This deliberately breaks the form of the expansion. These are algebraic tests at selected phases, not samples of the unknown third trace coefficient or of the PDE.
4. Let r be the measured cross ratio in each trial. Compare N(r/r₀−1) to the exact first-order prediction including Q(e)/a and, when present, 32Q(t³)/a. Predict absolute discrepancy below .1 on every regular trial at 2²⁴. Keep the discrepancies at both sizes and on the cubic trials. For r>1/4 also bound the actual scaled angular error by multiplying N|r−r₀| by the endpoint values of the decreasing derivative 1/(2πr√(4r−1)) over the interval between r and r₀. Require upper bounds below .5 on every regular trial at the larger index. Predict at least one cubic trial there has lower bound above .5. At the smaller index retain the full results without a strict forecast.
5. Use square roots rounded out to spacing 2⁻⁸⁰, and round saved intervals outward at the same spacing. Keep exact rational values otherwise. A group with unavailable inverse counts as a miss for any required angular success. Use `controls.csv` for forecasts, aggregate worst margins and counts, including the unavailable cases. The synthetic tests concern only the cross-ratio angle estimate. The phase and integer steps rely on the argument above. Failure of the structural trace expansion, the error propagation or the strict W bound would remove the corresponding one-group claim irrespective of the trial scores.
