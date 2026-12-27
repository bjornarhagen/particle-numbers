# 230 · Does a phase node explain mode 20?

In [226](../226-restricted/) almost all of the slope response at frequency 20 canceled when the event moved. This led to a much lower limiting cost there than at any other single frequency tested. I want to test two ideas separately.

1. A near-zero of the free wave at the old event might account for this small response. **Predict that explanation fails.** Compare three linear references with the real tangent, and test whether the first two orders of a high-frequency expansion improve the forecast at 20.
2. At very high frequencies a phase node might still matter. **Predict two separated ranges of limiting costs**, for phases well away from nodes and for some arbitrarily close approaches. Try to prove this without assuming anything about the rationality of the event time divided by π.

The choice of 20 and the exact-response components at that frequency come from the previous study. They are not holdouts. No new trajectory will be fitted here. The second-order tests and the estimates of a missing integral are new.

## Conventions

Use exactly the real-linear setup of [221](../221-adjoint/PLAN.md#the-three-linear-responses), the wave of [156](../156-persist/) with its unique simple event at (T,0) from [183](../183-slips/), and the single-frequency threshold of 226. For n>0 set q=n/4. Let ξ be the tangent with initial field zero and velocity i cos(qx). Put α=1/4, d=exp(−αT), ζ=exp(αt)ξ. Thus

    ζ_tt−ζ_xx = A ζ,    A = [ R  J ]
                             [ J  Q ],
    R=17/16−3a²−b²,   Q=17/16−a²−3b²,   J=−2ab,

where a,b are real and imaginary parts of the unchanged field u. Write bars for primitives on the incoming ray (t,T−t), so P̄(t)=∫₀ᵗ J, Q̄(t)=∫₀ᵗ Q. Use

    P=P̄(T),   D=Q̄(T),    M=∫₀ᵀ exp(−αt)a,    L=∫₀ᵀ (R P̄+J Q̄),
    F=∫₀ᵀ exp(−αt)(a Q̄+b P̄).

The first four are the items P,I,M,L of [212](../212-equality/). D here avoids confusion with the conversion response I below. All integrands use this ray. At the event set s=Im u_x, k=Re u_xx. With Z from **221**, the responses are

    X_n=Im ξ(T,0),    Y_n=Re ξ_x(T,0),    U_n=−4∫₀ᵀ Im(u ξ),
    B_n=Y_n−(k/s)X_n,               I_n=U_n−(Z/s)X_n.

Reflection gives ξ(t,−x)=−conj ξ(t,x). In particular the two rays contribute equally to U_n. The displacement of the zero is −X_n/s.

When B_n≠0 the limit in 226 for the peak times the residual RMS budget is

    L_n=K / √(S₀²+‖B‖²(γ_n−γ★)²),       γ_n=I_n/B_n.

Use the same RMS dual norm, K, S₀ and γ★ as in 226. The order of limits is important. Take the vanishing-budget limit for each fixed n first, and only then consider n→∞.

## A two-term expansion

Write V for the wave cone integral with factor 1/2 and zero initial conditions. Then ζ=ζ₀+V[Aζ] with ζ₀=i sin(qt)cos(qx)/q. For 0≤t≤T define smooth real vectors (identifying i with the second basis vector)

    C_±(t,x)=∫₀ᵗ A(r,x±(t−r)) i dr.

Uniformly in this time range and space,

    ζ=ζ₀−[C_+ cos(q(x+t))+C_- cos(q(x−t))]/(4q²)+O(q⁻³).       (1)

Indeed integrate the spatial cosine in V[Aζ₀] by parts twice. The first endpoint terms are

    1/(2q²) ∫₀ᵗ sin(qr) [A(r,y₊) i sin(q y₊)−A(r,y₋) i sin(q y₋)] dr,
    y₊=x+t−r,       y₋=x−t+r.

The other terms are O(q⁻³). In each sine product the constant phase contributes the corresponding negative term in (1). Integrating the terms of frequency 2q once in time gives the same O(q⁻³) error. Inserting the explicit q⁻² correction back under V adds O(q⁻³) by one spatial integration by parts. All these coefficients have bounded derivatives of each required order on the fixed compact time interval. For the remaining error w one gets ‖w(t)‖∞≤O(q⁻³)+C∫₀ᵗ(t−r)‖w(r)‖∞ dr, which proves (1) by the integral inequality.

With h=sin(qT), g=cos(qT) this gives

    X_n = d[h/q − D g/(2q²)] + O(q⁻³),
    Y_n = d[P h/(2q) − L g/(4q²)] + O(q⁻³),
    U_n = −2M h/q + (F−1)g/q² + O(q⁻³).

For X evaluate (1) directly. For Y differentiate the original integral equation in x and use reflection to obtain Y_n=d∫₀ᵀ Re(Aζ) along the ray. This avoids differentiating an uncontrolled remainder. On that ray

    sin(qt) cos(q(T−t)) = [h+sin(q(2t−T))]/2.

The oscillating integral with J is O(q⁻²) since J vanishes at both ends. With exp(−αt)a its leading term is g/(2q) since the endpoint values are 1 and 0. These facts follow by two integrations by parts. This gives the −1 in U_n. The q⁻² correction in (1) contributes through C_+=(P̄,Q̄) and cos(q(x+t))=g. Its other term integrates to O(q⁻³) since the phase varies at speed 2q.

Consequently

    B_n=b₁ h/q+b₂ g/q²+O(q⁻³),     I_n=i₁ h/q+i₂ g/q²+O(q⁻³),
    b₁=d(P/2−k/s),    b₂=d[(k/s)D/2−L/4],
    i₁=−2M−Zd/s,      i₂=F−1+ZdD/(2s).

In particular b₁=K d²/(4s)>0 using the signs in 217. The error terms are asymptotic. They supply no rigorous finite-frequency accuracy until their constants are bounded. The direct comparison at 20 below uses independent enclosures of the **true** finite-frequency quantities.

## Two kinds of subsequences

For n|sin(qT)|→∞ we have B_n≠0 eventually and γ_n→G=i₁/b₁. This case occurs infinitely often since T/4 is not a multiple of π and two consecutive phases cannot both be arbitrarily close to multiples of π.

For some other infinite sequence we have

    0 ≤ z_n=q tan(qT) ≤ 1.

In fact set λ=T/(4π). If λ is rational use multiples of its denominator. Otherwise take simple continued fraction convergents p/n from below, obtaining 0<nλ−p<1/n. For completeness, adjacent convergents have determinant of absolute value 1 alternating in sign by the recursion (p_j,n_j)=a_j(p_{j−1},n_{j−1})+(p_{j−2},n_{j−2}) starting at (0,1),(1,0). Substituting the remaining complete quotient y>1 in (p_j y+p_{j−1})/(n_j y+n_{j−1}) gives the alternating errors with absolute values less than 1/n_j². Irrationality here only ensures the recursion continues. Thus the limsup of z_n along those lower approximants is at most π/4.

When b₂>0, B_n≠0 eventually on this sequence as well and

    γ_n=(b₁ z_n+b₂)⁻¹(i₁ z_n+i₂)+O(1/q).

The leading ratio is between its endpoint values i₂/b₂ and (i₁+i₂)/(b₁+b₂) since it is fractional linear without a pole on [0,1]. Bound all limit points by the hull of both endpoint intervals. If both lie strictly between G and 2γ★−G, assuming G<γ★, every such limiting cost exceeds the first cost. Also test separation of the actual cost intervals. Either strict proof suffices for failure of convergence even along the set of modes with B_n≠0. We make no claim about all negative approaches to a node. In particular z_n near −b₂/b₁ could suppress the first two terms of B_n.

**Numerical predictions.** Expect b₁ in (.9,1), b₂ in (3.9,4.5), G in (−7.3,−6.7) and a limiting cost in (.29,.37) away from nodes. Predict the near-node hull above lies strictly between the two comparison values. Try for a separate gap greater than .02 between the two cost intervals. If the forecasts fail, report what can still be bounded without the failed comparisons.

### How frequent is the first behavior?

Compute an outer interval [l,r] for λ as specified below. Test m=1,…,1,000,000 for the first index m₀ with [m l,m r] meeting an integer. Set N=m₀ if found, otherwise N=1,000,001. Save N and the minimum distance δ from those intervals to the integers for 1≤m<N. Then among any N consecutive indices at most one has distance from nλ to an integer strictly below δ/2, since otherwise their difference would contradict the minimum. On all other indices |sin(qT)|≥δ by the chord inequality. Thus the first behavior holds on a set of lower density at least 1−1/N. This statement needs no effective estimate on how soon an individual cost is close.

Predict N>10,000. As a precision control repeat with T widened symmetrically by a factor of 10,000 around its midpoint and predict a smaller N. The first possible intersection identifies the limit of this spacing test. It does not decide rationality, and N−1 is not a bound on the start of the asymptotic regime.

## Bounding the additional integral F

Use the 128-subdivision rows of 212, which give cumulative integrals at t_j=j/16 for j=0,…,77 and t₇₈=T. Initialize the row at zero with all zeros. Denote the primitives by P̄,Q̄,R̄,M̄ using columns P,I,R,M respectively, scaled by 2⁻⁷². Require agreement of the final row and limits for these quantities and L. Use the 221 value of P for b₁ after checking overlap with 212. Use the 212 values for D,M,L.

For any block [t_l,t_j] of width w put

    r=17w/16−(R̄_j−R̄_l),   u=17w/16−(Q̄_j−Q̄_l),
    A=(3r−u)/8,      H=(3u−r)/8.

Then A=∫a² and H=∫b² on the block. In estimates with A,H use the upper endpoints of these intervals. For a single step let w⁺ be the upper width and let E be the degree 20 Taylor sum for exp(−t_l/4), an upper bound by the alternating remainder. Throughout that step

    Q̄ ∈ [lower(Q̄_j)−17w⁺/16, upper(Q̄_l)+17w⁺/16],
    |P̄| ≤ min(maxabs(P̄_j),maxabs(P̄_l)) + 2√(A H).

Indeed Q≤17/16 and ∫|J|≤2√(A H). Write c_j,f_j for midpoint and radius of the Q̄ range and u_j for the upper bound on |P̄|. The first part of F differs from

    c₇₈ M̄₇₈ + Σ_{j=1}^{77} (c_j−c_{j+1}) M̄_j

by at most √(A_all Σ w⁺ E² f_j²), by summation by parts and Cauchy–Schwarz. For the second part of F use successive groups of four steps, including two at the end. On each group bound its absolute value by √(H_group Σ_group w⁺ E² u_j²). Sum and compare to the corresponding bound for the entire interval as one group. Use the smaller of the two total bounds. Also retain the full-interval version as a control, with no assumed gain.

## Finite test at 20

Take q=5, keeping T,d,s,k fixed at their original values. Compute X⁰=d h/q, Y⁰=0 and B⁰=−(k/s)X⁰ for A set to zero after removing damping. Also take A=α² Id and A=(1+α²)Id, respectively removing the full reaction and just its cubic derivative. Both have

    Xᶜ=d sin(ωT)/ω,    Yᶜ=0,    Bᶜ=−(k/s)Xᶜ,     ω=√(25−c),

where A=c Id. These are reference tangent operators. A zero of a different underlying wave is not required or assumed. Compare to the previously certified X₂₀, Y₂₀ and B₂₀. Keep B₂₀ split into both signed changes relative to the last linear reference,

    B₂₀ = Bᶜ + Y₂₀ − (k/s)(X₂₀−Xᶜ).

Predict h<−.6 and all three B references below −.12. Predict both changes positive but each alone insufficient to overcome the magnitude of the last negative reference. Also compare the first-order and second-order predictions for X, Y and B above. Expect the second-order error in B to be less than one quarter of the first-order error and the X,Y errors each to shrink. Forecast that even the second-order value misses the true sign. Compare q tan(qT) with −b₂/b₁, predicting absolute separation smaller than one. This is an assessment of the expansion at a selected finite mode, not an inference of a true pole.

As a wider control use every n from 1 through 64 in 226. Compare the count of strictly certified correct B signs for the first and second order and predict an increase with the second order. Record the counts of wrong and unresolved signs as well. The direct controls alone cannot establish the high-frequency theorem.

## Implementation and falsification

Use T in [4.8707084490,4.8707084492] from 183. Use π in the decimal interval [3.14159265358979323846,3.14159265358979323847], verified using the alternating arctangent sums through 19 and 20 terms at 1/5 and 1/239 in the identity π=16 atan(1/5)−4 atan(1/239). For the identity the double-angle formula gives tan(4 atan(1/5))=120/119, then subtracting atan(1/239) gives tangent 1 with angle in (0,π/2).

Use exact rationals except for outward square roots at spacing 2⁻⁸⁰. For each phase interval y choose the integer m nearest its midpoint divided by the midpoint π, rounding ties upward. Subtract m times the π interval, retaining the parity factor (−1)^m. Take the resulting midpoint rounded down at 2⁻⁶⁴ as center x. Check |x|≤2. Enclose both sine and cosine by the degree-32 Taylor sums plus max distance of the reduced interval to x and 2³³/33! in either direction. The bound uses one-Lipschitz continuity. Round these enclosures out to 2⁻⁸⁰ before use. Record all final interval endpoints rounded outward at the same spacing. In the spacing test use the exact λ endpoints throughout.

Use two implementations and require agreement. Save `bounds.csv` for derived intervals, `phases.csv` for 1 to 64 and `controls.csv` for all comparisons including both spacing tests. Inputs are 212 limits and rays, 221 bounds, 226 controls and bands. Check all dependencies independently before relying on the results. A failed finite sign model changes no asymptotic conclusion. An algebraic error in the q⁻² expansion or failure of its coefficient comparison would withdraw the near-node conclusion. The density bound rests only on the first-order expansion, b₁>0 and the explicit spacing. All costs remain subject to 226's assumptions including an arbitrarily small **positive** residual allowance and unrestricted bandwidth of the residual.
