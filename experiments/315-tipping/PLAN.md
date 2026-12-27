# 315 · Between the two opposite final arrows

Keep the equation of [310](../310-settled/PLAN.md), with
ψ=nx/4, ω=n/4 and r=exp(−t/4). Start at 1/2+exp(iψ).
Multiply the traveling launch velocity by a fraction s in
[0,1], giving s(−1/4+iω)exp(iψ). We change the launch,
keeping the wave propagation speed one. Write c=1+s².

**Predictions.** There is a unique critical fraction s*
for the limiting slow equation. Fix s below it and the
final arrow tends to right as n grows. Above it the arrow
tends to left. At s* itself we predict **up**. Changing
the fraction by order 1/n near s* can select intermediate
directions. We also predict repeated switching between n
and zero turns in a short interval near (4/√17) log(n/4).
There must be actual zeros. No explicit starting n is claimed.

## A unique slow trajectory that heads to zero

Let U=U(t,c) solve

    U″+U′/2 = (1−U²−c r²)U,    U(0)=1/2, U′(0)=0,
    D=∂U/∂c,    D″+D′/2 = (1−3U²−c r²)D−r² U.

Both initial data for D are zero. Smooth dependence follows
by differentiating the integral equation on finite intervals.
For the shifted energy

    F = U′²/2 − (1−c r²) U²/2 + U⁴/4,
    F′ = −U′²/2 − c r² U²/4.

As in 310, |U|≤3/2, |U′|≤1. The integrability of U′² and
bounded U″ give U′→0. Integrate the equation on a unit
interval along any convergent subsequence of U. Its limit
is −1, 0 or 1. Continuity forces convergence to one of them.
Once F<0 the sign is fixed and the limit has that sign.

At T=5/2 require the following uniform tests.

| c | Required at T |
| --- | --- |
| [1,3/2] | U>0 and F<0 |
| [3/2,2] | 0<U<.35, F<.03, D<0 and D′<0 |

For t≥T we have β=1−c r²>.42 since exp(5/4)>100/29 by
its positive series. Take the strip |U|<b₀=.35. An exit
through either side fixes the final sign. In fact, while
moving outward with F≥0 and b₀≤|U|<√.84, the speed is at
least |U|√(.42−U²/2). To reach √.84 would dissipate at
least

    (1/2)∫_{b₀}^{√.84} u √(.42−u²/2) du
      = (.42−b₀²/2)^(3/2)/3 > .03.

This is impossible. Turning sooner requires F<0, as does
settling at ±1. While in the strip, an outward velocity
at nonzero U guarantees exit since β−U² is bounded below
by a positive constant. A path staying there forever thus
stays positive, decreases and tends to zero. Hitting zero
at nonzero velocity would lead outward and hitting it with
zero velocity is excluded by uniqueness.

There can be only one such path for c in [3/2,2]. If two
parameters c₁<c₂ both work, w=U₁−U₂ starts at T with
w,w′ positive by the D tests. But

    w″+w′/2 = (1−c₁r²−U₁²−U₁U₂−U₂²)w + (c₂−c₁)r² U₂

keeps w′ positive since .42>3b₀². This prevents w→0.
The two exit sides are open in the parameter by continuous
dependence and strict outward speed. Certify opposite sides
at

    c₋=1.9106916832,       c₊=1.9106916833

by testing both U,U′ positive at time 16 for c₋, both
negative for c₊. A previous exit cannot reverse the sign.
Connectedness then gives a single c* between them and
the indicated fates on either side. Set s*=√(c*−1).

## What the fast waves seed at the saddle

Use z=⟨u⟩ and v=u−z, averaging over ψ. Put ε=1/ω,
τ=ωt, p=(1+s)/2, m=(1−s)/2 and

    W=p exp(iτ)+m exp(−iτ)=cos τ+i s sin τ,
    Z=r W exp(iψ),    2|Z|²=c r²+(1−s²)r² cos(2τ).

On any fixed time interval [307](../307-forcing/PLAN.md)
gives z=U+O(ε) uniformly over s. Its bounds involve only
the profiles on a compact parameter range. Until |z| reaches
3, [310](../310-settled/PLAN.md) gives

    sup(|v−Z|+|∂ψ(v−Z)|) ≤ C ε(1+t) exp(−t/8),
    z″+z′/2 = (1−|z|²−2|Z|²)z + R,
    |R| ≤ C ε(1+t) exp(−t/4).

For the extra derivative use the same X estimate on
∂ψ(v−Z). The differentiated source has L² norm bounded
by 147‖v_ψ‖. The starting difference in X is at most ε/4.
All constants here are independent of the stopping time.

We need the first correction on **fixed** intervals. Write

    A=∫₀ᵗ U²,   B=∫₀ᵗ r U,   V=z′+ε(1−s²)r² sin(2τ) z/2.

We claim

    (z,V) = (U,U′)+i ε(Y,Y′)+O(ε²),
    Y″+Y′/2=(1−U²−c r²)Y+s(Ur²A+c r³B/8),

with Y,Y′ initially zero. Here is the extension of
[313](../313-correction/PLAN.md). Write v=Z+εG+O(ε²).
The forced sine propagator gives only three spatial
harmonics in G. For E=exp(iτ) their coefficients are

    G₁/r = (1−s)sin τ/4 + (p C₊ E−m C₋/E)/(2i),
    G₋₁/r = A(−m E+p/E)/(2i),
    G₂/r = B(−p² E² + m²/E²)/(4i).

Here C₊ integrates 17/16−2U²−r²(p²+2m²) and C₋ swaps
p and m. Indeed the first resonances in |W|²W have
coefficients p(p²+2m²), m(m²+2p²). Use conj(W) and
W² for the other two harmonics in the source of 313.
As there, replacing the source in the fast equation costs
O(ε²) and the nonresonant integrals gain a second ε.

Thus R/ε up to O(ε) is

    −4U Re(r conj(W)G₁) − 2U r W G₋₁ − r² W² conj(G₂).

Its constant part in τ is i s(Ur²A+c r³B/8), since
p²−m²=s and p⁴−m⁴=sc/2. In V′ the order-one cosine
cancels exactly. The remaining extra terms in the first
order system are

    z′−V = −ε(1−s²)r² sin(2τ) z/2,
    V′+V/2−(1−|z|²−c r²)z−R = ε(1−s²)r² sin(2τ) z′/2.

All these order-ε oscillatory terms integrate to O(ε²)
by parts on fixed intervals, since z,z′,z″ stay bounded.
Substitution of U+iεY into the slow system and Gronwall
give the claim.

## Two growing components

In this section evaluate U,D,Y at c*. Set

    λ=(√17−1)/4,     μ=(√17+1)/4.

These give roots λ,−μ of the linearized equation at zero.
In the strip,

    U′+μU=∫_t^∞ exp(λ(t−a))(U²+c*r²)U da
          ≤ (U²+c*r²)U/λ.

Here c* denotes the critical parameter. Integrate the
first-order equation for U′+μU from infinity and use
monotone decay. Since μ−(.35²+.58)/λ>1/4, U/r decreases.
The bound eventually gives U′/U≤−1. Integrating after
division by U now gives exp(μt)U→b>0 and
exp(μt)U′→−μb.

For X=D or Y the coefficient perturbing the linearized
equation is integrable and the forcing decays. Variation
of constants, then Gronwall after multiplication by
exp(−λt), bounds exp(−λt)(X,X′). The growing projection
exp(−λt)(X′+μX)/(λ+μ) has integrable derivative. The
decaying projection after the same scaling tends to zero
by convolution with exp(−(λ+μ)t) of an integrable source.
Denote the two limits by

    exp(−λt)(D,D′) → d(1,λ),     exp(−λt)(Y,Y′) → y(1,λ).

For d, both D,D′ stay negative after T by the strip and
their equation. With x=−D and a=x′+μx>0,

    a′ ≥ [λ−(3U²+c*r²)/μ]a.

The integral correction is finite, so d<0. For y use
the exact identity

    exp(t/2)(U Y′−U′Y) = s*(A²/2+c* B²/16).

The left side tends to (λ+μ)by since μ−λ=1/2, and
the right has positive limit. Hence y>0.

### Certify the direction scale without a long integration

Also

    d/dt [exp(t/2)(U D′−U′D)] = −U²−2 exp(t/2) U³D.

The bracket tends to (λ+μ)bd. Divide its limit by the
preceding one to get d/y. At H=8 test 0<U<.01. For
t=H+j the decay estimate gives U≤U(H)exp(−j), since
c* exp(−4)<.04. Also x≤K exp(j), with

    K = −D′(H)−(3/2)D(H)+.01.

Indeed a′≤λa+r²U, μ<3/2 and a≥x. Thus to the bracket
at H add an interval from −U(H)²/2 to
(4/3)exp(H/2)U(H)³K. In the denominator increase A by
between zero and U(H)²/2, and B by between zero and
r(H)U(H). These give bounds on the full ratio.

## Follow the wave through escape

Take **any** sequence cₙ→c*. Let

    ρ=|cₙ−c*|+ε,   κₙ=(cₙ−c*)/ρ,   ℓₙ=ε/ρ,
    Lₙ=κₙd+iℓₙ y.

Its magnitude stays bounded away from zero because
|κₙ|+ℓₙ=1. Keep U at c*. On every fixed interval the
mean deviation P=(z−U,V−U′) satisfies

    P/ρ = κₙ(D,D′)+iℓₙ(Y,Y′)+o(1).

To let time increase, put tδ=log(δ/ρ)/λ for small fixed
δ>0. Up to this time we claim

    |P| ≤ C ρ exp(λt),
    P/[ρ exp(λt)] = Lₙ(1,λ) + o(1) + O((ρ exp(λt))²)

where the second line holds along t→∞, n→∞ with t≤tδ.
In particular the nonlinear error there is bounded by
a fixed constant times δ².

To justify this, subtract the critical scalar trajectory
from the (z,V) system. Relative to the constant matrix
with rows (0,1),(1,−1/2) the source is bounded by

    C[(U²+r²)|P| + |P|³ + ρ(1+t)exp(−t/4)].

This uses the time-uniform R estimate while |z|≤3.
Also z′ stays bounded there by its damped equation and
the bounds on v. The matrix propagator has norm at most
C exp(λt). Divide the integral inequality by ρ exp(λt)
and temporarily bound this scaled deviation by M. Gronwall
on the integrable coefficient U²+r² then bounds it by
C₁+C₂ M³δ² since the integral of (ρ exp(λt))² is at
most δ²/(2λ). Choose M>2C₁ then δ small to close both
this bound and |z|≤3. For the second line, start propagation
anew from a large fixed S. The two integrable terms from
S on give arbitrarily small scaled contributions. The
cubic term costs O((ρ exp(λt))²). At S the fixed-time
expansion applies. Use the two growing limits and the
bounded scaled propagator. First take n large for chosen S,
then let S grow. This proves the asserted uniform remainder
in the stated sequential sense.

At tδ this gives

    (z,z′)=δ Lₙ(1,λ)+O(δ³)+o(δ)

as n grows for fixed δ. Here U,U′→0 and V−z′→0.
The energy E(z) of 310 is consequently below 1/4−c₀δ²
for some c₀>0 by λ<1. Future work is o(1) at fixed δ
because the forcing due to v decays uniformly. The same
continuity argument as in 310 keeps |z| above a positive
multiple of δ and below 2. It tends to 1 in modulus.
The angular momentum satisfies the same estimate as in
310, O(ε(1+t)exp(−t/4)), since −2|Z|²z is radial.
The total subsequent angle change vanishes as n grows.
The ripples are already uniformly smaller than |z|.
Take δ arbitrarily small after this comparison to obtain

    u∞ = Lₙ/|Lₙ| + o(1).

In particular for cₙ=c*+k/ω the answer tends to the
direction of **k(d/y)+i**. At k=0 it points up. With
cₙ→c≠c* the finite-time estimate instead puts z near
the limiting sign of U(t,c) at a sufficiently large fixed
time, with small energy. Its velocity is small too by
the corrected velocity estimate. Apply 310's tail argument
from that time. This gives eventual zero winding and the
appropriate limiting direction for those sequences as well.
No claim of a discontinuity at finite n is made.

### What the winding actually does

Fix k and cₙ=c*+k/ω. Write

    L=kd+iy,   γ=λ+1/4=√17/4,    t₀=log(ω)/γ,
    a₋=log(s*/|L|)/γ,          a₊=log(1/|L|)/γ.

For bounded j at t=t₀+j the last estimates give

    u/r = L exp(γj) + W exp(iψ) + o(1) in C¹ in ψ.

Indeed U/r→0, ρ exp(λt)→0 and the fast error after
division by r stays small all the way to tδ because
λ>1/8. On [0,tδ], |W|≥s stays bounded below. Thus v/r
traces a simple loop once counterclockwise on each cell.
Its angle is strictly increasing by C¹ closeness and its
radius is |W|+o(1). Translating by z/r gives winding zero
or one per cell when defined. Compare |z|/r with the
radius of this loop in the direction opposite z. Across
the full ring the only defined answers are **zero and n**.

For any fixed η>0 and sufficiently large n we predict

* n at every time from launch through t₀+a₋−η,
* zero at every time after t₀+a₊+η,
* repeated switches between n and zero in every fixed
  subinterval of positive length strictly inside the
  offset interval (a₋,a₊).

For the first claim, check positivity of the critical U
through T with the tests below. Its F stays nonnegative
since F→0. At a stationary point while U>0 this forces
U″≤−U³/2, so U≤1/2 through T by its starting data.
Hence U/r≤exp(5/8)/2<s* there, using exp(5/8)<1.9 by
series and s*>.95. After T its ratio decreases. This
handles bounded times. For t→∞ with t−t₀→−∞ we get
z/r→0 from the scaled bound. For t−t₀→+∞ up to tδ,
|z|/r→∞ by the growing estimate, choosing δ sufficiently
small. Beyond tδ the tail bound applies. Bounded offsets
follow from the displayed profile.

Inside the interval, take times ωt that are multiples of π
or halfway between them. The radii approach one or s*
respectively, giving the opposite decisions with strict
clearance on each closed inner subinterval. Adjacent times
force a zero in between by continuity, in all n repeated
cells. Thus the number of distinct zero times grows at
least linearly in n there. We do not classify individual
zeros or decide the equal-radius cases by the approximation.

## Tests before scoring

A short exploratory floating-point pilot sampled the slow
equation and its parameter derivative, first by a velocity
step followed by displacement, then by Runge–Kutta for U.
The time 5/2, parameter split and strip margins use those
samples. A time-16 shooting estimate using 128, 256 and
512 steps per time unit suggested c*≈1.91069168326. We
chose the narrow bracket from that pilot. The certified
tests check those choices and the **whole parameter range**.
The ratio d/y and winding analysis have no fitted data.

Use Python integers scaled by 2²⁵⁶. Enclose coefficients
of each scalar equation in normalized step time by Taylor
recurrence. For terms of orders 0 through N−1 add a bound
on the term of order N at any intermediate center, as
in [310](../310-settled/PLAN.md#tests-before-scoring). In
the recurrence for that bound make all signs positive,
take c=2, and start |U|,|U′|,r at 2,1,1. Integrate r′=−r/4
and accumulate A′=U², B′=rU for the ratio test. For the
sensitivity put H₁=max(|D|,|D′|/3). Then

    H₁′≤(31/10)H₁+1/2,

since |1−3U²−c r²|≤31/4. Check H₁≤64 at step starts
through 8 and use the bounds 128,384 for |D|,|D′| inside
steps of at most 1/8. No sensitivity needed on the two
endpoint trajectories through 16.

* In `tipping.py` use lower and upper endpoints, rounding
  outward. Divide [1,2] into 256 equal closed subintervals
  meeting at endpoints. Use steps 1/8, N=22 through 5/2.
  Save the two group envelopes in `strip.csv`, for U and
  upper bounds on F, D and D′. Keep at least one unit of
  outward padding, using units .01 for U, .001 for F and
  .01 for D and D′. For the first group the two derivative
  bounds are optional. Test the uniform conditions above.
* Use step 1/16, N=48 for the narrow c bracket and its
  endpoints. In `bracket.csv` save bounds for U and U′ at
  16 on the two endpoints. Require the signs specified
  above. Over the whole bracket test U>1/16 at every
  multiple of 1/8 through 5/2, implying positivity between
  by |U′|≤1. Test 0<U<.01 and U′<0 at 8. Thus deciding
  eventual sign at 8 by the sign of U alone should miss
  the upper endpoint. Save the minimum early grid value,
  both values at 8, s* by integer square roots, and d/y by
  the ratio bound with exp(4)=1/r(8)². Use units 10⁻⁹
  except 10⁻¹² for s* and 10⁻⁴ for d/y, padding at least
  one unit per side. Predict −8<d/y<−1 with enclosure
  width below .02. The width and range are guesses.
* In `check.py` independently propagate integer centers
  and radii. Use 512 equal subintervals, step 1/16 and
  N=18 for the uniform test. For the narrow tests use
  step 1/8 and N=64. Verify the same claims and check
  containment inside the saved bounds. If needed keep
  proof of a sign separate from agreement of the exact
  enclosures. No prior tables, grids of physical waves or
  postcritical trajectories serve as inputs.

Retain every failed test. If a required sign or enclosure
fails to certify an implication, keep that implication open.
The limiting and switching claims require the analysis above.
Resolving the fractions on a scale 1/n, preparing velocities
growing with n and observing changes on a time scale 1/n
are real costs. A finite decimal for s* is insufficient for
the exactly critical conclusion as n increases without bound.
