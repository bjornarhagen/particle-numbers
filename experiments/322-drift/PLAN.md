# 322 · Why do the turns come and go early?

In [319](../319-switches/windows.csv) all 18 first zero-turn
readings and all 18 last full-turn readings came earlier than
the forecast. One discrepancy exceeded the allowance. Could
the safety margin or the spacing of readings explain this?
We predict that **the average arrow itself gets ahead of the
forecast**. We can test this without counting a single turn.
We will also change the margin and the timing of the readings.

The observations in 319 suggested this question. We looked
at the size of the proposed correction there, including near
sample 5712 at 509 turns. No wave results enter its coefficients.
No pilot on the new inputs. The correction is the same for
the two signs of the adjustment k. We leave the smaller
difference between opposite adjustments open.

## A correction for the length of the average arrow

Use the launch in [315](../315-tipping/PLAN.md). In one repeated
cell with angle ψ and mean z, write

    u_tt + u_t/2 = ω² u_ψψ + (1−|u|²)u,     ω=n/4,   ε=1/ω,
    u(0) = 1/2 + exp(iψ),     u_t(0) = s(−1/4+iω)exp(iψ),
    c = 1+s² = c*+kε,        r=exp(−t/4),   R=r²,
    λ=(√17−1)/4,   μ=(√17+1)/4,   γ=√17/4.

Take fixed real k and let n increase. Use the true critical
constants of 315 for the analysis. Set

    L=kd+iy,     Q=ε L exp(λt),      q=|Q|/r,
    t₀=log(ω)/γ,    C(a)=c*/λ − a²/[2λ(3λ+μ)].

For bounded offsets from t₀ we claim, uniformly on each such
interval,

    |z|/r = q [1 + C(q)R + O(R²)].

The extra term increases the predicted length near q=1. Its
two parts have opposite signs. Continuing to feel the fast
ripples gives the larger part. The cubic force due to the
mean itself reduces the gain.

### Control the waves until the switch

The following details matter because fixed-time remainders
alone do not apply at times growing like log n. Fix any J>0.
Until t₀+J put M=ε exp(λt), so M tends uniformly to zero.
Use U,D,Y at c* and the corrected velocity V from 315. With

    P=(p,V−U′),    p=z−U,    v=u−z,
    Z=r W exp(iψ),    W=cos τ+i s sin τ,    τ=ωt,

[315's escape estimate](../315-tipping/PLAN.md#follow-the-wave-through-escape)
gives |P|≤const M. Indeed M at the upper endpoint is of order
r there, so this interval fits before the fixed escape level.
Also U,U′ are O(exp(−μt)). We use constants independent of n
and of time on this interval.

Use the [energy X](../310-settled/PLAN.md#keep-the-short-waves-small-at-late-times)
before weakening its exponential. Since εt is bounded,

    X(v) ≤ (3/2)r exp(147εt) = O(r),
    X(v−Z) = O(εr(1+t)).

The second inequality follows by integrating the source bound
147 X(v) with the damping factor. These estimates bound both
the supremum and the sum of absolute spatial Fourier coefficients
by Cauchy–Schwarz on the nonzero modes.

Use the three harmonics G of
[315](../315-tipping/PLAN.md#what-the-fast-waves-seed-at-the-saddle)
with U at c* and the actual s in their formulas. We need
the spatial estimate

    v = Z + εG + O(ε² r [(1+t)²+exp(λt)]).

To prove it use the mean-zero part of
(17/16−|U+Z|²)(U+Z) instead of the exact source. In L²
the change costs O(εr(1+t)+rM). Changing v to Z uses the
second X bound. Changing z to U gains a factor r, since the
term independent of Z disappears on removing the mean.
The forced X estimate costs at most εr times the integral
of the source change divided by r. For the replacement source
the resonant terms give εG, including the initial velocity
mismatch. The other terms have a nonzero integer frequency
in τ after expanding the sine propagator. Their coefficients
after removing r and their first derivatives are bounded.
One integration by parts gives O(ε²r(1+t)) in the field,
as in [313](../313-correction/PLAN.md#the-fast-correction).

The mean equation is

    z″+z′/2 = (1−|z|²−2|Z|²)z + F.

Consequently the remaining mean force F is

    ε J₁(t,τ) + O(ε² R [(1+t)²+(1+t)exp(λt)]).

Here J₁ is the displayed first correction to the mean force
in 315 with U and s* in place of the slow state and speed.
Indeed |G|=O(r(1+t)). In each product a fast remainder comes
with at least one more fast field. In the terms linear in G,
replacing z by U costs O(M) and s by s* costs O(ε) in their
respective factors. The constant part of J₁ is the forcing
of iY. Every other part has nonzero integer frequency in τ
and bounded slow coefficient and first derivative.

### Keep the cubic term while the mean grows

Linearize the two-component slow system at (U,U′), c*.
Its real and imaginary position coefficients are
1−3U²−c*R and 1−U²−c*R. Denote the propagator by Φ(t,a).
It and its derivative in a are bounded by a constant times
exp(λ(t−a)) for t≥a. This follows from the constant matrix
at zero by Gronwall on the integrable perturbation U²+R,
then differentiation in a using the bounded matrix.

Put T=kD+iY. We obtain

    P(t) = ε(T,T′)(t) − ∫₀ᵗ Φ(t,a)(0, |p|²p)(a) da
           + O(ε M(t)).

In fact the initial difference vanishes. The parameter force
−kεRU and the constant part of εJ₁ account for the linear
response. The other terms of order ε, including both sine
terms in the corrected velocity system of 315, integrate
to O(ε² exp(λt)) by parts once. Their coefficients have
bounded first derivatives since z,z′,z″ are bounded. The
force remainder above has the same integrated bound since
R decays exponentially. The omitted polynomial terms are
O(εR M + |U| M²). Use integrability of |U|exp(λt).
This leaves the displayed cubic integral of size O(M³).

The linear response including its derivative has expansion

    εT = Q [1+(c*/λ)R] + O(MR²),

where the derivative estimate means differentiating the
displayed main terms, with the same error bound. To see
this, apply H=∂²+∂/2−1 in time. H(QR)=−λQR. In the
linearized equation the term −c*R Q is thus matched.
The other coefficient errors after substitution are
O(M(R²+U²)) and the external forces are O(ε exp(−3t/4))
because A,B of 315 are bounded. All are O(MR²) since
λ−1>−3/4. For detail, first subtract Q alone. The
remaining source in H is O(MR) by T,T′=O(exp(λt)).
The remaining growing projection after division by exp(λt)
tends to zero by the definition of L. Integrate that projection
from infinity and the decaying one from zero to get O(MR).
Now subtract the QR term as well. The source in H is O(MR²)
using the first bound. Repeat the two integrations. Both work
since λ+μ>1, so even the second remainder decays more slowly
than the homogeneous decaying mode.

It follows that p−Q=O(M(R+ε+M²)). Replace |p|²p by |Q|²Q
in the integral. The cost is

    O(M³(R+ε+M²)),

since the source error is O(M³(R+ε+M²)) and 2λ>1/2.
A particular solution to H B=−|Q|²Q is

    B=−|Q|²Q/[2λ(3λ+μ)].

Using it with the variable linearization costs O(M³R)
after integration because the coefficient change is O(R).
Its initial data cost O(ε³ exp(λt)). Thus

    z = U + Q [1+(c*/λ)R] + B
          + O(M(ε+R²+M²R+M⁴)).

At bounded offsets M is comparable to r and U/r=O(ε).
Here R² is of order ω^(−4/√17), so even ε(1+t)=o(R²).
Taking the modulus proves the claimed formula.

## The effect on the two times

For a positive level a define

    t(a)=log(ωa/|L|)/γ,
    Δ(a)=C(a)exp(−t(a)/2)/γ,     T(a)=t(a)−Δ(a).

The predicted time at which |z|/r reaches a is T(a) with
error O(exp(−t(a))) near the switch. Indeed q(t(a))=a.
The corrected profile has derivative bounded below by a
positive constant there, and its value at T(a) is a up
to O(exp(−t(a))). A uniform bound on the error suffices,
without differentiating the error.

For sufficiently large n the actual wave's **first and last
zero times** are T(s*) and T(1) respectively to this accuracy.
By 315 they lie near t(s*) and t(1). A zero requires |z|/r between
s*−O(ε(1+t)) and 1+O(ε(1+t)) by the X bound and s−s*=O(ε).
Just inside each corrected boundary by a sufficiently large
multiple of exp(−t(a)), sample at adjoining narrow and wide
extrema. Their spacing is O(ε), smaller than the error scale.
They give opposite winding counts by strict dominance of the
mean or the turning wave. Continuity forces a zero between
them. This bounds both ends without counting the intervening
zeros. At these two levels the advance Δ is positive and scales as
n^(−2/√17). Doubling n multiplies it by 2^(−2/√17).

### What the detector changes

Let m=|f₀|/r, w=|f₁|/r and b=Σ_{l≠0,1}|f_l|/r for spatial
Fourier coefficients f_l. At safety margin η≥0 claim zero
turns for m−w>b+η(1+m), n turns for w−m>b+η(1+m).
Otherwise record an undecided sample. These are the rules
of 319 with a different normalization of the three readings.

Sample at τ=jπ/32, so a tick takes π/(8n). Use two schedules.

* **Dense** uses every tick. Its minimum and maximum leading
  widths are l=s* and h=1.
* **Jitter** aims for the extrema at j=16i. Shift each by
  +2 ticks for i=0,1 modulo four and −2 for i=2,3 modulo four.
  The resulting leading widths are
  l=√(s*² cos²β+sin²β), h=√(cos²β+s*² sin²β), β=π/16.
  This deterministic timing error stays fixed in fast phase.

For these schedules and η=.0001 or .001 predict the first
zero-turn and last n-turn decisions within the switching
region at T(a) for the respective levels

    a_low=(l+η)/(1−η),       a_high=(h−η)/(1+η).

These adjusted levels stay in order. Indeed b=O(ε(1+t))
and w=|W|+O(ε(1+t)). Solve the two inequalities above with
b zero, using the narrowest or widest sample. The discarded
terms are o(R²) near the switch. Each extremal width occurs
within O(ε) in time, giving the same O(exp(−t(a))) timing
accuracy for the ideal Fourier test. A fixed margin or phase
error changes the limiting levels. An observation at a single
phase cannot in general show the whole switching interval.

## Fresh tests before scoring

Use n=641,1282,2564 to get exact doublings. At each count take
k=0,−3/8,+3/8. None of these nine waves was used in 319.
All finite tolerances below are guesses. The analysis gives
no threshold n. Keep the failure of 319 separate.

### Inputs and methods

* Take s₀ from the midpoint of the saved speed bounds in
  [315](../315-tipping/bracket.csv), our only input table.
  Launch with s=√(s₀²+kε). Use s₀, c₀=1+s₀² in the forecasts
  in place of s*, c*. For d,y solve the slow equations of 315
  for U,D,Y and the integrals A,B at c₀. For X=D,Y use

      exp(−λt)(X′+μX)/[(λ+μ)(1+c₀R/γ)]

  at the end of the integration. The denominator corrects
  the growing projection using the linear expansion above.
  Predict y>0 and d/y inside 315's saved bounds. These are
  numerical estimates. Fixed rounding of s* cannot serve
  at unbounded n. No coefficient is fitted to wave data.
* In `drift.py` use classical fourth order Runge–Kutta to
  time 16 with step 1/256 for the slow equations. In
  `check.py` use the fourth order 3/8 rule to 18 with step
  1/512, carrying r as a variable. For the wave evolve from
  launch through the last tick at or before time 12. Batch
  by the common phase clock. Use NumPy. As in
  [319](../319-switches/PLAN.md#two-numerical-methods),
  the driver uses fourth order splitting on exp(t/4)u with
  16 sites per cell. The checker uses extrapolated midpoint
  with 2,4,6,8 subdivisions in the original equation at 24
  sites. Use one step per tick in both. The largest free
  phase in the midpoint check is now 12π/32.

### Test the mean before looking at any winding decision

In `profiles.csv` save one row for each launch and a=s₀,1.
Keep n,k,a,s,d,y,t(a),T(a) and the first upward crossing of
m=a in [t(a)−.10,t(a)+.10], interpolated linearly between
consecutive ticks in that interval. Leave an absent time
blank. Include the lower tick and the two bracketing m values
for each interpolation, leaving these blank too if absent.
Also take the nearest tick to t(a), breaking ties
upward. Save its index, q,m, the observed coefficient
(m/q−1)/R, the prediction C(q) and the alternative c₀/λ
that omits the cubic term.

* At every level and launch predict the coefficient within
  .60 and the crossing time within .30 Δ(a) of T(a).
* At each count and level make two separate comparisons,
  one for k=0 alone and one for the average of the two
  readings at k=±3/8. Predict the coefficient
  within .075 and closer to C(q) than to the alternative.
  This tests whether the smaller cubic term matters. For
  each doubling predict that the measured advance t(a) minus
  crossing time, averaged in the same way, changes by a
  factor within .075 of 2^(−2/√17).

### Test the detector separately

In `windows.csv` keep each launch, schedule and margin.
Use all ticks of that schedule within
[t(s₀)−.12,t(1)+.12]. Save both adjusted levels, both
original times t(a), both corrected times T(a), first
zero-turn and last n-turn ticks and their m,w,b values.
Leave absent readings blank. Save the number of changes
between accepted samples, skipping undecided ones.

* Require at least three detected changes on each schedule
  at each margin. Let P equal πε for dense readings and
  9πε/8 for jitter, the largest spacing between two samples
  of the same extremal width. Expect the first zero-turn time
  minus its T(a) and the last T(a) minus the last full-turn
  time each to lie between −1.2ε and P+1.2ε. The extra
  allowance tests the size of neglected effects, including
  b and the mismatch between s and s₀.
* For each row predict that the midpoint of the two detected
  times is closer to the midpoint of the two corrected times
  than to the midpoint of the two original times. These
  comparisons keep the same margin and clock on both sides.

### Rejection rules

Independently reconstruct all rows. Require the two d,y
estimates to agree within .000002 relative, forecast times
within .000003, interpolated crossing times within .00001
and coefficients within .003. Require identical nearest
ticks, first and last accepted tick indices of the specified
types and change counts. Require agreement within .00001 on
the saved wave amplitudes. Verify the saved formulas, including
both accepted decisions from their three amplitudes. Apply
each prediction on both grids. A grid disagreement outside its
allowance, or conflicting decisions on a prediction, leaves
the affected comparison unresolved. Missing a required crossing
or detection on both grids is a miss. Keep all misses and
unresolved comparisons. The finite-grid decisions apply to
the trigonometric interpolants only. They do not bound the
error against the continuous equation or count every zero.
