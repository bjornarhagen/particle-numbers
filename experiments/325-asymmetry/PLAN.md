# 325 · Why is one push ahead of the other?

In [319](../319-switches/) two near-critical pushes at
509 turns had unequal clearances at the same wide ripple.
[322](../322-drift/) explained why both were early. Its
correction is identical for the two pushes. After scoring
322 we saw a smaller effect. The mean at the stronger push
reached a reference length later by about .005785, .002894
and .001447 for 641, 1282 and 2564 turns. The gap nearly
halved at each doubling.

**Prediction.** The difference has a leading term of order
1/n. A small rightward bias at the critical push can account
for part of it. We predict two more contributions, from the
change in the instability with push and the remaining rightward
component of the critical solution. We derive all three terms
without using fitted wave data. No pilot on the new inputs.

## Compare two launches

Use [322's equation and notation](../322-drift/PLAN.md#a-correction-for-the-length-of-the-average-arrow).
Fix k>0 and take the two parameters c=c*+κε with κ=+k,−k,
where c=1+s², ε=4/n=1/ω. The plus launch has the stronger
push. The transformed field w=u/r, with r=exp(−t/4), solves

    w_tt − ω²w_ψψ = N(w) = γ²w − R |w|²w,
    R=r²,    γ=√17/4,     τ=ωt,
    w(0)=1/2+exp(iψ),    w_t(0)=1/8+[(1−s)/4+iωs]exp(iψ).

Write h for the spatial mean of w and m=|h|. Put

    Lκ=κd+iy,    K=|Lκ|,   q=ε K exp(γt),
    t₀=log(ω)/γ,    t(a)=t₀+log(a/K)/γ.

Use the true critical values in the proof. The following
constants are defined by slow equations below. The real
numbers d<0, y>0 and b>0 are those of 315. Write x for
the next growing horizontal coefficient at the critical
push, e for half the growing second parameter derivative
of the slow position and j for the growing derivative of
the first vertical correction. Define

    Z(k)=d(x+k²e)+y j,
    D(k,q)=2k [d b/q + q Z(k)/K²].

We claim the following limits on bounded offsets from t₀.

* At common times, m₊−m₋=ε D(k,q)+o(ε).
* Let t₊,t₋ be the crossing times of m=a in a fixed small
  neighborhood of t(a), for a>0 fixed. Then

      n(t₊−t₋) → −4D(k,a)/(γa).

* At wide ripples τ an integer multiple of π, let f₁ be
  the first spatial mode of w. For the normalized gap
  g=(|f₁|−m)/(1+m) of 319,

      n(g₊−g₋) = −8D(k,q)/(1+q)² + o(1).

These limits concern the mean and the gap. They do not set
an exact time for an individual zero or for an accepted
turn count. No claim that these coefficients stay nonzero
for every k is needed.

## The slow equations

For now keep c fixed near c*. Write H=U/r, X=(∂U/∂c)/r and
Y₁=Y/r using the real functions of [315](../315-tipping/PLAN.md).
Thus X=∂H/∂c. Put E=(∂X/∂c)/2 and J=∂Y₁/∂c. With
s=√(c−1) use

    a₀=γ²−R(H²+c),    a₁=a₀−2RH²,
    H″=a₀H,               X″=a₁X−RH,
    E″=a₁E−R(X+3H X²),
    A′=RH²,    B′=RH,      A_c′=2RHX,   B_c′=RX,
    F=HA+cB/8,            Y₁″=a₀Y₁+s RF,
    J″=a₀J−R(1+2HX)Y₁
       +R[F/(2s)+s(XA+H A_c+B/8+c B_c/8)].

The only nonzero initial data are H=1/2, H′=1/8.
These formulas follow by differentiating the finite-time
equations, including the factor s in the torque.

At c* we have H~b exp(−γt) and exp(−γt)(X,Y₁)→(d,y).
For E,J the same scaling gives limits e,j. Indeed the
perturbation of γ² is O(R). The external forces are
O(R exp(γt)) since A_c is bounded, B_c=O(exp(γt))
and H exp(γt) is bounded. The constant propagator followed
by Gronwall bounds both positions and velocities after
scaling. The growing projection of each function P is

    G(P,t)=exp(−γt)(P′+γP)/(2γ).

Its derivative is integrable by the same bounds. The other
projection after scaling goes to zero by convolution with
exp(−2γt). The scaled velocities therefore tend to γ times
the respective position limits.

## Find the second horizontal term without fitting the wave

At fixed c write the expansion of w as a sum of ε^l w_l,
with coefficients depending on t,ψ,τ. Use subscripts m,h
on brackets for coefficients of exp(i(mψ+hτ)). The operator
P=∂²_τ−∂²_ψ multiplies them by m²−h². We call the modes
with |h|=|m| resonant. Separate the time derivative into
the slow derivative ∂_t and ε⁻¹∂_τ. With

    V=(p exp(iτ)+v exp(−iτ))exp(iψ),   p=(1+s)/2,   v=(1−s)/2,
    w₀=H+V,      w₁=iY₁+G_fast/r,

use the three spatial harmonics G_fast of
[315](../315-tipping/PLAN.md#what-the-fast-waves-seed-at-the-saddle)
with C₊′=γ²−R(2H²+p²+2v²), C₋′ obtained by exchanging
p and v. Here the symbol v replaces m of 315. The two
highest orders cancel since P w₀=P w₁=0 and w₀,tτ=0.

Define

    N′z=γ²z−R(2|w₀|²z+w₀² conj(z)),
    F₀=N(w₀),
    F₁=N′w₁,
    F₂=N′w₂−R(2w₀|w₁|²+conj(w₀)w₁²).

Orders l=0,1,2 require

    P w_{l+2} = F_l − ∂²_t w_l − 2∂_t∂_τ w_{l+1}.             (1)

At l=0 resonant cancellation is precisely the H and fast
equations in 315. At l=1 the cancellation at (0,0) is
the Y₁ equation. For the next terms use these rules.

* For |m|≠|h|, [w₂]_{m,h}=[F₀]_{m,h}/(m²−h²).
  In particular the oscillatory spatial mean is
  O=(1−s²)RH cos(2τ)/4.
* For h=±m≠0, use

      2ih [w₂]′_{m,h}=[F₁−∂²_t w₁]_{m,h}.

  Fix both initial constants at each such m by requiring
  Σ_h [w₂]_{m,h}=0 and Σ_h ih[w₂]_{m,h}=−Σ_h [w₁]′_{m,h}
  at zero. These enforce the displacement through order
  two and the velocity through order one.
* Let M=[w₂]_{0,0}. Set M″=[F₂]_{0,0}. Use

      M(0)=−(1−s²)/8,     M′(0)=−(1−s²)/32−(1−s)/8.

  The first condition cancels O at launch. For the second,
  the spatial mean of the l=1 right side at zero is
  [(1−s²)(RH)′−2H(1−s)/4]sin(2τ). Thus its contribution
  to ∂_τ w₃ at launch is −1/2 times that coefficient.
  Combine it with ∂_t O=(1−s²)(RH)′/4 there and impose
  zero mean velocity correction through order two.

Only the spatial modes m=−1,0,1,2 of w₂ feed M″ because
of the supports of |w₀|² and w₀². All Fourier coefficients
of w₀ are real and those of w₁ purely imaginary. Thus
the w₂ coefficients are real by the equations and initial
data. The term involving M in [F₂]_{0,0} is a₁ M.

### Accuracy on fixed time intervals

For completeness one can finish (1) without computing the
whole series numerically. Fill all remaining w₂ modes by
the same rules. Use l=1 for the nonresonant part of w₃.
At l=2 the nonzero resonant modes prescribe the derivatives
of the resonant w₃ coefficients as above, with arbitrary
initial constants. Set its double mean to zero. Fill
nonresonant w₄ by l=2 and give it zero resonant part.
All profiles have finite Fourier support and bounded
derivatives on any fixed compact time interval uniformly
for c close to c*. Substitution leaves a residual O(ε³).

At launch w₀ and w₁ already give the exact displacement
and leading velocity. The 1/ε part of the velocity comes
from V and the order-one part from H′ and ∂_τ w₁. Thus
the remaining displacement and mean velocity errors are
O(ε³). The nonconstant velocity error O(ε²) gains ε in
the field from the sine propagator. D'Alembert's formula,
the local Lipschitz bound for N and Gronwall give O(ε³)
field error on fixed intervals. Integrating the mean
equation gives the same error for the mean velocity.

At c* the nonconstant coefficients of w₂ are
O((1+t)²+R exp(γt)). Indeed the resonant derivatives use
O(1+t) from the fast terms of w₁ and O(R exp(γt)) from
Y₁, and the nonresonant part is bounded. In F₂ the terms
quadratic in Y₁ contribute to its mean only with H.
Thus M″−a₁ M=O((1+t)²R exp(γt)). As above this gives
the limit exp(−γt)M→x and the velocity limit γx.

## Why a difference survives at the moving observation time

Now all slow functions in the estimates refer to c*. Use the
two signs κ as above. We need more than a fixed-time expansion.
The individual radial corrections in 322 can exceed the effect
we seek.

Use the pair of coordinates

    (h,v_h)=(h,h′+ε(1−s²)R sin(2τ)h/2).

This removes the order-one cosine just as in 315. Let

    Tκ=κX+iY₁,       ακ=conj(Lκ)/K,
    Bκ=ακ[(h−H,v_h−H′)−ε(Tκ,Tκ′)].

Multiplying by ακ turns the leading growing direction into
the same positive real direction for both launches. At any
fixed time S, Taylor expansion in c of the preceding finite
time profiles gives

    Bκ/ε² = ακ(Pκ,Pκ′) + O((1+S)² R(S) exp(γS)) + O_S(ε),
    Pκ = M+k² E+iκ J.

The middle error bounds the oscillatory mean terms. In the
first coordinate only O enters. In the second, its fast
derivative cancels the order ε sine by using the actual c.
The remaining coefficients are ∂_t O, the fast derivative
of the oscillatory mean of w₃ and a multiple of RY₁.
For w₃ use (1) at l=1. Its nonzero temporal modes in the
mean are driven by R times products of w₀,w₁ and by ∂_t∂_τ O.
All fit the displayed bound. The constants in the O_S(ε)
term need not be uniform in S.

### Estimate the tail after subtracting the two equations

Work through t₀ plus any fixed constant and put A₀=ε exp(γt),
which stays bounded. From 315 and
[322](../322-drift/PLAN.md#keep-the-cubic-term-while-the-mean-grows)
we have, writing pκ=h−H,

    |pκ| ≤ const A₀,
    |Bκ| ≤ const (ε A₀ + R A₀³).

Indeed the transformed coordinates come from dividing the
position by r and adding a quarter of the position to the
velocity before the same division. Use the integral estimate
in 322 before expanding its linear response. Its cubic
remainder O((ε exp(λt))³) becomes O(R A₀³).

In the Bκ equation retain the constant matrix with rows
(0,1),(γ²,0), the term −c*R times the first component in
the acceleration, and the cubic

    −R |ακ pκ|² ακ pκ.

All other terms integrated from S to t against the constant
propagator, divided by ε² exp(γt), have size bounded by a
function of S tending to zero, uniformly for t≥S in this
range. Here are the bounds.

* The anisotropic terms from linearization at H are bounded
  by a constant times R H² |Bκ|, allowing conjugation after
  rotation. The other polynomial errors cost
  O(R |H| A₀² + εR A₀). Dividing by ε A₀ gives O(R)
  in both bounds, since |H| exp(γt) and A₀ are bounded.
* In the transformed mean equation divide the remaining
  source error of 322 by r to get
  O(ε² r [(1+t)²+(1+t)exp(λt)]). This is
  O(ε² R (1+t)exp(γt)) since 1+t=O(exp(λt)).
  After scaling this gives an integrable bound with small
  tail. The nonoscillating part at first order has already
  gone into Tκ. The order ε oscillations integrate by
  parts as in 322, now beginning at S. Their coefficients
  and first derivatives stay bounded. In particular h,h′,h″
  are bounded by the escape estimates and the transformed
  equation. The constant propagator and its derivative have
  size O(exp(γ(t−a))) at source time a. After scaling this
  costs O(exp(−γS)), including both boundary terms.

Let δ take the plus value less the minus value. Then
δ(ακ Tκ)=O(R) since the leading growing coefficients
agree. The difference
solves the constant equation with source −c*R times itself
plus O(R) by the slow equations and H=O(exp(−γt)).
Start with O(exp(γt)). Integrate the growing projection
from infinity and the other one from zero as in 322.
Four iterations give O(R^i exp(γt)+R) for i=1,2,3,4
successively. At step i the source has this bound by
the previous estimate. Each source exponent γ−i/2 and
−1/2 is strictly between −γ and γ, so both projections
retain the bound. Even γ−2>−γ since γ>1. We need
the fourth step because γ−3/2>−1/2 while γ−2<−1/2.

The difference of the two cubic terms therefore costs

    O(R A₀² (|δBκ|+ε)).

After division by ε A₀ it is bounded by a constant times
R(1+|δBκ|/(ε A₀)). The same coefficient covers the
remaining −c*R term. Gronwall now bounds δBκ/(ε A₀)
uniformly from time zero. Starting again at S, all tails
are uniformly small in this scale as S grows. This step
would fail for an individual cubic treated as an error.

At t=t₀ plus a bounded offset, first use the fixed-time
expansion at S and then let S grow. The constant propagator
divided by exp(γ(t−S)) tends to its growing projection,
and the error proportional to (1+S)²R(S) tends to zero.
Thus the first component of δBκ divided by ε A₀ tends to

    δ[ακ (x+k²e+iκ j)].

To recover the rotated means add ε δ(ακ Tκ)=o(ε) and
H δακ, where H=ε b K/q+o(ε). Each rotated mean tends
to q up to o(1). By differentiability of modulus away
from zero their length difference is the real part of
their difference up to o(ε). Since A₀=q/K, this gives
the claimed D(k,q).

The velocity estimates also give m′=γq+o(1), uniformly
on bounded offsets. Thus each level is crossed exactly
once near t(a) and the time difference follows by the
mean value theorem there. Finally at τ an integer multiple
of π the leading first harmonic is ±1 and its order ε
correction is purely imaginary by 315. Its size is at most
O(ε(1+t)), whose square is o(ε). The fast field remainder
of 322 divided by r is O(ε²[(1+t)²+exp(λt)])=o(ε)
since λ=γ−1/4. Hence |f₁|=1+o(ε). Differentiating
(1−m)/(1+m) gives the stated gap law.

## Fresh tests before scoring

The scaled difference at a=1 in 322 was about 3.71 for
k=3/8. We have also seen the sign of the angle bias at
the center in 319. These observations suggested the tests.
None enters a coefficient calculation. All finite thresholds
below are guesses. These tests challenge a truncated slow
calculation as well as the wave approximation.

### Independent projections and sensitivity controls

Use only [315's bracket.csv](../315-tipping/bracket.csv).
Let s₀ be the midpoint of its speed interval. Use c₀=1+s₀²
in the main calculation. Repeat the slow calculation at the
two **ends** of the saved speed interval. In each run record
two rows in `coefficients.csv`, one at T=12 with S=8 and
one at T=14 with S=9. Save s,T,S and these estimates.

* For b use exp(γS)(γH−H′)/[2γ(1−cR/γ)] at S. In fact
  H=b exp(−γt)[1−c*R/(γ+1/4)+O(R²)] at c*, also for
  the derivative of the displayed terms. Substitute the
  leading term in H″−γ²H and integrate both projections
  from infinity using its specified decaying amplitude
  and zero growing amplitude. The first correction costs
  O(R exp(−γt)), and repeating with this correction gives
  the stated remainder. This gives the minus sign in the
  denominator. We use the earlier time S to limit growth
  from the small error in c.
* For d,y use G(X,T), G(Y₁,T) divided by 1+cR/γ at T
  as in 322. For x,e,j use G(M,T), G(E,T), G(J,T)
  directly. Use the central T=14 row for all forecasts.
  At the true c* the omitted projection tails are at most
  O((1+T)² exp(−T/2)) by the estimates above. We do not
  know a numerical prefactor. Our rounded inputs will
  eventually leave the critical orbit. Variation with the
  two times and three speeds tests sensitivity. It cannot
  certify the limits or bound all intermediate speeds.

Use NumPy and fourth order Runge–Kutta. In `asymmetry.py`
use classical stages with step 1/256 and form coefficients
by Fourier sums. For w₂ evolve the six nonzero resonant
coefficients needed for M, using (1) directly. The only
other needed off-resonance entries besides O are

    [w₂]_{1,3}=R p²v/8,   [w₂]_{1,−3}=R pv²/8,
    [w₂]_{2,0}=−R H pv/2.

In `check.py` use the 3/8 rule with step 1/512. Evaluate
products on a grid of 8 spatial and 12 temporal phases
and extract Fourier coefficients there. No alias enters
the retained F₀,F₁ coefficients or F₂ mean. Indeed the
spatial indices of the factors used have magnitude at most
two and the largest temporal index is three. For F₀ the
largest indices in either variable are at most three,
for F₁ at most four and for F₂ at most five. To avoid
second derivatives evolve instead

    [w₂]_{m,h} + [w₁]′_{m,h}/(2ih)

on the six resonances, with derivative [F₁]_{m,h}/(2ih).

Predict b>0, x>0, e>0, j<0, y>0, and d/y inside the
saved 315 bounds on every row. Predict that the largest
range across the six rows is below .005 for b, .000005
for each of d,y and .00010 for each of x,e,j. At both
test values of k and each a below, predict that the
forecast of n(t₊−t₋) changes by less than .06 across
the six rows. Compare independent implementations within
.00001 for b and .000002 for every other coefficient,
and .004 for the scaled time forecasts.

### Six fresh pairs of waves

Use n=719,1438,2876 and k=1/8,1/2 at each n. For each
sign take s=√(s₀²+κε). Integrate each wave from launch
through the last tick before time 12 with τ advancing
π/32 per tick. Use [322's methods](../322-drift/PLAN.md#inputs-and-methods),
16-site splitting in the driver and 24-site extrapolated
midpoint in the checker. Use the common fast clock on
each grid. Batch the independent waves.

At a=.6,1,1.4 keep one row per pair and level in
`profiles.csv`. Save n,k,a,t(a), both crossing times,
their difference scaled by n, and the prediction above.
Use the first upward crossing of m=a on consecutive ticks
both within .13 of t(a), interpolating m linearly. Leave
an absent crossing and any resulting difference blank.
Save three alternative predictions as well.

* **Critical bias alone.** Use Z=dx and b=0.
* **No change of sensitivity.** Use Z=dx with b retained.
* **No critical tail.** Keep the full Z but use b=0.

Take the common wide ripple nearest t(a) with tick index
a multiple of 32, breaking ties upward. Save its tick,
q, both m and |f₁| readings, n times both the m and g
differences, and their predictions 4D(k,q) and
−8D(k,q)/(1+q)². Use the actual q there in these formulas.

1. For each pair and level predict positive scaled time
   difference, negative scaled length difference and
   positive scaled gap difference. Predict each measured
   quantity within 10% of its predicted magnitude, tightened
   to 3.5% at n=2876. Use absolute error against the signed
   prediction.
2. At a=1 predict the full scaled time forecast is closer
   than each of the three alternatives, separately for
   each pair. At each count predict that the scaled time
   difference divided by k falls by over 20% when going
   from the smaller to the larger adjustment.
3. The difference between the scaled times at a=.6 and
   a=1.4 isolates b asymptotically. Subtract the latter
   from the former. Predict a positive result within 15%
   of −8k d b (1/.6²−1/1.4²)/γ at every pair.

Require agreement of the two calculations within .00001
on t(a), the crossing times, q and the wave amplitudes,
identical wide ticks and agreement within .012 on all
scaled differences and predictions. Verify saved formulas
separately. Require each prediction on both grids. A
conflict between decisions or excess grid difference
leaves affected tests unresolved. A required crossing
missing on both grids is a miss. Keep every miss and
unresolved comparison. The grid checks compare two finite
simulations. They supply no error bound for the continuous
equation or starting n for any of the asymptotic claims.
