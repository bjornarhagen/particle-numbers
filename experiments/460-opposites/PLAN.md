# 460 · Should both sides have to light up?

The [brightest point](../457-nodes/)
can give a false Fibonacci signal.
Try the brightest **diameter** in
one frozen picture. We can average
the two ends, or require that both
ends be bright. We predict cases
where this choice matters even
without any camera errors.

## Keep the ring and clock fixed

Use [457's launch](../457-nodes/PLAN.md#what-to-look-for).
The starting count n is a positive
integer. Take

    R=5/2,  k=n/R,  ξ=x/R,  α=(3−√5)/2,  γ=πα,  T=Rγ.

Write ψ(ξ) for the ripple in
radians, now as a function of
**angle**. Keep the bounds of
457 on the first four derivatives
of exp(iψ) in **physical distance**.
Use

    Δ(ξ)=[ψ(ξ+γ)−ψ(ξ−γ)]/2,
    J(ξ)=exp(T/2)|u(T,Rξ)|²,      L(ξ)=k²[J(ξ)−1].

For each ξ, take the mean or
the minimum of L(ξ), L(ξ+π).
Write M and D for the maxima of
these two scores over ξ. The
decision in each case is positive
for Fibonacci. No knowledge of k
is needed to compare J to one.
For D a single diameter with
**both** readings above one suffices.
At this stage allow the entire
exact picture, without a charge
for finding the best diameter.

## A symmetry that suffices

Allow any smooth ripple with
ψ(ξ+π)=−ψ(ξ). This is a condition
on the added angle. It includes
arbitrary mixtures of odd harmonics
subject to the derivative bounds.
Predict **both rules work** on
every count n≥10⁶. With a known
upper bound N, predict 8N uniformly
spaced brightness samples suffice.

For reference use the following
constants from 457:

    A=exp(−T/2),     c=−1+17T/32−3(1−A)/4,
    B=1+5(1−A)/16,   f=π/(R√5).

Write s=sin z, w=cos z, z=πnα+Δ
at either site, and
S=[ψ′(ξ+γ)+ψ′(ξ−γ)]/R.
By [457, (1) and (2)](../457-nodes/PLAN.md#what-the-camera-sees),

    |L−[B w²−(ks−cw)²+c²s²−A s²w²/4−c S s w]|
       ≤81,000/k.                                             (1)

For n≥10⁶ we have B<1.244,
0<c<.016 and

    L ≤ 1.466−(ks−cw)².

With W the root mean square of
the two sines, whenever kW≥.016
the mean is at most

    1.466−(kW−.016)²,                                         (2)

by the Euclidean triangle inequality.

By symmetry the two shifts are
Δ and −Δ. The difference of the
underlying ripple angles integrates
to zero around the ring, so some
Δ vanishes. At that diameter both
scores exceed .5 on Fibonacci
counts by 457. For outsiders use

    W²=sin²(πnα)cos² Δ + cos²(πnα)sin² Δ.

The derivative assumption gives
|Δ|≤T/4<π/4. Thus W²≥min(1/2,
sin²(πnα)), by considering which
of the two squared terms before
weighting is smaller. Hence kW>2.2
by [452](../452-native/PLAN.md#why-fibonacci).
The mean and therefore the minimum
are below −2.8 throughout.

The absolute derivative of Δ in ξ
is at most R/4. Of 8N uniform
sites one is within π/(8N) of
the zero, so the two shifts there
and opposite are at most .25/n
in magnitude. Use 457 again.
Even independent absolute errors
of 3/N² on each J change L by at
most .48. This covers the sampled
rule with exact positions.

## Two ways to break it

Use 0≤δ,η≤1/8. All two-frequency
ripples below satisfy 457. Bound
the first four spatial derivatives
of the phase by ((1/R)ʳ+(2/R)ʳ)/8
and differentiate exp(iψ).

**Add a sine at twice the frequency.**
With ψ=δ sin ξ+η sin(2ξ) the two
shifts are V±U, where

    U=δ sin γ cos ξ,      V=η sin(2γ)cos(2ξ).

* If δ=0 and η>0, predict both
  rules light up at n=2Fⱼ when
  n≥max(10⁶,10/η). Here F₀=0,
  F₁=1. Indeed |παn−2πFⱼ₋₂|≤
  1.8π/n by 452. Since sin(2γ)>.66
  we can choose V to cancel this
  error exactly. At both ends s=0
  and (1) gives L>1.
* If both amplitudes are positive,
  predict **neither** rule lights
  up on any Fibonacci count
  n≥max(10⁶,32/min(δ,η)). Write
  r=π(nα−Fⱼ₋₂) for n=Fⱼ, so
  |r|<1.5/n. If |cos ξ|≥1/2,
  then |U|>.45δ. Otherwise
  |V|>.33η, so |V+r|>.28η.
  Thus the root mean square of
  r+V±U exceeds .28 min(δ,η).
  Both angles have magnitude below
  .5, hence W is at least .95
  times their root mean square.
  This again gives kW>2.2.

## Change the second sine to a cosine

Use instead

    ψ=δ sin ξ+η cos(2ξ),       δ>0.

The pair still has shifts V±U,
but now

    V=−η sin(2γ)sin(2ξ)=−λ sin ξ U,
    λ=4η cos γ/δ.

At ξ=π/2 both shifts vanish.
So every Fibonacci n≥10⁶ gives
M≥D>.5. For outsiders predict
the following **upper limits**
as n grows at fixed δ,η:

    limsup M = B−(4f−c)²/(1+λ²),
    limsup D = B−(4f−c)²/max(1,λ²).                          (3)

Thus below the respective critical
ratios the two rules reject all
sufficiently large outsiders.
Above a critical ratio the
corresponding rule accepts some
arbitrarily large outsiders. The
boundaries themselves have zero
limiting gap. We do not predict
the noiseless answer there.

### Why two different limits?

Take any sequence of outsiders and
diameters where the chosen score
is bounded below. By (2), kW
stays bounded, so each angle is
within O(1/k) of πℤ. Their difference
is 2U with magnitude at most 1/4.
They must approach the same multiple
at each count. Thus kU stays bounded,
and so does kV. It follows that ξ
approaches the pair of nodes
cos ξ=0 and that nα approaches
integers.

Pass to a subsequence where
kU→h, sin ξ→σ=±1 and
kπ(nα−nearest integer)→a.
The [integer gap](../452-native/PLAN.md#why-fibonacci)
gives |a|≥4f. In (1) both
scores now have limits

    B−(d−σλh±h)²,       d=a−c.

To maximize their mean, minimize
(d−σλh)²+h². The minimum is
d²/(1+λ²) at h=σλd/(1+λ²).
For the dimmer end minimize
|d−σλh|+|h|. The triangle inequality
gives a lower bound |d|/max(1,λ).
Use h=0 for λ≤1 and h=σd/λ
otherwise to attain it.

These are upper bounds on both
best scores with |d|≥4f−c. To see
that they are sharp, take n=2Fⱼ
along **even** j. The alternating
error in [455](../455-onlytime/)
gives a=4f. Choose σ=1 and the
two proposed h values separately,
with cos ξ=h/(kδ sin γ) and
0<ξ<π. This realizes both limits,
proving (3).

### A finite guarantee in between

Predict η/δ=5/4 gives false
positives at large counts with
the mean but **complete recognition
at n≥10⁶ with the minimum**.
Indeed λ=5 cos γ<1.813. On an
outsider let r be the signed angle
πnα reduced to [−π/2,π/2].
For J₀=max(1,λ),

    max |r+V±U| = |r+V|+|U| ≥ |r|/J₀.

Here |r|>1.788π/n from the
integer gap since
4/(√5+1/(2·10⁶))>1.788.
Neither angle has magnitude above
π/2+.25. Even allowing for the
nearest multiple of π, one sine
has k|s|>2.24/J₀ by
sin x≥x−x³/6 at 1.788π/(nJ₀).
That end has L below

    1.466−(2.24/1.813−.016)²<−.019.

The same 8N-site construction
works at this ratio using the
explicit node. Here limit the
error in J to .1/N², so that
each L error is at most .016.

## Checks before scoring

Use δ=1/16. In the cosine family
take η=j/128 with j=0,…,16 in order.
Give 17 rows of `tests.csv`

    j,lambda,mean,minimum,aim_mean,aim_min,call_mean,call_min

Here mean and minimum are (3).
For n=2F₄₀ use the two proposed
offsets with σ=1 and d=4f−c.
Give aim_mean and aim_min for
the center estimates from (1)
of the mean at its offset and
the minimum at its own offset.
Use the entire error allowance
81,000/k in each decision.

* Predict both limiting values
  negative through j=9, only
  the minimum negative at 10 and
  11, then both positive.
* Predict all finite calls have
  these same signs, each score
  within .002 of its own limit
  including the error allowance.

At j=10, take n=2Fᵣ with
r=31,…,42. Use the same formula
for the mean offset, now with
d=(−1)ʳ4f−c. Save `controls.csv`
in order with 12 rows

    r,n,threshold_mean,threshold_min,first,second,average,call

Give the critical ratios **η/δ**
from (3) in every row. Give first,
second and average for the three
center estimates from (1) at the
chosen diameter. Predict threshold_mean
between 1.19 and 1.21, threshold_min
between 1.38 and 1.40. Predict the
mean certificate straddles zero
at r=31 and proves a positive
reading at every later tested r.
Predict at least one endpoint
provably negative on every row.

Use +1 for a certified bright
call, −1 for a certified dim call,
zero for a bound including zero.
Store λ, limits, critical ratios
and center estimates in units
of 10⁻⁹ rounded down. Use full
intervals in the tests. Check
the analytic bounds on the
profiles, angles and margins too.

Two independent standard Python
routes use outward rational
arithmetic with no input files.
The driver uses Machin's formula,
integer square roots, exponential
series, (3) and U,V directly with
the alternating Fibonacci error.
The checker uses bisection, the
arctangents of 1/2 and 1/3 and
reciprocal exponential. Optimize
the two limiting parabolas and
their minimum independently,
checking the mean vertex, individual
vertices and all intersections.
Use the actual counts and direct
trigonometric addition to evaluate
the incoming phases and slopes at
both sites. Reconstruct the real
field terms of 457 before squaring.
Certify all signs, floors and
comparisons. Keep misses. Leave
any disagreement or insufficiently
precise interval open for review.
Check all rows by default with
extra reporting under `--details`.
