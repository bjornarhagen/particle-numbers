# 463 · How far can a smooth ripple hide a Fibonacci count?

[461](../461-sixsites/) assumes one sine wave of frequency
one around the ring. What if the added phase can have
other shapes, even when it and its first four derivatives
are very small?

## Predictions and scope

Use the same [launch, picture and smoothness assumptions
as 457](../457-nodes/PLAN.md). Take n=Fⱼ, N=2n,
R=5/2, k=n/R, γ=π(3−√5)/2, T=Rγ, and let m≥1 be
an integer. Assume

    k≥max(20,000,000, 128m⁶).

Consider only the two possible starting counts n and N.
One is Fibonacci and the other is strictly between Fⱼ₊₁
and Fⱼ₊₂. Even with this information, exact positions
and exact time, predict

* **Any m sites chosen in sequence.** With additive errors
  ≤1/(8N²) per normalized brightness J=exp(T/2)|u|², a
  deterministic reader can receive the same answers at
  both counts. This holds even if each choice depends on
  every answer so far. The larger count can have a pure
  launch and exact reports.
* **One uniform grid of m sites.** The readings can agree
  exactly, without any measurement error. This includes
  the six cameras of 461.

Our extra phase ψ is periodic, real and has size at most
8m⁶/k, including each of its first four derivatives in
physical distance. Thus for fixed m all five bounds tend
to zero. The launch keeps unit length, the same inward
push and the chosen winding. The two launches may use
different ripples. We make no claim about hidden random
camera choices, later frames or complex field readings.

## What shift is needed?

Put A=exp(−T/2), B=1+5(1−A)/16, c=−1+17T/32−3(1−A)/4.
Write θ=x/R, ψ as a function of θ, and

    Δ(θ)=[ψ(θ+γ)−ψ(θ−γ)]/2.

For actual wave number K equal to k or 2k let
KT+Δ equal q/K modulo π. When |q|≤2.3,
[457's estimate](../457-nodes/PLAN.md#what-the-camera-sees)
gives

    |K²(J−1)−[B−(q−c)²]| ≤ 81001/K.                       (1)

Indeed s=sin(q/K), w=cos(q/K) satisfy
|Ks−q|≤2.3³/(6K²) and |1−w|≤2.3²/(2K²).
Replacing (Ks−cw)² by (q−c)² costs less than 10/K².
The B, c² and A terms together change by less than
7/K². The slope term costs ≤.5·2.3/(64K) since
|ψ′|≤1/4 in physical distance. These costs fit within
1/K in addition to the allowance of 457.

Let p=kπ(nγ/π−Fⱼ₋₂)=kπ(−1)ʲ((√5−1)/2)ʲ.
Then .55<|p|<.566 by the unit integer norm in
[452](../452-native/PLAN.md#why-fibonacci). For pure launches
q=p at k and q=4p at 2k. At k we want Δ=d/k with

    d=c−p+sign(p)√[3B/4+(4p−c)²/4].

This gives B−(p+d−c)²=[B−(4p−c)²]/4 exactly.
We have |d|<2 and |p+d|<2.3 using 1.242<B<1.244
and 0<c<1/64. Thus the measured sites can receive the
true pure 2k value in both cases. By (1), the mismatch
on the k² scale is at most

    (9/8)81001/k < .005 = k²/(8N²).

One can even use replies **all equal to one** with
separate ripples at the two counts. Set q=c+sign(p)√B
and use Δ=(q−p)/k and (q−4p)/(2k), respectively.
Both numerators have magnitude below two. Now (1)
alone bounds each discrepancy.

## How to honor every camera

Follow the deterministic reader on the pure N replies.
Write its queried angles θ₁,…,θₘ, repeating a site or
padding arbitrarily if it stops early. The following
nonnegative product vanishes at every queried site.

    P(θ)=∏ᵢ[1−cos(θ−θᵢ)],       H(θ)=1−P(θ)/mean(P).

The mean of P is positive since the zeros are finite.
Thus H is one at all requested sites and has mean zero.
Its Fourier coefficients Hₗ vanish for |l|>m. For l≠0
they have magnitude at most one by the triangle inequality
applied to P. This holds even for repeated or very close
angles.

The map from ψ to Δ multiplies each frequency l by
i sin(lγ). For l≥1 the integer norm used in 452 gives
distance from lγ/π to an integer at least 1/(√5 l+1/2).
Hence |sin(lγ)|≥2/(√5 l+1/2)>1/(2l).
For the desired value d/K set

    ψ(θ)=(d/K) Σ_{0<|l|≤m} Hₗ exp(ilθ)/[i sin(lγ)].

The coefficients pair by conjugation, so ψ is real.
We get Δ=dH/K. For each r=0,…,4 the r-th derivative
in x is bounded by

    (2/k) Σ_{l=1}^m 4l (l/R)ʳ ≤ 8m⁶/k = h ≤ 1/16.

The four derivatives of exp(iψ) are bounded by
h+7h²+6h³+h⁴<1/4, as needed for 457.
Fix this launch before the reader starts. The first answer
is legal and each answer keeps the reader on the same
path by induction. For constant replies follow that path
instead. No changes during observation are needed.

The whole pictures need not agree. At some point Δ=0
by its zero mean. At that point the Fibonacci launch
has k²(J−1)>.5, whereas pure N has (2k)²(J−1)<−2.8
everywhere, by 457.

## An exact match on the uniform grid

Rotate the origin so the sites are 2πi/m. Let

    ψ(θ)=t sin(mθ)/[k sin(mγ)],        0≤t sign(p)≤2.

This is the same construction with H=cos(mθ). At all
sites Δ=t/k. The true brightness is identical across
the grid because a one-step rotation of the launch
just multiplies the field by a constant unit phase.
Uniqueness preserves that relation.

At t=0 the Fibonacci reading exceeds the pure N reading
by 457. At t=2 sign(p) use the full bound in 457 with
2.55<|p+t|<2.566. Then |K sin((p+t)/K)|>2.54 at K=k.
The scaled value k²(J−1) is below −3.5, whereas the
pure N value on the same scale is above −1.4 by (1).
The solution varies continuously with t by the same
bounded-force comparison as [456](../456-ripple/).
Some interior value therefore gives exact equality.

## Finite checks

At j=39, for m=1,…,6 and then b=0,1,2, take the
following sites with r=1,…,m. Represent each by the
unit complex number zᵣ=(1+iu)/(1−iu).
Use u=0 for b=0, u=r for b=1 and u=r/1024
for b=2. Save 18 rows to `tests.csv` in that order.

    m,b,mean_num,mean_den,power_num,power_den,cost

Give mean(P) and Σ|Hₗ|² as reduced fractions. Check
H=1 at every specified site by exact arithmetic. Give
cost, rounded up in units of 10⁻¹², for the derivative
bound including the phase itself

    (2|d|/k) Σ_{l=1}^m |Hₗ| max(1,(l/R)⁴)/|sin(lγ)|.

Predict all costs below .001 and all frequency
coefficients within the analytic bounds.

For j=38,39,40,48,64 in order save `controls.csv`

    j,n,sites,d,gap,grid

Give the largest m allowed by both size conditions,
or zero. Predict 0,7,8,15,56 respectively. Give d,
the common mismatch bound (9/8)81001/k and the largest
absolute amplitude 2/(k|sin(6γ)|) in the six-site
continuity argument. Round d down, gap and grid up
in units of 10⁻¹². Predict gap below .005 except j=38
and grid below .000001 throughout. Check both endpoint
signs of the grid argument for all five examples.
The endpoint estimates still apply at j=38 since k
exceeds 128·6⁶ and 10⁷. Only the .005 budget fails.

Use two standard Python routes. Multiply Laurent factors
directly versus forming ∏(z−zᵢ) and taking the Fourier
coefficients of its modulus squared divided by 2ᵐ.
Verify the exact coefficients and sites independently.
Use Machin's formula, integer square root, direct phase
reduction, Taylor series for exponential and sines versus
arctangents of 1/2 and 1/3, root bisection, alternating
Fibonacci error, reciprocal exponential and angle
addition. Check the scalar inequalities with rational
bounds. Require certified rounding and agreement.
Record misses and leave insufficient precision or
disagreement open. Check every row by default with
extra reporting under `--details`.
