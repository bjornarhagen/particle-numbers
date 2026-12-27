# 470 · Can a prime and an even count look almost identical?

[465](../465-twins/) made a Fibonacci count and a nearby
outsider agree very closely in brightness around the
**whole** ring. Try the same construction with an odd
prime and an even number. How much of this effect comes
from the choice of observation time?

## Prediction

Use the wave, inward push, exact time and normalized
brightness J from [457](../457-nodes/). Keep R=5/2,
α=(3−√5)/2 and T=πRα. For F₀=0, F₁=1, put

    d=F₃₁=1,346,269,           m=n+d.

Take any n≥10⁷ with distance from nα to the nearest
integer below 10⁻⁷. Predict, at every point,

* with pure launches, Jₙ−Jₘ>4×10⁻¹³,
* with the two small phase ripples below,

      10d/n³ < Jₙ−Jₘ < 18d/n³.                               (1)

The arithmetic condition makes no reference to primes.
When n is an odd prime, m is even and larger than two.
Thus errors up to 9d/n³ per reading suffice to hide
the difference in primality from this one entire
brightness picture. Both can report the midpoint.
The ripples may differ and depend on the counts. The
exact pictures remain distinct.

### Why there are infinitely many such prime inputs

This part uses an external result. For fixed irrational
α, [Kaisa Matomäki, *The distribution of αp modulo one*,
Theorem 1, p. 267 (2009)](https://users.utu.fi/ksmato/wp-content/uploads/sites/1432/2025/04/alphapmod1.pdf#page=1)
gives infinitely many primes p with distance from pα
to an integer below p^(−1/3+ε) for any fixed positive
ε small enough. Use ε=1/12. Beyond 10²⁸ the resulting
p^(−1/4) bound is below 10⁻⁷. Our α is irrational.
The finite examples below use direct checks and do
not require this theorem.

## Apply the timing test

Use Qₙ=π(nα−nearest integer), Q_d=π(dα−F₂₉)
and Qₘ=Qₙ+Q_d. Let

    A=exp(−T/2),     c=−1+17T/32−3(1−A)/4,
    B=1+5(1−A)/16,    u=Qₙ−cR/n,   v=Qₘ−cR/m.

By the alternating Fibonacci error
Q_d=−π((√5−1)/2)³¹ and

    1.04×10⁻⁶ < −Q_d < 1.051×10⁻⁶.

Use the direct bounds on β=(√5−1)/2 or the unit norm
in [452](../452-native/PLAN.md#why-fibonacci).
Since |Qₙ|<.315×10⁻⁶ and 0<c<1/64,

    |u|<.319×10⁻⁶,     .725×10⁻⁶<−v<1.37×10⁻⁶,
    U=|u|+|v|<1.7×10⁻⁶.

In [465's shifted brightness formula](../465-twins/PLAN.md#separate-phase-and-height)
the pure launches have corrected angles u and v.
The function G(r)=B cos²r−A sin²r cos²r/4 is positive
and decreasing in |r| over these small angles, by
differentiation. Thus its contribution to Jₙ−Jₘ
is positive. The squared sine difference alone is
above (.724²−.319²)·10⁻¹². Allow
162002 R³/n³ for the combined errors. This gives
the stated pure lower bound.

### How to reduce the gap

Repeat [465's construction](../465-twins/PLAN.md#change-the-mean-without-changing-the-magnitude)
using the present means u,v. Normalize |sin θ|¹¹ and
(sin θ)¹¹ by the mean of the first to get f,g. The two
targets are u f+v g and v f+u g. Their magnitudes agree
everywhere. Truncate f above the smallest positive
integer L with L¹¹≥2¹⁴ n³. Subtract each resulting
mean and invert the incoming phase difference, applying
the slope correction exactly as in 465.

All the bounds used there still hold. Indeed n>2d,
U<3/d and k=n/R>800000. The launch ripples and their
first four derivatives in physical distance are bounded
by 1751U<.003. Define

    W=R²(1/n²−1/m²),        E=81002 R³(1/n³+1/m³).

As in 465, 1.24W−E and 1.244W+E bound Jₙ−Jₘ below
and above. With x=d/n<.135 we have

    10 < n³W/d=R²(2+x)/(1+x)² ≤ 12.5,
    n³E/d ≤ 162004 R³/d < 1.89.

This proves (1) and leaves the original winding unchanged.
As the count grows, the construction needs more allowed
frequencies in the added angle. It does not settle what
can be read from the complex field, multiple frames or
launches with a fixed frequency limit.

## Finite checks

For j=38,…,47 and then l=0,1 let

    n=Fⱼ+2l Fⱼ₋₁,        m=n+d.

Keep both prime and composite inputs. In this order
give 20 rows in `tests.csv`.

    j,l,n,m,first,second,distance,L,h,low,high,shared

Use 1 for prime and 0 otherwise at n and m respectively.
Verify the distance condition directly and round the
distance for n down in units of 10⁻²⁰. Give h=1751U
rounded up in units of 10⁻¹². Give the lower and upper
bounds 1.24W−E and 1.244W+E multiplied by n³/d,
rounded outward in units of 10⁻⁹. Use the unrounded
bounds for the shared reading decision. Give 1 if
the upper bound before scaling is at most 1/(4m²),
−1 if the lower bound exceeds 1/(4m²), else 0.
This compares to the 1/(8m²) errors in 461.

Predict

* every n meets the distance condition and every
  construction has h<.003 and satisfies (1),
* at least two prime inputs with l=0, including j=43
  and 47, and at least one with l=1,
* shared=−1 for l=0 and j≤39, zero for l=1 and
  j=38, and 1 otherwise. Predict shared=1 for all
  prime n in this list.

In `controls.csv` give 20 rows in the same order

    j,l,pure_low,pure_high,ratio

Use the pure shifted centers cos²r+G(r)/K² with
(r,K)=(u,n/R) or (v,m/R). Take the difference
smaller count first. Include the combined error
81001 R³(1/n³+1/m³). Round outwards in units
of 10⁻²⁴. Give the ratio of the unrounded pure
lower bound to the unrounded rippled upper bound,
rounded down to an integer. Predict the ratio
above 1000 throughout and above one million on
every prime n in this list.

The new calculations check the arithmetic hypotheses,
error bounds and comparison with pure pictures.
They reuse the analytic construction in 465. The
driver uses simple divisibility checks through the
integer square root for these small examples,
Fibonacci recurrence, direct phase reduction,
Machin's formula and Taylor series. The checker
uses a sieve of primes through 100000 and tests
against that list, Fibonacci doubling and the
alternating Fibonacci phase error, root bisection,
arctangents of 1/2 and 1/3, reciprocal exponential
and trigonometric addition. Use independent standard
Python programs and rational guards. Require all
rounding and signs certified. Keep misses. Leave
any disagreement or inadequate precision open.
Check every row by default with additional output
under `--details`.
