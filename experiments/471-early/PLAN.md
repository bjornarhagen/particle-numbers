# 471 · How early can one picture count the turns?

[469](../469-movie/) watched the
wave move around the Fibonacci
clock time. Now **change the
observation time**. At an early
enough instant the brightness is
still on the first descent for
every count in the promised range.
Can three cameras recover the count?

## What to measure

Keep [457's evolution, unit launch
and inward push](../457-nodes/PLAN.md).
Write R=5/2, θ=x/R, k=n/R. The
starting angle is kx+ψ(x) with
smooth real periodic ψ. The first
four derivatives of exp(iψ) in
physical distance have magnitude
at most 1/4. Take N≥2,000,000
known and N/2≤n≤N. Use one time

    t=πR/(4N).

Read J=exp(t/2)|u(t,x)|² at
θ=0, 2π/3, 4π/3. Allow independent
absolute errors of .01/N on J.
Use exact arithmetic.

1. Put c(t)=−1+17t/32−3(1−exp(−t/2))/4.
   At each site find the p in
   [N/5−1/4, 2N/5+1/4] giving the
   closest value of

       F(t,p)=cos²(tp−c(t)/p).

2. Multiply the mean of the three
   values of p by R. Round to the
   nearest integer.

Predict the correct count every
time. Predict **two equally spaced
sites can fail even with exact
readings**. This would give three
as the minimum for a uniform grid
at this clock over all such ranges.
We leave arbitrary pairs of positions
open. A fixed rotation of the grid
can be absorbed into the ripple
and a common phase.

## One camera reads a local slope

Let d=ψ′ in physical distance.
Then |d|,|d′|≤1/4, using the first
derivative of exp(iψ) and the
imaginary part of its second
derivative after removing exp(iψ).
For |τ−t|≤5/N² the calculation
of [469](../469-movie/PLAN.md#why-these-ratios)
applies unchanged,

    Z=kτ+[ψ(x+τ)−ψ(x−τ)]/2−c(τ)/k,
    |J(τ,x)−cos²Z| < 2/k² ≤ 50/N².

Indeed 0<τ<2/N, |c|≤1, and
1+5/16+1/16+1/4+81001/k<2 by
457 after shifting the cosine.
The half difference of ψ differs
from τd by at most τ²/8. Replacing
1/k by 1/(k+d) costs at most
1/[4k(k−.25)]. Thus

    |J(τ,x)−F(τ,k+d)| < 57/N².                               (1)

Throughout the search interval
the angle τp−c(τ)/p lies between
.39 and .79. The sine of twice
this angle exceeds .70. Also
1.95/N<τ+c(τ)/p²<2/N. Thus F
is strictly decreasing in p with
absolute derivative between
1.35/N and 2/N. Projection to
its range cannot increase the
reading error. The local estimate
of Rp therefore differs from n+Rd
by less than

    R(.01+57/N)/1.35 < .019.                                 (2)

## Why averaging three works

The true average of d around the
ring is zero. A three-site average
keeps frequencies divisible by
three, so we need those terms small.
Write

    g=d‴−6d²d′,     a=3/32,      e=2d³−ad.

Then |g|≤1/4 by the imaginary
part of the fourth derivative of
exp(iψ) after removing its phase.
And |e|≤1/128 since for y=4d,
128e=4y³−3y is the cosine of
three times an angle of cosine y.
Hence

    d‴−ad′=g+e′.

Use Fourier coefficients in θ and
put w=3/R=6/5, Wⱼ=(wj)³+a wj.
At positive multiples of three,

    d_{3j}=i g_{3j}/Wⱼ − e_{3j}/[(wj)²+a].

The negative frequencies are
conjugates. These series are
absolutely convergent by smoothness,
as in [467](../467-third/PLAN.md#match-the-first-visible-difference).
For the e contribution apply
Cauchy–Schwarz and the sum of
squared coefficient magnitudes
bounded by mean |e|², from expanding
the mean square after removing
any finite list of harmonics.
Its contribution is at most

    (1/128) √[2/(w²+a)² + 2(1/16+1/24)/w⁴] < .008.

Here the fourth-power tail after
two is bounded by its integral.

The g contribution is the full
mean of g times L(3θ), where

    L(y)=2 Σ_{j≥1} sin(jy)/Wⱼ.

This kernel has the sign of sin y.
Indeed |sin(jy)|≤j|sin y| by angle
addition and induction, and

    Σ_{j≥2} j/Wⱼ < (1/4+1/2)/w³ < 1/W₁.

So its mean absolute value equals
the mean after multiplying by the
sign of sin y. Integrate the sines
over the two semicircles. The g
contribution is bounded by

    (1/π) Σ_{j odd ≥1} 1/(j Wⱼ)
      ≤ [1/W₁ + (1/81+1/162)/w³]/π < .177.

For the odd tail use the term at
three plus half the integral of
x^(-4) from three. Thus the mean
of the three samples of d has
magnitude below .185. With (2),
the count error is below

    .019 + 2.5·.185 < .5.

### Raw brightness and position

One sufficient set of simultaneous
absolute tolerances is

* .004/N on the raw squared length,
* .005 in physical position x,
* .004/N² in clock time.

Normalize using the nominal time.
The shifted-cosine model above
has |Z_x|≤τ/4≤.5/N by the bound
on d′, and |Z_τ|≤.401N using
|c′|≤17/32. The residuals cost
100/N². The raw error is multiplied
by less than 1.001. Using nominal
time in the exponential costs less
than .01/N² since J≤2. Thus the
total is bounded by

    (.004004+.0025+.001604)/N + 100.01/N² < .01/N.

## How to break it

### Two sites at opposite ends

Take n=Fⱼ≥10⁶, N=2n. Compare n
and n+1 at the sites θ=0,π,
adding respectively +δ sin(2θ)
and −δ sin(2θ), .24≤δ≤.26.
The count n+1 is outside the list.
The two readings within either
picture are identical. Rotation
by π multiplies each launch and
velocity by a constant unit phase,
and uniqueness preserves this.

For a signed sine of angular
frequency l let D=|δ|l/R, v=l/R.
After removing the unit phase,
the first four derivative bounds
for exp(iψ) follow from

    order   absolute real part          absolute imaginary part
      1       0                           D
      2       D²                          vD
      3       3vD²                        v²D+D³
      4       max(D⁴+4v²D²,3v²D²)         v³D+6vD³.

In the fourth real part use
d⁴−4dd″−3(d′)² and d″=−v²d.
Combining each row by Euclidean
length gives <1/4 for l=2 with
|δ|≤.26 and l=3 with |δ|≤.1.

At both cameras the two model
frequencies differ by
1.6δ−.4. This is −.016 and
+.016 at the two endpoints.
The bound 1.35/N on the derivative
magnitude and (1) force opposite
signs of the true brightness
difference since 1.35·.016>114/N.
The wave depends continuously
on δ by the bounded-force comparison
of [456](../456-ripple/). Some
interior δ thus gives exactly the
same two readings. Taking one
of them covers the one-site grid.

### Even with the whole picture

For the same n and n+1 take zero
ripples. The pictures are constant.
At t their model angles differ
by π/(4N) up to 10/N², since
|1/k−1/(k+.4)|≤10/N². Hence the
brightness gap is below .8/N,
including both errors in (1).
Errors of .4/N allow the same
midpoint reports throughout.

With no brightness error, let the
larger count be read a little early.
At t its brightness is lower by
monotonicity and (1). At t−5/N²
its angle minus the other angle
is at most

    (π/4−1)/N + 10/N² + (17/32)25/N³ < −.21/N.

Now its normalized brightness
is higher by the sine bound and
(1). That is also true of the
raw brightness since a shorter
wait increases the factor exp(−τ/2).
Continuity gives an exact match in
raw brightness at some intermediate
clock error. These examples limit
the orders of the two tolerances
for this observation time.

## Checks before scoring

Take j=31,32,38,39,40,41 and
N=2Fⱼ. For each j use these
cases in order.

| a | n | ψ |
| ---: | ---: | --- |
| 0 | Fⱼ | 0 |
| 1 | Fⱼ+1 | .26 sin(2θ) |
| 2 | Fⱼ+2 | −.26 sin(2θ) |
| 3 | N−1 | .1 sin(3θ) |
| 4 | N | −.1 sin(3θ) |

For each case take b=−1,0,1
in order. At every site use
report F(t,k+d)+.009b/N. These
synthetic reports fit the true
wave by (1). The local p values
before stress stay at least .042
from both ends of the search
interval, so no clipping is needed.
In `tests.csv` give 90 rows

    j,a,b,n,average,first,call,alone

Give the three-site count estimate
minus n, then the same for the
first site alone. Round these two
shifts down in units of 10⁻⁹.
At b=0 compute them exactly using
the slopes. Give the rounded counts
call and alone from unrounded
estimates. Predict every call
correct, |average| below .32,
and alone=n except n+1 at a=1
and n−1 at a=2.

In `controls.csv` take n=Fⱼ
and n+1 as in the two failures.
Give six rows

    j,N,left,right,pure,clock

Give N times the model brightness
difference, smaller count first,
at δ=.24 and .26. Then use both
pure cases with the larger count
at t and at t−5/N² respectively.
Use the normalization at the actual
time of each model. Round down in
units of 10⁻⁹. Include 114/N on
either side when judging the
actual differences. Predict left
in (.021,.023), right in (−.023,−.021),
pure in (.55,.56), clock in
(−.16,−.15).

Use two independent standard Python
routes with rational enclosures.
The driver uses Machin's formula,
direct exponential and cosine
series, recurrence and bisection
for the frequency. The checker
uses π from the arctangents of
1/2 and 1/3, reciprocal exponential,
angle doubling and Fibonacci
doubling. Invert the model by
arctangent and a quadratic root.
Verify scalar guards, derivatives,
rounding and all signs. Retain
misses and leave disagreement or
insufficient precision open. Check
all rows by default and give
additional detail under `--details`.
