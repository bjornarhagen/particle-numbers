# 499 · A fixed instant for every count

[474](../474-aliases/) ruled out a fixed number
of noisy **brightness** snapshots with no upper
count. Try changing the sensor. When the field
is zero its velocity can still be large.

## One reading per site

Take [457's launch](../457-nodes/PLAN.md), now
including zero. On a ring of radius R=5/2 write
x for physical distance. For integer n≥0 put
k=n/R. The equation and initial data are

    u_tt + u_t/2 = u_xx + (1−|u|²)u,
    P(x)=exp(i[kx+ψ(x)]),     u(0,x)=P(x),     u_t(0,x)=−5P(x)/4.

The real angle error ψ is smooth and periodic,
with each of the first four x derivatives of
exp(iψ) bounded in magnitude by 1/4. Put d=ψ′.
Then |d|,|d′|≤1/4.

At **T=.1** take the local scalar

    r = exp(T/4) |u_t + u_x + u/4|.

Allow independent errors of .0005 in r and .01
in physical position. Use an exact clock. This
requires the magnitude of a coherent combination
of derivatives and field. No phase comparison
between sites is needed. We assume unlimited
dynamic range and fixed **absolute** error. Fixed
spacing finite differences would be a different
sensor.

Use this known function of a trial slope q:

    C = 17/16,    A(s)=exp(−s/2),
    h(s,q) = cos(qs)−sin(qs)/q,    h(s,0)=1−s,
    J(q) = ∫₀ᵀ exp(−iqs) [C h(s,q)−A(s)h(s,q)³] ds,
    m(q) = |−1+iq+J(q)|.

For each report choose q≥.15 giving the closest
m(q), clipping at the low end. Take the mean b
of these q estimates. Numerical errors up to
.00001 per estimate are also allowed.

* **If n is positive** use three equally spaced
  sites and round Rb to the nearest integer.
* **If n may be zero** use four equally spaced
  sites. Give zero if b<.256. Otherwise round Rb.

Predict recovery for every allowed launch,
with no count ceiling, waiting for a trigger,
or knowledge of any period of the ripple.
Also predict that one fewer site on each
uniform grid can give ambiguous reports within
the stated errors.

## Follow one traveling derivative

Set y=exp(t/4)u and F(s,y)=(C−A(s)|y|²)y.
Then y_tt−y_xx=F and the launch velocity for y
is −P. If X=x+T,

    (y_t+y_x)(T,x) = [−1+i(k+d(X))]P(X)
                    + ∫₀ᵀ F(s,y(s,X−s)) ds.

This is integration along one characteristic,
since (∂t−∂x)(y_t+y_x)=F. It never divides by
the field. On the ray the two starting points
feeding y at time s are X and X−2s. Replace
P(X+v) by P(X)exp(iqv) with q=k+d(X).
The error is at most v²/8 by |d′|≤1/4.

Until a first exit from |y|≤1.01, the force
has length at most .45 and Lipschitz constant
2.1 on that disk. Indeed A≥.95, so the maximum
of Cr−Ar³ there is at √(C/(3A)), with square
4C³/(27A)<.45². The two real derivative
eigenvalues are C−Ar² and C−3Ar².

In [the wave formula](../472-ceiling/PLAN.md#keep-the-force-in-the-first-picture)
the plane replacement turns the initial terms
into P(X)exp(−iqs)h(s,q). The errors are at most
s²/4 in the endpoint average and s³/6 in half
the initial velocity integral. The force costs
at most .45s²/2. Their sum is below .492s² for
0<s≤T. When |qs|≤π/2 we have |h|≤1. Otherwise
|h|≤√(1+q⁻²)<1.003 since |q|>15. Thus the
total length stays below 1.01. Every point
has such a ray, so there is no first exit.
The same local wave construction as in 472
applies through T.

Consequently the reading without detector error
differs from m(k+d(X)) by at most

    2.1 × .492 × T³/3 < .000345.                         (1)

This uses the force on the plane approximation
only inside J. It bounds the actual nonlinear
solution, even when the wave passes through zero.

## Why the inversion is stable

In h write sin(qs)/q as the integral of cos(qv)
from 0 to s. Then |h_q|≤1.05s, |h_qq|≤1.04s².
Hence

    |J|≤.045,
    |J′|≤(.45+2.1×1.05)T²/2 < .0133,
    |J″|≤(.45+4.2×1.05+2.1×1.04+6.06×1.05²)T³/3 < .005.

For the last term use |∂²F/∂h²|≤6.06 on the
real interval. The unit directions of −1+iq
and −1+iq+J differ by at most .045/√.955<.0461.
Indeed the squared distance between two vectors
is the square of the length difference plus
the product of lengths times the squared
distance of their unit directions. Projecting
the derivative i+J′ onto the second unit
direction gives

    m′(q) ≥ q/√(1+q²) − .0461 − .0133.

This exceeds .088 for q≥.15, and .18 for q≥.25.
The function is even. For |q|≤.15, the second
derivative of m² divided by two is at least
(1−.0133)²−1.06×.005>0. Thus m increases on
the whole positive axis and tends to infinity.

At positive counts the true slope is at least
.15. Projection to the range cannot increase
the reading error. The slope error including
numerical inversion is at most

    (.0005+.000345)/.088 + .00001 < .00962.

The average d on a uniform three-site grid has
magnitude below [.185](../471-early/PLAN.md#why-averaging-three-works).
At four sites it is below [.131](../472-ceiling/PLAN.md#invert-in-squared-slope).
We use these bounds on the translated grid
X=x+T. The allowed position errors cost .0025
more in either mean. Therefore

    |b−k| < .185+.0025+.00962 < .2      at three sites,
    |b−k| < .131+.0025+.00962 < .144    at four sites.

At four sites b>.256 for every positive count.
At zero the slopes can have either sign but
have length at most .25. By monotonicity and
the derivative bound above .25,

    b ≤ .25+.000845/.18+.00001 < .256.

The two claims follow.

## Ambiguous reports

Use exact sites with X/R at the listed angles.

1. At 0 and π compare n and n+1 using respectively
   +.25 sin(2X/R) and −.25 sin(2X/R) as the angle
   errors. At both sites the total slopes agree
   at k+.2. These profiles meet [471's derivative
   bounds](../471-early/PLAN.md#two-sites-at-opposite-ends).
2. At 0, 2π/3 and 4π/3 compare zero and one
   with [475's two profiles](../475-zero/PLAN.md#build-the-two-launches-from-their-slopes)
   at s=r=0. The slopes are −.249,.249,.249
   for zero and .249 throughout for one.

In both comparisons (1) lets the detector
report the same m of the common slope magnitude.
This is ambiguity under measurement errors.
The true derivative lengths need not match
exactly. These controls concern uniform grids.

## Checks before running

Use X/R=2πj/M with j from zero through M−1.
Tabulate **possible reports**, using (1) to
verify that they are allowed. No PDE mesh is
needed. Floor m(|k+d(X)|) to nine decimal places,
then add the stated bias equally at all sites.
The largest construction error is below
.000345+.0001+.000000001<.0005.

* In tests.csv take M=3, counts 1, 2, 5, 13,
  34, 144, 1597, 10⁶, 10¹², 10¹⁸. For each
  use in order a pure launch, ±.26 sin(2θ),
  ±.1 sin(3θ), positive then negative, where
  θ is the angle around the ring. For each
  profile use biases −.0001, 0, .0001. Predict
  all 150 counts correct. Rounding from just
  the first site should miss exactly 60, on
  the second harmonics. All these profiles
  meet the bounds of 471.
* In controls.csv use M=4 at n=0,1,5,10¹² for
  the ±.26 sin(2θ) profiles with the same three
  biases. Predict all 24 counts correct.
  Add the ten opposite pairs above for the ten
  positive test counts, then the three-site
  zero and one pair. Use zero bias. Predict that
  rounding the single common slope estimate
  times R in each pair gives one of the two
  counts, so this answer must fail for the
  other.

For these tests all arguments of m are positive
and above .15. Invert to the nearest **lower**
multiple of .000001, using the exact bracket
defined by the adjacent multiples. Compute the
mean from these stored slopes. At a tie round
the turn upward. Store reports as integers in
billionths and slopes in millionths.

The programs will compute J by integrating
the two and four harmonics in exp(−iqs)h and
exp(−iqs)h³. The second check will expand the
real trigonometric products independently and
verify the report and inverse brackets. Use
exact rational bounds or integer enclosures
for every deciding comparison. Include both
the inversion and the analytic error checks
in the replay.
