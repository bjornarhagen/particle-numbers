# 452 · Does one flash of the damped ring pick out Fibonacci turns?

[348](../348-golden/) uses two angle
readings on a rotating linear wave.
Try **one brightness**, anywhere on
the original damped nonlinear ring.
Use no other wave and no spatial
filter. Can we give every arrow
the same inward push and then just
wait?

## Launch and predictions

Use the [156 equation](../156-persist/)
with the same damping. Change the
radius to R=5/2, so x has period 5π.
For positive integer n let k=n/R
and let φ be arbitrary.

    u_tt+u_t/2 = u_xx+(1−|u|²)u
    u(0,x)=exp(i(kx+φ)),       u_t(0,x)=−5u(0,x)/4
    α=(3−√5)/2,               T=πRα

At time T report Fibonacci for

    |u(T,x)|² > exp(−T/2).

This is the golden angle in the
**clock**. We supplied the time,
radius and initial velocity. The
launch takes growing spatial
precision and energy of order n².
The question concerns the initial
count. A zero during the wait is
allowed. Brightness gives the
same answer everywhere.

* Predict exact recognition for
  every n≥100, even with independent
  absolute errors up to 1/(8n²)
  in time and brightness. Keep the
  nominal threshold fixed. A known
  ceiling N lets us use 1/(8N²).
* Predict neither error can improve
  in **order** for this picture.
  With errors of order 1/n² with a
  larger constant, even a different
  decision on the same brightness
  can fail on infinitely many pairs.
* From rest instead, predict the
  whole picture is below threshold
  for all n≥400 at time T.
* Test every n from 1 through 99
  separately. Predict at least 95
  correct with the push. Also risk
  the stronger prediction of all 99.
  Predict at least three missed
  Fibonacci counts in these 99 at
  rest. Keep all exceptions.
* Time T is just below three.
  At time **three**, with the push
  and the original threshold, predict
  233 still bright, 377 and 610 now
  dim, and 466 now bright. This
  tests the cost of rounding.

## A single oscillator

Substitute u=a(t)exp(i(kx+φ)) with
real a. This solves the equation
exactly if

    a″+a′/2+(k²−1)a+a³=0,       a(0)=1.

The initial derivative is −5/4 or,
in the control, zero. The derivative
of a′²+(k²−1)a²+a⁴/2 is −a′².
Its initial value is at most
k²+17/16. Therefore |a|<7/4
(check the potential at 7/4)
and |a′|<k+2. The solution exists
for all future time. Uniqueness
for this smooth launch also follows
by the energy estimate on the
difference of two solutions with
bounded amplitudes, as in 156.

Set y=exp(t/4)a. Write C=17/16,
λ²=k²−C, b=y′(0), and h=1−exp(−t/2).
Thus b=−1 with the push or 1/4
from rest. We have

    y″+k²y = Cy−exp(−t/2)y³,
    E = y′²+λ²y²+exp(−t/2)y⁴/2,
    E′ = −exp(−t/2)y⁴/4.

From now on take n≥100, so k≥40.
Since E(0)=λ²+b²+1/2,

    y²≤1+3/(2λ²)<1.001,       |y|≤M=1.001.

At any time up to 3.001 define

    B=b²+h/2−∫₀ᵗ exp(−s/2)y(s)⁴ ds/4.

The energy identity gives the exact
brightness test

    (y²−1)[λ²+exp(−t/2)(1+y²)/2] = B−y′².                  (1)

The bracket lies between .999 k²
and k². The integral lies between
0 and h·1.001²/2. Thus .99<B<1.39
with the push and B<.46 from rest.
Use .776<h<.778 at 2.999≤t≤3.001
and the monotone upper bound on h
at earlier times. Here and below
the time and exponential inequalities
are finite checks too.

## Why this push and radius?

Close to a return, the excess
brightness in (1) depends on the
**speed** of the oscillator. Estimate
this speed to within a term that
shrinks with n. At 0≤t≤3.001 we
claim

    y′(t)=−k sin(kt)+c(t)cos(kt)+r(t),
    c(t)=b+Ct/2−3h/4,           |r(t)|≤12/k.               (2)

The second term includes both a
linear correction and a contribution
from the cubic force. At T the sum
of these two corrections is just
over one. The push sets b=−1
to cancel most of it. The same
choice keeps B near one. The radius
sets the scale of k sin(kt), so we
want that expression well below one
on Fibonacci returns and well above
one on the other counts.

To prove (2), write F(s,z)=Cz−exp(−s/2)z³.
Integrate the forced oscillator
against sin(k(t−s))/k for y and
cos(k(t−s)) for y′. Since |F(s,y)|≤CM,

    |y(s)−cos(ks)| ≤ (1+CMs)/k.

On |z|≤M the derivative of F in z
has magnitude at most 2C, and at
most C after s=1, since M²<C
and exp(−1/2)<2/3. Replacing y
by cos(ks) in the force integral
for y′ costs at most

    C[3.001+1+CM(3.001²+1)/2]/k < 10/k.

Use cos³ z=(3 cos z+cos(3z))/4.
The constant frequencies in the
products with cos(k(t−s)) give
Ct/2−3h/4 times cos(kt). The
linear oscillation costs at most
C/(2k) by exact integration. A
term exp(−s/2)cos(θ+ωs) integrates
to at most 2/|ω| in magnitude by
parts. The remaining cubic terms
thus cost at most

    [3/8+(1+1/2)/8]/k.

These estimates give (2).
At 2.999≤t≤3.001, the pushing
case has 0<c(t)<1/64. At rest
add 5/4 to c(t).

## Why Fibonacci?

Take m nearest to nα and ε=nα−m.
Use [348's integer gap](../348-golden/).
The switch from 1−α to α replaces
its nearest integer by n minus that
integer. In these coordinates

    D=n²−3mn+m² = ε(√5 n+ε).

For Fibonacci counts |D|=1.
Otherwise |D|≥4. Hence at n≥100

* Fibonacci gives n|ε|<.45 and
  |k sin(kT)|<.566.
* Other counts give n|ε|≥4/(√5+1/200)>1.78,
  so |k sin(kT)|≥k sin(1.78π/n)>2.2
  by sin x≥x−x³/6 on [0,1].

Here kT=πnα. Equation (2) leaves
|y′(T)|<.882 in the first case
and |y′(T)|>1.884 in the second,
so (1) separates them.

At rest with n≥400 the remainder
in (2) is at most .075. In the
Fibonacci case |cos(kT)|>.999,
so |y′(T)|>1.25·.999−.566−.075.
This is too close to decide with
B<.46. A sharper energy bound
works for all n≥400.

For 0≤s≤3.001 let z=cos(ks).
Since |y⁴−z⁴|≤4M³(1+CMs)/k,
the integral in B changes by at
most M³[3.001+CM·3.001²/2]/k.
The identity cos⁴ x=(3+4 cos 2x+
cos 4x)/8 and the integral estimate
above give an additional error at
most (4+1/2)/(32k). Therefore

    B ≤ b²+5h/16+9/k < .363

at k≥160 from rest. The speed
bound 1.25·.999−.566−.075 exceeds
.607. In the other case
|y′(T)|>2.2−1.266−.075>.85.
This proves the rest prediction.

## The cost of a single frame

Since |y″|≤1.01 k², an error in
time of at most 1/(8n²) changes
y′ by at most .0202. In the
pushing case this leaves |B−y′²|
above .16 with the correct sign.
Thus |y²−1|≥.16/k²=1/n². Returning
to actual brightness multiplies
this difference by exp(−t/2)>.22.
Using exp(−T/2) for the threshold
instead of exp(−t/2) costs less
than .015/n² by the mean value
theorem. Hence even a further
1/(8n²) brightness error is safe.

Conversely, take n=F_j with j
even and n≥100, and l=2n. Use
F₁=F₂=1. We have ε>0 by the
alternating Fibonacci error in
348 (or the recurrence applied to
αF_j−F_{j−2} for j≥2).
At l the nearest error is 2ε,
so D becomes four times as large
and l is outside the sequence.
Write d for either count.

* With only brightness errors
  bounded by 10/d² both can report
  exactly exp(−T/2). Indeed
  d times the nearest error is
  below 1.8. By (2), |y′(T)|<2.6.
  Use (1), its bracket bound and
  exp(−T/2)<.224.
* With only unknown time errors
  bounded by 16/d², both can
  again give that same reading.
  At n, delay by 16/n². The first
  even-index term here is 144, so
  T+16/n²<3.001. The sine
  term in (2) now has magnitude
  at least k sin(6.4/n)>2.54,
  since the positive angle after
  removing whole half-turns is at
  most (6.4+.45π)/n. Thus y²<1
  and the nominal threshold is
  crossed. At l, advance to time
  Rπm/n, less than 4/n²=16/l²
  earlier. The sine vanishes and
  (1) gives y²>1. Use continuity
  on both intervals.

This is a limitation on the one
frame with unknown errors. It
does not cover observations of
velocity or multiple times.

## Finite verification

Use all counts 1,…,99, then
100,144,233,377,466,610,754,987.
For each of these 107 inputs save

    tests.csv       n,fib,gap30,bright
    controls.csv    n,rest30,rest,three30,three

in this order. Use one or zero for
each truth value or brightness call.
Give signed excess over exp(−T/2)
in units of 2⁻³⁰, rounded down.
Use true signs for the calls.
The main case is the push at T.
Controls are rest at T and push
at 3. Test every forecast, including
each of the 99 labels as part of
the full-range prediction. Report
every mismatch, even in controls.
Check that for n≥100 the absolute
gap exceeds 1/(8n²) in the main
case. If a rounding cell or sign
cannot be proved, or the two
programs disagree, retain that
failure and leave it open.

Use two standalone standard Python
calculations. No fitting. Use
integer arithmetic for polynomials
and rational bounds. In both routes
enclose T within 2⁻¹⁰⁰, choose a
rational sample inside, and allow
the time difference using |a′|<k+2.
Enclose exp(−T/2) to 2⁻⁹⁶ or
better. Verify the numerical
inequalities for π, √5, T and
h used above. The driver uses
Machin's formula with alternating
series, integer square root and
exponential series. The checker
uses π=4(atan(1/2)+atan(1/3)),
square root by bisection and
reciprocal exponential with a
geometric tail. The driver builds
Fibonacci counts by addition.
The checker tests the integer gap
and checks that every unit gap
in range follows that recurrence.

### Error test for both integrations

Put w=max(1,k), v=a′/w,
L=w²−k²+1. Then

    a′=wv,     v′=−wa−v/2+(L−a²)a/w.

Check the residuals of the two
equations throughout each polynomial
step. Use Euclidean errors. The
linear rotation contributes zero
to the derivative of squared error.
Damping contributes a nonpositive
term. On |a|≤2, the last term has
derivative of magnitude ≤12. Thus
the norm grows at rate ≤6 times
itself plus the residual norm,
by 2|xy|≤x²+y². The total error
over time at most 3 is bounded by
the sum of the initial error and
integrated residual norms times
exp(18)<2²⁷. Require the bound
after multiplication to be below
2⁻⁴⁸. Since |a|<7/4, applying
the estimate up to any first
exit of the approximation from
|a|≤2 excludes such an exit.

* Driver. Use a scalar polynomial
  p in r∈[0,1] on a step of
  length H, continuity of p and
  p′, with prime now meaning r
  derivative. Start from a rounded
  first slope. Compute coefficients
  from the scalar second order
  equation by successive powers.
  Sum the absolute coefficients of

      p″+Hp′/2+H²[(k²−1)p+p³]

  divided by Hw for the integrated
  residual bound. Here v=p′/(Hw).
* Checker. Propagate three polynomials
  p,q,z for a,v,a² by the first
  order equations, replacing p² by
  z and using z′=2Hwpq. Use
  continuous p,q and reinitialize
  z on each step. Bound the
  integrated errors by the absolute
  coefficient sums of

      p′−Hwq,
      q′+H(wp+q/2−(L−z)p/w),

  plus H/w times the product of
  the absolute coefficient sums of
  p and z−p². This last term checks
  the true cubic regardless of the
  auxiliary approximation.

Start near 40 terms with step
length at most min(3/64,1/(2w))
and at least 144 fractional bits.
These are numerical settings only.
Keep the error test, readings,
threshold and controls fixed if
more accuracy is necessary.
Check all rows by default. Use
`--details` for extra reporting.
