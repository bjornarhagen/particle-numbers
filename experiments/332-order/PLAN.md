# 332 · Which of two waves makes more turns?

Take two unit waves around the circle, x in radians,

    A(x)=exp(i(nx+α)),     B(x)=exp(i(mx+β)).

Both positive counts and both initial angles are unknown.
We know only |n−m|≤N for a given positive integer N.
Compare the counts directly. No list of input labels is
supplied. In particular either count can be arbitrarily
large. How does the required accuracy change with N?

## Predictions

Form the relative wave R=A conjugate(B). This multiplication
is supplied as an operation. The comparison after this
step can use a linear frequency sorter or a camera.

* The ideal sorter of [311](../311-sorter/) needs N
  orthogonal output modes per sign for lossless routing
  of the promised differences. Compare the total power
  in the two ports. The zero frequency goes to neither.
* A camera can take a **single real weighted sum** of
  comparisons at different positions. The smallest
  total absolute weight for unit margin between successive
  labels is

      W_N = (2/M) Σ_{j=1}^r cot(θ_j/2),
      M=N+1,    r=⌊M/2⌋,    θ_j=(2j−1)π/M.

  We predict W_N=(2/π) log N + O(1). For a bounded
  error on each product before weighting, the sharp
  common error threshold is 1/(2W_N). This tests whether
  a better choice of positions or weights removes the
  cost of getting closer to a tie.
* If the detector gives independent binary shots with
  mean equal to a signed comparison, we predict an
  exact minimum worst-case root mean square error
  W_N/√K for an unbiased linear estimate with K shots
  and settings chosen before the readings. Thus the
  number of shots needed for a fixed RMS error grows
  as the **square of the logarithm**.
* Fixed small distortions of the two input phases can
  be tolerated without shrinking them as N grows in the
  averaged comparison. But even if both waves turn
  strictly forward everywhere, the sorter and camera
  can both favor two turns over three.

These are different resources. In particular, the
product error can be chosen differently at every
position. A distortion of the whole field affects many
products together. The shot model is a specified
probability law. We give no minimum cost for arbitrary
feedback or nonlinear decisions.

## A sum with no dependence on the starting directions

Let k=n−m. The imaginary part of R(x+θ) conjugate(R(x))
is sin(kθ). Average this product over x around the circle
and take the imaginary part to get C(θ). At steady rates
one x would suffice. For distortions we use the average.
Define

    w_j = (2/M) cot(θ_j/2),
    S = Σ w_j C(θ_j).

Predict S=1 if A has more turns, −1 if B does and zero
for equal counts. Use the thresholds ±1/2, with both
endpoints assigned to a tie.

Here is a direct proof. For the M angles
θ_j=(2j−1)π/M, 1≤j≤M, the sum of exp(i l θ_j)
is zero unless M divides l, when it is M(−1)^(l/M).
For 1≤k,l<M the sum of sin(kθ_j)sin(lθ_j) over the
grid is therefore

    (M/2)(1_{k=l}+1_{k+l=M}).

Also Σ_{l=1}^{M−1} sin(lθ_j)=cot(θ_j/2) by summing
the geometric series. Pair reflected grid points.
This proves S=1 for each positive k≤N. Oddness gives
the other answers. Write s(k) for the response at
any integer. Then s(k+M)=−s(k), so |s(k)|≤1 for
every k, s(M)=0 and s(M+1)=−1. An out-of-range input
can give the opposite answer.

Since cot(v)−1/v is bounded on (0,π/2], summation gives
W_N=(4/π)Σ_{j=1}^r 1/(2j−1)+O(1), proving the
growth claim. We also have W_N≥1 from the response
at k=1.

## Can any lighter camera have the same margin?

Allow a fixed finite sum or integral of real parts of
products as in [300](../300-aperture/). Each product may
use any fixed finite number of samples of A,B and their
conjugates, at any positions, with a unit complex reference.
Absorb signs and phases into the reference and write D
for the total mass of the remaining nonnegative weight.
Measurable choices with finite total mass are understood.
An overall real constant is free. Use two fixed ordered
thresholds on this one scalar. Unit margin means that
every ideal score in a higher class exceeds every score
in the adjacent lower class by at least one. Weight
cost is measured before combining products.

Average over both starting phases. Every term unbalanced
in either input vanishes. For the remaining terms write
their phase, apart from the reference, as n x + m y
for signed sums of positions x,y. At each fixed k average
over m=N+1,…,N+J and n=m+k, then let J increase. Only
x+y=0 modulo 2π survives by geometric summation and
bounded convergence. Unit margin persists in these
averaged scores. Subtract the score at −k from the one
at k and divide by two. Thus a real signed measure μ
of total variation ≤D on the circle must satisfy

    ∫ sin(kx) dμ(x) ≥ 1,    k=1,…,N.

Indeed the remaining integrand has coefficient minus
the imaginary part of the unit reference. This reduction
uses unbounded common counts. If instead both counts
lie in 1,…,N+1, fix m in the middle and absorb its
phase into the references. The same argument then
requires at least W_{⌊N/2⌋} for N≥2, giving the same
leading logarithm.

### A matching lower bound

On the M grid points put u_j=sign sin θ_j, including
zero at π if present. Form a trigonometric polynomial

    F(x) = |Σ_{l=0}^{M−1} exp(i l x)|² / M²,
    P(x) = Σ_{j=1}^M u_j F(x−θ_j).

The translates of F are nonnegative and sum to one by
the grid identity. At each node only its own translate
is nonzero. Hence |P|≤1 and P(θ_j)=u_j. Pairing the
nodes and expanding the square gives

    P(x) = Σ_{k=1}^{M−1} c_k sin(kx),
    c_k = (4/M)(1−k/M) Σ_{j=1}^r sin(kθ_j) ≥ 0.

The inner sum equals sin²(rkπ/M)/sin(kπ/M) by
telescoping cosines. Integrating P against μ shows
that D≥Σ c_k. Applying the same identity to our
positive weights at the r positive nodes gives
Σ c_k=Σ w_j=W_N, as claimed.

If every real product reading can have any additive
error up to ε in absolute value, all shifts through
±εD of the final score are possible. Hence for D>0
each ordered gap must exceed 2εD for certainty. The
same reduction with margin 2εD forces ε≤1/(2W_N).
Equality would require the entire mass D to survive
both averages, since losing any mass makes the bound
strict. Then almost every term is already independent
of the starting angles and common count. There are
only finitely many ideal scores. Their actual gaps
must strictly exceed 2εD, contradicting optimality.
Conversely our weights tolerate every ε<1/(2W_N).
A constant score cannot distinguish three labels.

### If the camera is misplaced

For the explicit sum, allow each separation to change
by any amount up to ρ radians, still using co-located
samples of A and B at each point. The score error is
at most Nρ W_N. Thus ρ<1/(2N W_N) suffices. To try
to break it, use k=N and move each θ_j by ±ρ with
the sign of cos θ_j, choosing either at zero. Then
the new score is exactly

    cos(t) − G_N sin(t),   t=Nρ,   G_N=Σ w_j |cos θ_j|.

Indeed Nθ_j is an odd multiple of π minus θ_j.
Since Σ w_j(1−cos θ_j)=(2/M)Σ sin θ_j≤1,
we have W_N−1≤G_N≤W_N. At ρ=c/(N W_N) for fixed
c>1/2 this score tends to 1−c, below the threshold.
This proves the leading constant for independent
bounded placement errors on this design. A common
rotation of both positions in each pair cancels.

## What do independent shots cost?

At a chosen separation θ take an independent binary
shot X=±1 with conditional mean C(θ). This is the
two-output interference law. For two unit arrows z,y
the two fractions |z±iy|²/4 sum to one and differ by
Im(z conjugate(y)). For an averaged comparison choose
a uniform starting point independently on each shot.

Choose θ_j with probability w_j/W_N independently on
each shot. The mean of X is s(k)/W_N on the promised
inputs. With K independent shots return W_N times their
sample mean. The estimate is unbiased and has variance

    [W_N²−s(k)²]/K.

For sharpness allow arbitrary joint randomization of
all K settings, coefficients and a constant before
any shots, independent of the input. Use any linear
combination c+Σ a_j X_j unbiased for sign k including
zero. At k=0 all X_j are independent fair signs given
the design. Thus mean square error there is at least
E Σ a_j². If this is finite we can take expectations
of the weighted settings to obtain a signed measure
representing the odd part of the desired response.
The lower bound above gives E Σ |a_j|≥W_N. Cauchy–Schwarz
therefore gives E Σ a_j²≥W_N²/K. This proves the exact
worst-case optimum for this class.

With thresholds ±1/2 the explicit strategy errs with
probability at most 4 W_N²/K by the variance bound.
We test the exact binomial probabilities too. Neither
the variance optimum nor this upper bound proves
an optimal shot count for a prescribed success probability.

## A sorter and two uneven waves

Normalize power by spatial mean. For any unit relative
wave R let d_l be its Fourier coefficients. By orthogonality
and mean-square convergence,

    C(θ) = Σ_l |d_l|² sin(lθ),      S = Σ_l |d_l|² s(l).

Indeed the power sum is one and translation is an
isometry. The ideal directional sorter returns the
positive-frequency power minus the negative-frequency
power. Its formula replaces s(l) by sign l. On the
promised band the two formulas agree even for mixtures.
By [311](../311-sorter/) a passive linear network
sending unit power from each of the N positive pure
modes into one port needs at least N orthogonal output
modes there. Sum the squared row norms of its matrix
restricted to those inputs. Each is at most one and
their sum must equal N. The same holds on the negative
side. This concerns full routing. The multiplication
forming R is a separate operation. Sorting arbitrary
frequencies requires unbounded mode capacity.

Suppose each input phase differs pointwise by at most
γ from a steady phase with its own arbitrary start.
For γ<π/12 the relative coefficient at the desired k
has magnitude at least cos(2γ) by projecting onto
the ideal phase. Its power exceeds 3/4. Each remaining
unit of power contributes at most one in magnitude
in either formula. Thus both comparisons pass with
the same thresholds for **all** promised differences.
There is no claim that this distortion bound is sharp.

But a wave need not turn steadily. Use position y in
turns, e(y)=exp(2πiy), 0<r₀≤1/2 and

    A=e(y+2 min(y/r₀,1)),    B=e(2y),    0≤y≤1.

Both phases are strictly increasing. The counts are
three and two. The relative wave agrees with e(−y)
outside the short arc [0,r₀]. Its Fourier coefficient
at −1 is exactly 1−r₀ because the two extra turns
average to zero on that arc. For r₀≤1/8 this mode
has power greater than 3/4. Thus **both** designs
must report the wrong order with strict margins.
The piecewise linear phases can be smoothed by averaging
small translates of their lifts with a smooth nonnegative
kernel of integral one. This preserves the counts and
strictly positive rates. Uniform convergence and the
strict power margin preserve the wrong answer.

For a direct camera calculation let u=θ/(2π) in (0,1/2).
Factor out e(−u) from the averaged relative product.
The remaining factor is 1−2r₀ for u≥r₀. For u<r₀
it is

    1−r₀−u + (r₀−u)e(2u/r₀) + r₀ [e(2u/r₀)−1]/(2πi).

The overlap of the two fast arcs contributes the middle
term. Their two non-overlapping pieces each contribute
the integral of e(2y/r₀) from 0 to u, giving the last
term. This permits testing the formula outside the
simple power bound.

## Tests before scoring

Use standard Python in `order.py` and independently in
`check.py`. No input tables, pilots or newly simulated
waves. Use integers and fractions with outward error
bounds. Store noninteger outputs as nearest millionths.
Require the full enclosures to round to the reported
values. A straddled decision stays unresolved.

### Try to beat the cost

Use

    N = 1,2,3,4,5,6,7,8,15,16,31,32,63,64,127,128,255,256,511.

In `weights.csv` save N,r,W_N, the product error
threshold, G_N and the misplaced score at k=N and
ρ=3/(4 N W_N). Require W_N≥1 and W_N−1≤G_N≤W_N
allowing the equality cases by direct identities.
Predict a wrong answer on that placement for every
N≥2, and a correct one at N=1. Check the guaranteed
smaller displacement 2/(5 N W_N) too.

For each N test all signed k from −N−2 through N+2,
including the aliases. Compute the weights by cotangents
and the responses by summing products in the driver.
Independently form weights by summing the sine
progression. Recover the total also from the sine
coefficients c_k and require their nonnegativity,
using the exact zeros when rk is a multiple of M.
Test the dual polynomial at every grid node against
its prescribed sign. For these trigonometric identities
require absolute error less than 10⁻¹² including
allowances. The full-circle bound and lower bound
require the proof.

### Replace fixed errors by shots

In `errors.csv` use each N above and K=9,49,225,961.
Save N,K, the worst-case mean square error and the exact
binomial success probabilities rounded as above for
an equal pair and for either strict order. With X the
number of positive shots, threshold the value
W_N (2X/K−1). Check that the two nonzero signs have
identical success probabilities by reflection. Require
the variance bound at both kinds of input. Predict
at N=511 that the worst success probability is below
1/2 with 9 shots and above 99% with 961 shots. Also
predict that an equal pair is at least as hard as a
strict order in every row. Treat this as a separate
guess, since threshold rounding could matter.

Bound the positive-shot probability by a dyadic approximation
of at least 52 bits after the binary point, with certified
absolute error. That error times K bounds the change
of every binomial probability by coupling each pair
of shots with the same uniform random number. The
driver sums the binomial masses directly. The checker
uses the expansion for a tail beginning at l≥1,

    Σ_{j=l}^K (−1)^(j−l) binom(K,j) binom(j−1,l−1) p^j.

Expand the powers of 1−p or differentiate to verify
the identity. Use exact rational arithmetic on the
dyadic value and check the threshold indices against
the true W_N enclosure.

For comparisons very near one, bound the strict-order
success directly by evaluating the tail at both dyadic
endpoints. It is increasing in p by the same coupling.
The tie calculation uses p=1/2 exactly. Use W₁=1
exactly when needed.

### Can three turns look smaller than two?

In `distortion.csv` use N=3,7,15,31,63,127 and
r₀=1/2,1/4,1/8,1/16,1/32. Save N,r₀, the exact
power at −1, the camera score and its answer, with
−1 meaning the incorrect order. Keep r₀ and the
power as exact fractions. Require the wrong order
for r₀≤1/8 and check the corresponding power bound
for the sorter. Predict the camera still gives the
wrong order at r₀=1/4 in every row, and that at
least one camera gives a tie at r₀=1/2. Use the
closed formula above and independently split the
spatial integral at the breakpoints of both phase
functions, integrating each affine phase exactly
apart from bounded trigonometric errors.

### Numerical allowances

Use a common integer scale 2¹⁰⁰. Bound π by alternating
arctangent sums at 1/2 and 1/3, taking at least 72
terms and the next for the other bound. Compute
sin and cos on [−π/2,π/2] by Taylor polynomials
through degree 60, bounding the first omitted Taylor
remainder by 2⁶¹/61! and using the angle error
directly. In the driver start with one rounded root
exp(iπ/(2M)). Generate its powers by multiplication
and rounding at this scale. Require a complex error
below 2⁻⁹⁷ for the base. The error after j≤4M steps
is below j·2⁻⁹⁵ for j>0 by induction, since each
step multiplies the previous error by at most
1+2⁻⁹⁷ and adds less than 2⁻⁹⁷+2⁻⁹⁹. Independently
evaluate the angles directly after quadrant reduction.
Use intervals also for quotients, products and the
misplaced angles. For large sums fixed-point integer
endpoints with outward rounding are sufficient.

Record each miss separately. The laws of the devices
and their noise are assumptions. None of these tests
is a measurement on physical equipment.
