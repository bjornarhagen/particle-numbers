# 436 · How many dim arrows can spoil the count?

Make every arrow the same length,
then take the [average step of 428](../428-neighbors/).
This cures the bias of a bright and
a dim half of a wave in [433](../433-amplitudes/).
Now put the errors **on the individual
arrows**, before changing their lengths.

We predict a sharp cutoff. With
400 sites, even two completely
untrustworthy arrows can be safe.
With **three neighboring arrows**
almost dark, three turns and four
can give exactly the same average,
even if the original turning was
perfectly steady.

## What we measure

Use [433's frozen picture](../433-amplitudes/PLAN.md#one-measurement).
Take J=4M² sites s_j=j/J for
integers M≥10, hence J≥400.
The unknown count n is an integer
in 1,…,M². The complex samples are

    u_j = r(s_j) exp(2πi(ns_j+φ+f(s_j))),
    ∫r²=1,     ∫r′²≤K²,     r>0,
    |f′|≤δ,    n+f′>0,     0≤δ≤1.                             (1)

Use real C¹ periodic r,f of period one,
any starting phase φ and K≥0. As in
433 integrals cover one lap. Here the
samples supplied to the instrument are

    v_j=u_j+d_j,        |d_j|≤ν.

The errors are arbitrary complex
numbers and can act together. Use
one copy of each sample in both
of its incident products. With
cyclic subscripts report one mean

    R=J⁻¹ Σ conjugate(w_j) w_{j+1}.

* Normalized instrument. Put
  w_j=v_j/|v_j| for nonzero v_j.
  If v_j=0 use any unit direction.
  All guarantees allow even adversarial
  choices there. Every failure witness
  will use only nonzero samples.
* Raw instrument. Put w_j=v_j.

Use exact sites and operations after
the sample errors, with no further
reading error. Allow any processing
of R alone. Require certainty on every
allowed input, for either the count
or just its prime label. One is a
nonprime.

## Predictions

Put

    K_c = π/(1−2/J),
    B = max(0,1−K/K_c),
    F = min(B,(B²/J)^(1/3)).

For the normalized instrument and
**every** J,δ,K in (1) we predict

    ν ≤ F/1000       permits certainty,
    ν ≥ 400 F, ν>0   permits identical reports.                (2)

These are uniform bounds on the
error radius. We claim sharp order,
leaving a gap between constants.
In particular,

* at fixed K<π the radius has order
  J^(−1/3),
* at K=π it has order 1/J,
* at fixed K>π no positive error
  allowance is safe for large J.

For fixed K and δ we also predict
the sharp leading scale for the raw
instrument. Take ν=C/√J at C≥0
fixed and use the power difference
D(K) of [433](../433-amplitudes/PLAN.md#the-power-difference).
For all sufficiently large J,

    2πδD(K)+C² < π       gives certainty,
    2πδD(K)+C² > π       permits identical reports.             (3)

This leaves equality open. Depending
on K and δ, normalizing can improve
or damage the error tolerance. Both
failure claims give a common report
at n=3 and n=4.

## At most two exceptional sites

Sort the true lengths from smallest
to largest as r₁*,…,r_J*. For each i
we have

    r_i* ≥ 1−[1−(i−1)/J] K/π.                               (4)

To see this put s=r_i*. If s<1,
at least i sample values are ≤s.
Cut the ring there. The longest
interval has length at most
L=1−(i−1)/J. On each such interval
the function (r−s)₊ vanishes at the
ends. By the [sine bound in 433](../433-amplitudes/PLAN.md#normalize-each-arrow-first)
rescaled to each interval, its
combined L² norm is at most LK/π.
One can also apply the bound to each
open component of r>s and sum, since
their lengths are at most L. Thus
1=‖r‖₂≤s+LK/π. For s≥1 (4)
holds directly.

Suppose K<K_c and ν≤F/1000.
Mark two sites with the smallest
true lengths, breaking ties arbitrarily.
Every unmarked site has length at
least B. Its angular error α_j in
radians has

    |α_j| ≤ 2ν/r(s_j) ≤ .002.

Indeed the disk of possible readings
excludes zero. The angle is acute
or zero, with sine of its magnitude
at most the relative error. Use
sin t≥2t/π on [0,π/2].

In the following sums set α_j=0 on
the two marked sites and put their
actual angular errors in a separate
list γ_j, zero elsewhere. We have

    Σ |α_j|³ ≤ 64·10⁻⁹.                                      (5)

For K<π/2 use r_i*≥1/2 and
Jν³≤B²·10⁻⁹. For K≥π/2 and
i≥3 use r_i*≥B+(i−3)/(2J).
The sum of the inverse cubes of
these latter bounds is at most

    B^(−3) + ∫₀^∞ (B+x/(2J))^(−3) dx
      = B^(−3)+J/B².

Multiply by 8ν³ and use both parts
of the minimum defining F.

### Why two completely wrong arrows can be safe

Write a=2π/J. After removing the
steady direction an, the normalized
complex sum JR has angles

    p_j+b_j,       p_j=t_j+α_{j+1}−α_j,
    t_j=2π[f(s_{j+1})−f(s_j)],     b_j=γ_{j+1}−γ_j.

Here |t_j|≤a and Σ p_j=0. At most
four b_j are nonzero. Without p_j,
two separated marked sites give
cancelling sine pairs. Adjacent
marked sites give three contributions
of the form

    sin x + sin y − sin(x+y).

Their sum has magnitude at most
3√3/2. At an extremum on the
two-angle torus the three cosines
are equal. Thus y equals x or −x
modulo 2π. In the second case the
sum vanishes. In the first case
cos(2x)=cos x, giving cos x=1
or −1/2, as claimed.

Now |p_j|≤a+.004<.020. Use
|sin p−p|≤|p|³/6. By convexity,
|x+y+z|³≤9(|x|³+|y|³+|z|³).
On the four possible exceptional
edges include the extra cost

    |sin(b+p)−sin b−sin p|≤2|p|.

Using (5), the absolute imaginary
part of the rotated sum is at most

    3√3/2 + 9[Ja³+128·10⁻⁹]/6 + 8·.020 < 2.8.

The real part is at least
J(1−.020²/2)−8 > .97J. Therefore
the angle differs from an by less
than π/J, since tan(π/J)≥π/J.
Round to the nearest steady direction.
This proves the first claim in (2)
for K<K_c. When K≥K_c that claim
only needs ν=0 and the same proof
uses every α_j=0.

In fact **any two** samples may
be completely corrupted if the rest
are exact, for any K. Erasing those
two samples and using any unit
fallback at each also qualifies.
The proof relies on reusing a given
sample on both its incident edges.

## How three dim sites can defeat normalization

Use steady counts three and four
with the same lengths. Rotate the
site arrows by zβ_j on the former
and −zβ_j on the latter, continuously
from z=0 to z=1. The complex sample
error throughout is at most

    r(s_j) min(2,|β_j|).

None of these samples vanishes.
Remove each steady angle an from
the respective sum JR. The results
are conjugates. The first is

    T(z)=Σ exp(i z(β_{j+1}−β_j)).

In coordinates rotated instead to
the common midpoint 3.5a, the
two sums are again conjugates.
The first becomes exp(−ia/2) T(z).
It has negative imaginary part at
zero. To make this positive at one
it suffices that

    Im T(1) > J tan(π/J).                                   (6)

Indeed Re T≤J, and the right side
of (6) is below 3.15 for J≥400 by
sin x≤x, cos x≥1−x²/2 and π<22/7.
At some intermediate z the reports
then agree exactly.

### One flat dip

Suppose K≥π, so 0≤B≤2/J.
On the arc [0,ℓ] with ℓ=2/J set
v=0. On the complementary interval
of length L=1−ℓ set

    v(s)=√(2/L) sin(π(s−ℓ)/L).

Use the positive length function

    h=4B+√(ε²+v²),        H=‖h‖₂,        r=h/H               (7)

with ε>0. It is C¹ since v² and
its derivative vanish at both joins.
Since ‖v‖₂=1 and ∫v=2√(2L)/π>1/2,

    H²≥1+4B+16B²≥(1+2B)².

The derivative of h has absolute
value at most |v′| off the joins.
Thus ‖r′‖₂≤π/(LH)≤K, using
1+2B≥1/(1−B) for B≤1/2.

For B>0 take ε=B. At all three
sites 0,1/J,2/J the length is
at most 5B. Set

    (β₀,β₁,β₂) = (π/2,π,3π/2)

and all others zero. On four edges,
including the wrap, the contributions
to T(1) are all i. The remaining
ones are 1. This gives Im T(1)=4,
strictly enough for (6). The sample
error costs at most 10B≤400F, since
JB≤2. At B=0 take any 0<ε≤ν/2.
The three lengths are at most ε,
so **any positive ν suffices** to
defeat the normalized measurement,
even at K=K_c.

### Many smaller rotations

For 0≤K<π put g=1−K/π. Now
0<g≤B, JB≥2 and F=(B²/J)^(1/3).
Use r=1 for K≤π/2. For K>π/2
use (7) with ℓ=0 and replace 4B
by 4g, taking ε=B. The same bound
gives H≥1+2g≥1/(1−g), enough for
the length budget.

Put m=max(8,⌊BJ/6⌋) so m≥BJ/12
and 3m≤J. On the first 3m sites
we have r(s_j)≤70B. In the constant
case 1≤2B. Otherwise √2 sin(πs)≤5s
gives

    r(s_j)≤5B+15m/J≤5B+120/J+5B/2≤67.5B.

Let u=(8/m)^(1/3)≤1. Set β_j
on the first 3m sites by repeating

    0, u, −u

m times, with zero elsewhere.
Each group gives edge rotations
u,−2u,u, also for the last group.
Using sin u≥5u/6 and 1−cos u≥11u²/24,

    Im T(1)=2m sin u (1−cos u)
           ≥2m(5/6)(11/24)u³>3.15.

The sample errors are at most
70Bu≤70B[96/(BJ)]^(1/3)<400F.
This completes (2).

## Taking the raw mean

Remove the carrier exp(ian j)
from each sample. Call the exact
result U_j and the error D_j,
with |D_j|≤ν. The sum JR rotated
by −an now uses the samples U_j+D_j.
The part linear in the errors is

    P=Σ[conjugate(D_j) U_{j+1}
        + conjugate(U_{j−1}) D_j].

We have

    |Im P| ≤ ν Σ |U_{j+1}−U_{j−1}| ≤ 2ν(K+2πδ),
    |P| ≤ 2Jν(1+K).

Indeed the imaginary part of each
bracket equals that of conjugate(D_j)
times the two-step difference,
taking the imaginary part after
multiplication. The total variation
of the curve with samples U_j is
bounded by ∫|r′|+2πδ∫r≤K+2πδ.
The length r is at most 1+K by
integrating |r′| from a minimum.

Let L₀ be the lower bound L of
[433, (9)](../433-amplitudes/PLAN.md#from-power-to-an-angle-error)
for the exact samples. This bounds
both signed distances of the sum
to the edges of its intended sector
of angular radius π/J. Each distance
loses at most |Im P|+|P| sin(π/J)
from the linear part, and at most
Jν² from the sum of error products.
Therefore both stay positive if

    L₀ > 2ν(K+2πδ) + 2πν(1+K) + Jν².                         (8)

Use the nearest steady direction.
For fixed K,δ and ν=C/√J the left
side tends to π−2πδD(K) and the
right side to C².

### Making the quadratic term count

For the other strict inequality
of (3), choose one fixed r,f with

    π−2π∫r² f′ < C²

as in [433](../433-amplitudes/PLAN.md#two-waves-with-a-common-report).
Use f=0 if K=0 or δ=0. Take
φ=0 and f,−f for counts three
and four, respectively. Give the
smaller count errors

    D_j=ν i^j

in its carrier coordinates and
the larger count their conjugates
in its own. These correspond to
ordinary complex errors of magnitude
ν on the original samples.
After removing each steady direction
the sums are conjugates, and remain
so when both use midpoint coordinates.

Since J is divisible by four,
the sum of the smaller count's
error products equals iJν² in its
steady coordinates, including the
last step. In midpoint coordinates
this adds C² cos(π/J) to its
imaginary part. The linear terms
contribute a quantity tending to
zero by (8)'s estimates. The
exact-sample contribution tends to
2π∫r² f′−π by 433. Thus this
imaginary part is positive for all
sufficiently large J. Scale both
f and the errors continuously toward
zero. There the imaginary part is
negative and the same crossing as
in (6) gives equality of reports.
The minimum of this fixed positive
r exceeds ν eventually, so the
perturbed samples remain nonzero.

## Two comparisons at 400 sites

* At K=K_c=200π/199 and δ=1/4,
  use D(K)≤1 in (8). Then L₀>1.49.
  At ν=.02 the right side is below
  .88. The raw mean still works
  while normalization permits a
  collision for any positive ν.
* With exact sites at δ=1 take the
  profile of [433's worked example](../433-amplitudes/).
  It fits the very same K budget.
  The raw mean then allows a collision
  even with ν=0. Normalization with
  exact samples gives certainty.

Both instruments use J complex
products, J conjugations and one
average. Normalization adds J length
checks and at most J divisions.
The estimate in (8) permits **any**
configuration of complex input errors
within the stated disks. It and (2)
assume the subsequent operations
are exact, even for tiny samples.

## Finite checks before scoring

Use standard Python, one CPU, no
input files or pilots. In both
tables use J=400,1024,4096,16384,65536
in increasing order. Within each J
use the order below. For quantities
with suffix 12 give integer multiples
of 10⁻¹², rounded to nearest with
ties upward. Require enclosures
strictly inside the rounding bins.

### sites.csv

Use K=K_c, the flat dip of (7) with
ℓ=2/J, B=0, ε=2⁻¹²⁰. Check that
H²=1+ε² and that the common length
of sites 0,1,2 lies strictly between
(1−ε²)ε and ε. These checks can
use exact squares. The rest of the
sites are exact. Use counts three
and four with φ=0, f=0. Take the
following nine tests in order.

* `clean` leaves all sites intact.
* `erase2`, `erase3` erase the first
  two or first three sites respectively.
  Set each erased v_j to zero and use
  the same fallback w_j=1 for both
  counts.
* `apart` rotates sites 0 and 2,
  `pair` sites 0 and 1. Use respective
  angles 2π/3 and 4π/3 on count three.
  Use their negatives on four.
* `half`, `thirds`, `quarters`, `full`
  use the three rotations of the
  flat-dip proof, multiplied by
  z=1/2,2/3,3/4,1 respectively.
  Again take the opposite rotations
  for four.

Give 45 rows with columns

    J test zeros rx3_12 iy3_12 rx4_12 iy4_12

Use zeros for the number of erased
sites. For each count report the
real and imaginary parts of the
normalized sum JR rotated by −3.5a.
Use the same perturbed site for
both its edges. Check that the only
zero samples are the specified ones,
and that the absolute errors are
below 2ε, using the triangle bound
for rotations. Check positive real
parts, conjugacy for all non-erasure
cases and opposite nonzero imaginary
signs within every row. Require
`clean` negative on three and
`full` positive, giving the exact
crossing between them. Check also
the cancellation on `apart` and
3√3/2 on `pair` in the imaginary
part **before** the extra rotation
by −a/2, using the smaller count's
steady coordinates.

We predict that only `quarters`
and `full` have positive imaginary
part on three. This would put a
crossing between 2/3 and 3/4 of
the proposed rotation, with all
samples still nonzero. Erasing
three and setting every missing
direction to one would stay on
the correct side for these phases.

### rates.csv

Use ten values of κ=K/π. Index
them by k=0,…,9 in this order,

    0,   1/2,   3/4,   1−2/J,   1−1/J²,   1,
    (J−1)/(J−2),   J/(J−2)−1/J²,   J/(J−2),   1+4/J.

Give 50 rows with columns

    J k kn kd bn bd safe15 cost15 m margin12 raw12 quad12

Use reduced fractions kn/kd for κ
and bn/bd for B, with positive
denominator. Use units of 10⁻¹⁵
for the guaranteed radius F/1000
rounded **down** and the following
witness cost rounded **up**.

* At κ<1 give m from the many-site
  proof. Use cost Q u, where Q=1
  for κ≤1/2 and otherwise

      Q=[4g+B+5(3m−1)/J]/(1+2g).

  This bounds the largest length
  on the first 3m sites by (7)'s
  variant, H≥1+2g and √2 sin(πs)≤5s.
* At κ≥1 give m=0. Use cost
  10B/(1+2B) for B>0, including
  H's lower bound. At B=0 give
  cost zero as the **infimum**,
  using ε=2⁻¹²⁰ when testing the
  angles. Exact inputs remain safe.

Check m≥8 and 3m≤J in the first
branch, Q≤70B, and all unrounded
costs at most 400F. Check the
strict order of the κ list, both
expressions for F equal at k=6,
and B zero precisely at k≥8.
Use exact cubes and compare with
the adjoining ticks for both
directed roundings.

* In margin give Im[exp(−ia/2) T(1)]
  from the applicable normalized
  construction. Check (6) too.
* In raw use δ=1/4, ν=.4/√J.
  Give the difference of the two
  sides of (8), replacing D(K)
  by its upper bound one.
* In quad give the midpoint imaginary
  part on three for r=1, f=0 and
  the rotating error D_j=ν i^j
  with ν=2/√J. The linear sums
  vanish by the complete cycles.
  Check equal real parts and opposite
  imaginary parts on the mirrored
  pair three and four. The signed
  part on three is negative with
  zero errors. Thus positive quad
  certifies a crossing. This test
  fits every K.

Require all three margins strictly
positive. Check the 400-site bounds
1.49 and .88 at k=8. The raw tests
use actual complex errors in the
quadratic construction and a uniform
bound over arbitrary complex sample
errors in the sufficient test.

We predict the following for the
**unrounded** bounds. Compare by
cubing positive quantities.

* The largest ratio cost/F among
  k=0,…,7 occurs uniquely at k=4
  and lies strictly between 70 and
  75 on every grid.
* At k=3 we predict cost/F below
  50 at 400 sites and above 50 on
  every larger grid in the menu.
* At k=5 and k=6 the cost/F ratios
  both increase strictly with each
  grid size, while at k=7 the safe
  radius decreases faster than
  1/J. For the last prediction
  compare J times that radius at
  successive grids.

These are predictions about the
particular sufficient estimates
and attacks used here. They give
no optimality claim for the constants.

### Two calculation routes

Use exact rational tests for powers,
cost ratios and directed roundings.
Use outward integer or rational
enclosures with at least 224
fractional bits for angles. For
π take [428's two arctangent
routes](../428-neighbors/PLAN.md#two-calculation-routes)
with 128 terms and the first omitted
term. Enclose the cube root u
between adjacent binary ticks by
cubing, allowing exact endpoints.
Include the uncertainty of every
argument, for example using the
unit derivative bounds of sine
and cosine.

The driver should use bisection
for cube roots. For angles of
magnitude at most eight use Taylor
through degree 160 with remainder
at most 8¹⁶¹/161!. Form the site
directions at j=−1,0,1,2,3 in
the original coordinates, changing
them as prescribed. Positive lengths
cancel on normalization. Compute
the four incident products with
conjugation and add J−4 unmodified
steady terms. Rotate to midpoint
coordinates afterward.

On rates form the real and imaginary
parts of T(1) by the four i terms
and the J−4 ones, or by

    Re T=J−3m+m(2 cos u+cos 2u),
    Im T=2m sin u (1−cos u).

Use (8) as displayed with 433's
L. For quad rotate the two steady
sums J±4i by the respective shifts.

The checker should use integer
Newton iteration with exact final
cube comparisons. Reduce angles
by halving to magnitude at most
one, bound the sine and cosine
there by the 40- and 41-term
alternating sums, then double
back by the addition formulas.
For sites work with the actual
changes of angle from the steady
wave. An erased site j has change
−anj. Sum sines and cosines of
the consecutive differences of
changes shifted by (n−3.5)a.
For rates use the same method on
the full list of site rotations,
grouping equal angle differences
if desired. Compute raw by splitting
the no-error bound into π/2, the
loss 3πK/J and the cubic loss
(3π/2)³(1+2K/J)/(6J²), then
subtracting the error costs. For
quad multiply each of the four
successive complex pairs in a
cycle with the errors included
and repeat J/4 times.

Check all fields, headers, row order,
controls and forecasts by default.
Give extra reporting under `--details`
in the checker. Keep all misses.
If a control fails, rounding cannot
be resolved or the calculations
disagree, leave dependent conclusions
unresolved. Aim for seconds to a
minute per calculation.
