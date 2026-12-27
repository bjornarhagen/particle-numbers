# 423 · Read parity without a starting arrow

Take a ring of arrows. Each arrow
points in the same direction as the
one directly opposite it if the wave
makes an even number of turns at a
steady rate. For an odd count the two
arrows point in opposite directions.

How far can the rate vary before that
comparison fails? Can a second diameter
help? Do we lose anything by adding
the readings into one signal?

We predict a sharp distinction at
**one turn per lap of speed error**.
At that tolerance even keeping every
real comparison separately can fail
at any finite set of diameters. The
continuous average still works. And
just three diameters suffice if we
keep the entire relative directions.

## Instrument

Use a frozen wave as in [415](../415-lifts/),
writing each unit arrow as a complex
number with e(t)=exp(2πit),

    u(x)=e(nx+φ+f(x)),     |f′|≤δ,      n+f′>0.

The count n can be any positive
integer. The starting phase φ is
unknown. The real function f is C¹
and periodic of period one. Allow
any δ≥0, in turns per lap. The task
is to give the parity of n with
certainty on every allowed input.
We can use counts above δ of either
parity for counterexamples. The
positions are exact and chosen in
advance. We have no external reference
wave and no absolute arrow readings.

Write x in ordinary laps. Index a
diameter by y=2x, one circumference
of diameter choices for half a lap.
Use 0≤y<1 with this orientation and
measure the relative direction

    Z(y) = u((y+1)/2) conj(u(y/2))
         = (−1)^n e(g(y)),
    g(y) = f((y+1)/2)−f(y/2).                                 (1)

Then g(y+1)=−g(y) and |g′|≤δ.
Reversing a pair conjugates Z. The
real comparison Re Z is the dot
product of the two arrows. Its period
in y is one. Conversely **any** real
C¹ function g with this sign reversal
and derivative bound is available.
Take f(x)=−g(2x)/2 and any n>δ.

Use M distinct diameters, so 2M
positions on the wave. Compare these
three choices.

1. Keep only one real number

       R=Σ_j w_j Re Z(y_j).

   Weights are positive and sum to
   one. Dropping zero weights gives
   a smaller design. Also consider
   the continuous average on 0≤y<1.
2. Keep every Re Z(y_j) separately.
3. Keep every Z(y_j) separately,
   allowing any error of at most η
   **turns of relative angle** in
   each report, independently bounded
   and possibly adversarial. The
   reports remain directions. Permit
   arbitrary processing of them.

There is no photon or noise law here.
We ask which inputs can give identical
reports and what precision suffices.

## One real reading

Write m for the worst signed margin,
the infimum of (−1)^n R. The natural
decision is even for R>0 and odd
for R<0. The available real readings
for opposite labels are reflections
of each other, by (1). For each g
we can scale it continuously to zero
and reach signed reading one. If m<0,
zero therefore occurs for **both**
labels, defeating any decision rule.
At m=0 we will distinguish a limit
from a possible tie.

### The exact worst wave for a fixed design

For 0≤δ≤1 put

    d(t) = distance from t to the nearest integer,
    K(t) = cos(2πδ d(t)),
    H(a) = Σ_j w_j K(y_j−a).

Then

    m = min_a H(a).                                            (2)

Indeed g has a zero a by its sign
reversal. All its integer translates
are zeros. Thus |g(y)|≤δ d(y−a)≤1/2.
Cosine decreases on the corresponding
half turn, giving the lower bound.

For the reverse take the continuous
triangle g(y)=δ(y−a) for |y−a|≤1/2,
then extend by sign reversal. The
Lipschitz constant is δ. To get C¹,
average g over shifts from −b to b,
for arbitrarily small b>0. Its
derivative then equals

    [g(y+b)−g(y−b)]/(2b).

It preserves the derivative bound
and sign reversal. The averages
converge uniformly and agree exactly
with the triangle more than b from
its corners at a+1/2 modulo one.
In particular H(a) is attainable if
no sample is at a corner. If a sample
is there and δ>0, equality with the
pointwise bound at it requires |g|=δ/2.
This would force opposite slopes of
magnitude δ all the way to the two
adjacent zeros. It is impossible in C¹.

The same reasoning gives for continuous
averaging the worst signed reading

    ∫₀¹ K(t) dt = sin(πδ)/(πδ),                                (3)

taking this as one at zero. For δ>0
this infimum is never achieved. Equality
would require pointwise equality even
at the corner by continuity. Thus at
δ=1 the continuous reading always has
the correct strict sign, with no
positive uniform margin. For δ>1 use
a triangle of slope strictly between
one and min(δ,2). Its signed average
is negative by direct integration.
Smoothing and scaling give a collision.

### Which diameters and weights?

For M=1 the margin in (2) is cos(πδ).
One diameter succeeds through δ=1/2,
with the zero margin there unattained.
Above 1/2 a collision follows by
using a slightly larger slope.

For M≥2 and 0<δ<1 we predict the
largest possible m is

    m_M = sin(πδ) cot(πδ/M)/M.                                 (4)

Only equal spacing with equal weights
achieves it, up to rotation. Thus two
diameters already succeed over the
full open range δ<1. For example
m₂=cos²(πδ/2), from a pair of
perpendicular diameters. At δ=0
every design has margin one.

To prove (4), write ω=2πδ. The
possible corners of H occur at
a=y_j+1/2 modulo one. On the open
gaps between them

    H″=−ω² H.

At a corner the upward jump in the
first derivative is 2ω w_j sin(πδ).
Consider any design with m>0. It
suffices to consider these, since we
will attain the positive bound (4).
On a closed gap of length l the
sinusoid stays positive, forcing
ωl<π. Its minimum occurs at one of
the endpoints by strict concavity.
For endpoints A,B of the gap, with
H extended periodically, the integral
is

    [H(A)+H(B)] tan(ωl/2)/ω.

This follows by expanding around the
midpoint. Only the cosine term enters
the integral and the endpoint sum.

Summing over the gaps and using
strict convexity of tangent gives

    sin(πδ)/(πδ) = ∫₀¹ H(a) da
                 ≥ (2m/ω) Σ tan(ωl/2)
                 ≥ (2mM/ω) tan(ω/(2M)).

Hence (4) is an upper bound. Equality
requires equal gaps and H=m at all
corners. Each gap then has the same
sinusoid relative to its midpoint,
so all derivative jumps and therefore
all weights coincide.

Conversely for equal gaps and weights
the endpoint values coincide by
translation, and the gap length 1/M
satisfies ω/M<π. The integral identity
therefore gives (4) as their common
value. It is positive and the midpoint
form makes these endpoints the minima.
The design achieves (4) as an
infimum, with no C¹ wave at that
infimum since every minimum of H
puts a corner on a site.

Consequently even with an adversarial
additive error of magnitude at most
m_M in the final real number, the
regular design still succeeds. Every
larger allowance permits a common zero
report. For one diameter below δ=1/2
the same holds using its own margin
when δ>0. At δ=0 a unit error already
permits zero.

## Even all the real readings can fail

At δ=1 take two triangles as in (2),
with zeros shifted by half a diameter
unit from one another. Use one for
an even wave, the other for an odd
one. Since

    d(t)+d(t−1/2)=1/2,

their cosines are negatives of each
other. Thus after the parity sign
in (1), every **real** reading agrees.
Choose the shifts so neither triangle
has any corner on the finite set of
sites. Smooth each with b smaller
than the minimum corner distance.
All sampled values still agree. This
gives two actual C¹ waves of opposite
parity with identical real data, for
any M and also for every δ>1. Counts
two and three suffice with these unit
slopes. Keeping all the real readings
cannot extend the upper tolerance
of the best two-diameter design.

For a weighted sum, at δ=1 we can
describe the worst case exactly.
Equation (2) becomes the real part
of a rotating complex number, so

    m=−|Σ_j w_j e(y_j)|.                                       (5)

Even when this vanishes, zero can be
attained by putting the corners off
the sites. When m<0, smoothing any
triangle giving a negative value
with a sufficiently small b preserves
that sign. Both cases allow zero by
the argument after (1).

## Keeping the relative directions

Measure distance between two lists
of complex reports by their largest
angular difference in turns, always
taking the shorter way around. Write
G for the largest gap between diameter
sites on the y circle. In ordinary laps
the largest gap among all endpoints
is G/2. The infimum of the distance
between an even and an odd list is

    Δ=max(1/2−δG,0).                                          (6)

For M≥2 this value is **attained**.
Thus the exact condition for certainty
with errors is

    2η < 1/2−δG.                                               (7)

Indeed when the lists are within 2η,
choose at each site the midpoint of
a shorter arc. These are common reports.
Otherwise at most one parity can fit
the observed directions. A rule using
the distances to the two sets of
possible lists suffices whenever
2η<Δ, since the sets are separated
even after taking closures. Equal
spacing gives the smallest G, namely
1/M, uniquely up to rotation. At
δ=1, M=3 equal diameters therefore
allow any η<1/12, while two cannot
give certainty even with no error.

There is a simple decoder under (7).
List the reports in order around the
diameter circle. Append the conjugate
of the first report, reusing that
measurement since the pair has now
reversed. Write the first angle in
turns, adding any integer. Take the
shorter step from each report to the
next, keeping track of the total.
**Add the first and last angles** on
this running scale. The result is an
integer, with the required parity.

Indeed the true running angle is
n/2+g(y). Between neighboring sites
the change including errors has
magnitude at most δG+2η<1/2. This
also holds on the closing step since
the error of the extra report is the
negative of the first error. Thus the
shorter steps recover the correct
differences even across whole turns.
The initial choice adds the same
integer at both ends. In the sum,
the g values and errors cancel, so
we get n plus twice that integer.

### Separation

For the two waves write h=g_even−g_odd.
It has sign reversal and |h′|≤2δ.
It vanishes somewhere. Within G/2
diameter units of that zero lies a
site modulo one, with |h|≤δG there
by sign reversal. Its angular gap is
d(1/2−h)≥1/2−|h|. This proves the
lower bound in (6) without unwrapping
any reported angles.

### Attainment

For M≥2 put a=min(δG,1/2).
Start the y coordinate at a left
endpoint of a longest gap. On that
gap let h rise linearly from −a to
+a with slope v=2a/G. On the rest
of [0,1] prescribe h=+a at every
site and at 1. Give it derivative v
at G, derivative −v at 1 and zero
at the other sites there.

On each of the remaining gaps of
length l interpolate with the cubic

    a + l [v_L t(1−t)² − v_R t²(1−t)],

where t runs from 0 to 1 across the
gap and v_L,v_R are the prescribed
endpoint derivatives. The derivative
with respect to y is

    v_L(1−4t+3t²) + v_R(−2t+3t²).

Each coefficient has magnitude at
most one. When both derivatives are
nonzero they are v and −v, giving
v(1−2t). Thus |h′|≤v≤2δ, and
extension by sign reversal is C¹.

Use g_even=h/2, g_odd=−h/2 in (1).
At each site h is a or −a, even on
returning to the original orientation.
The angular gap is exactly 1/2−a
everywhere on the list, as required.

### One diameter

For M=1 we have G=1. For 0<δ≤1/2
the value in (6) can be approached
by smoothing a triangle for h of
slope 2δ with peak δ at the site.
Equality would require |h|=δ there,
impossible in C¹ by the same corner
argument. Thus 2η=Δ still permits
certainty. At that boundary compare
the reported angle to zero and half
a turn. The true angle lies strictly
within δ/2 of its parity center and
the report strictly within 1/4, so
choose the nearer center. For 2η>Δ
the approximate examples suffice
to give common reports. At δ=0 the
separation is attained. For δ>1/2
smooth a triangle of slope between
one and 2δ with peak exceeding 1/2,
then scale the peak to 1/2. The
opposite parities agree exactly.
Thus (6) holds in all cases and (7)
applies for one diameter except for
the stated equality exception.

## Finite tests before scoring

Use standard Python on one CPU, no
pilots or input files. The tests
concern the stated instruments. They
do not cover arbitrary operations on
the original arrows.

### Regular diameters

Use sites j/M for j=0,…,M−1 in
diameter units. Take M in order

    1, 2, 3, 4, 8, 10, 21, 100

and for each M take δ in order

    0, 1/4, 1/2, 2/3, 3/4, 9/10, 99/100, 1.

Save 64 rows in `margins.csv`.
Record M, δ, regular worst real margin,
continuous margin and complex separation
Δ. Then use flags for certain parity
from the exact regular real sum and
from the complex reports at η equal
to 0, 1/48 and 1/12 respectively.
Use 1 for certainty, 0 for impossible.
Include all equality cases.
Round each real margin to the nearest
10⁻¹² and give the integer in these
units. Require strict separation from
rounding ties. Other fields in both
tables use integers or reduced fractions
with denominator one omitted.

Use (2)–(5) for the real margins.
In particular at δ=1 we have m=0
with a collision for M≥2, while the
continuous measurement still succeeds.
Use (6)–(7) with the exception for
one diameter. Check the following
forecasts on the stored numbers.

* At δ=2/3 the two-diameter margin
  is exactly 1/4. For each 0<δ<1
  in the menu the margins increase
  strictly with M and stay strictly
  below the continuous one.
* At δ=.99 the two-diameter margin
  is under 3% of the continuous one.
  The first menu sizes to recover
  over 95% and 99% are 10 and 21.
* At δ=1 and η=0 or 1/48 the first
  size giving certain parity from
  the complex data is three. At
  η=1/12 it is four.

The driver uses (3) and (4) with
the special cases above. The checker
averages K(j/M−1/2) directly and
integrates the two halves for (3).
For π/4 use 4 atan(1/5)−atan(1/239)
and atan(1/2)+atan(1/3) respectively,
as in [411](../411-filter/PLAN.md#independent-calculations).
Use 96 terms and the next term to
bound the alternating sums. May
round π outward to spacing 2⁻¹²⁰.

Reduce sine and cosine arguments by
symmetry to the first quadrant. Use
exact values on the axes. In the
driver use Taylor through degree 36
at the midpoint with error bounded
by half the argument interval width
plus |x|³⁷/37! at that midpoint x.
In the checker use monotonicity and
the first 18 and 19 sine terms at
the respective endpoints, with cosine
from a quarter shift. May round
trigonometric values outward to
spacing 10⁻²⁴.

### Unequal gaps and weights

Place eight units of weight at the
eight diameter positions j/8 for
j=0,…,7. Use **all** nonnegative
integer vectors v of sum eight, with
w_j=v_j/8. Count rotations and
reflections separately when they
give different vectors. M is the
number of positive entries. Expect

    binom(8,M) binom(7,M−1)

vectors at M, or 6,435 overall.
This follows by choosing the sites
then putting M−1 breaks among the
seven gaps between units of weight.

At δ=2/3 use the score

    C=min_{j occupied} 16 H(j/8+1/2) = A+B√3,                (8)

with integer A,B. A mass v_i gives
v_i times one of −1,0,1,√3,2 at
circular index distances 0,1,2,3,4.

If G>3/4 the occupied sites span
at most one grid step. Every occupied
corner is negative, so C<0.
At G=3/4 the extremes are two steps
apart. An occupied middle site has
a negative corner value. With just
the extremes occupied, the heavier
one has a negative value unless the
weights agree. In that tie case both
corners are zero. On the short gap
between them H vanishes identically.
Indeed its sinusoid has zeros at
both ends less than π/ω apart. On
the long gap, with t measured from
its midpoint, H=cos(ω/8) cos(ωt)≥0.
So C=m=0 and the real sum fails by
placing a shift inside the short gap.

Now take G<3/4. Each gap has length
less than π/ω.
The sinusoid inside the gap is the
sum of the two endpoint values
with positive coefficients, by
interpolation with sines vanishing
at opposite ends. Thus C>0 gives
exactly the positive-margin designs,
with m=C/16 by strict concavity.
For C<0 the margin may be lower
still. A collision is then certain
to exist.

At C=0 we have m=0, and the real
sum fails exactly when two consecutive
occupied corners have value zero,
including the wraparound gap. The
sine interpolation shows this is
exactly when H also vanishes at a
point off the corners. The smoothing
and equality tests after (2) apply.

At δ=1 call a design balanced when
(5) vanishes. This happens exactly
when opposite weights on the diameter
circle agree. Indeed separating the
sum into real and imaginary parts
gives rational terms from the even
indices and √2 times rational terms
from the odd ones. Both parts of
each must vanish separately, giving
v_j=v_{j+4} for j=0,…,3.

Save eight rows in `designs.csv`,
one for each M in increasing order.
Record the following.

* M, total, numbers with C>0 and
  C=0, number permitting certainty
  with the exact real sum at δ=2/3.
* Number balanced at δ=1, then
  number permitting certainty with
  the exact complex readings at δ=1.
* Maximum C for that M as A,B,
  number attaining the maximum and
  the lexicographically first maximizing
  vector in eight columns v₀,…,v₇.

Predict all M≥2 have positive maximum.
Across the whole menu predict the real
sum succeeds for some design with C=0.
At M=2,4,8 expect exactly 8/M maximizers,
all regular. At M=3 predict exactly
16 maximizers, the rotations and
reflections of

    (2,0,3,0,0,3,0,0).

The driver uses multisets of eight
sites and the distance table after
(8), comparing A+B√3 by signs and
squaring opposite terms. The checker
chooses the occupied sites and the
breaks in the eight units. It uses
z=e(1/12) and z⁴=z²−1 to reduce
each 2 cos term in (8) by adding the
two corresponding powers of z.
Use √3=2z−z³ to recover A,B. Compare
with integer lower and upper bounds
for √3 of width 10⁻¹². Require strict
decisions unless the coefficient
pairs are equal. Check balance by
opposite weights in the driver and
the real and imaginary parts at
e(1/8) in the checker.

### Actual common reports and recovery

For each regular grid, and each
occupied subset of the eight-site
grid in `designs.csv`, check the
following with fractions. In the
latter case use δ=1 and η=0 for the
complex tests. In the former use
all δ,η of the regular table.
Call the grid denominator J, equal
to M for regular grids and eight
for the subsets. Reuse calculations
on identical supports.

1. At δ=1 take the triangles with
   zeros a=1/(4J) and a+1/2, with
   smoothing radius b=1/(8J).
   Check every site is farther than
   b from either corner and the two
   real reports agree there. Use
   the exact equalities of angles
   up to sign modulo one.
2. When certainty holds, check the
   decoder at both n=2 and n=3 on
   the smoothed first triangle of
   step 1 scaled by δ. Add angular
   errors +η at all sites and then
   alternating +η,−η,… in increasing
   site order. Require exact parity
   in both cases. At a one-diameter
   equality use the nearer center.
3. Otherwise exhibit a common list.
   At M≥2 use the interpolant after
   (7), taking the longest gap with
   smallest starting position in
   case of ties. Check the endpoint
   values and slopes, the derivative
   bound on every piece, sign reversal,
   and separation exactly Δ at every
   sample. At M=1 use a smoothed
   triangle for h with peak at the
   site. Use smoothing radius 1/16
   and slope 2δ for δ≤1/2, slope
   16/15 otherwise. The latter slope
   is allowed for this finite menu.
   The peak after averaging is 15/32
   times the slope. Use h/2 and −h/2
   as above. Check that the midpoint
   directions give matching reports
   within η of each list.

In particular M=1 and δ=1/2 allow
certainty without error. In this
example the separation is 1/32,
small enough for a collision already
at η=1/48.

In step 2 the driver tracks shortest
increments. The checker chooses
integer shifts of each report to
place it strictly within half a
turn of the running value. In step 3
the driver expands the cubic and
tests extrema of its derivative.
The checker uses the Hermite endpoint
data and the derivative bounds above,
including the case of a single
interpolated interval. Require the
stated controls and compare every
header, field, row order and count.
Keep any missed prediction including
ties on strict tests. Mark claims
affected by failed controls, undecided
bounds or disagreements unresolved.
Use all checks by default with
`--details` for extra reporting.
