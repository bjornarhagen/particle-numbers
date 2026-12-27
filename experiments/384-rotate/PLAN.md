# 384 · How accurately must a rotation be centered?

[361](../361-disks/) uses the brightness of
a steady cloud to count turns up to sign.
[375](../375-sharp/) gives an exponential
photon cost in a worst case of known extent.
Here change the instrument. Compare the field
coherently with a rotated copy, keeping only
one binary answer. We ask for **signed**
turns, allow an unknown error in the axis
position, and impose no bound on extent.

Rotation interferometers already sort angular
modes. [Leach, Padgett, Barnett, Franke-Arnold
and Courtial (2002)](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.88.257901)
demonstrated a [two-stage device](https://www.dmphotonics.com/GreyhawkOptics/DovePrism/PRL_88_257901_Courtial.pdf#page=2)
for four states. We use a related binary
measurement model. We count independent
answers. We make no claim that a spatial
cloud in our equation is an optical beam
or that a coherent comparison costs as
little to implement as a position reading.

## Model and forecasts

Keep the [steady family of 361](../361-disks/PLAN.md#prediction-and-assumptions)
with known bound |F|≤K in ΔV+FV=0. The
background can be prescribed. We have

    V(x,z)=A(r,z) exp(i mφ+iα),

with horizontal position x, radius r and
azimuth φ from the true vertical axis.
This follows from [357](../357-bright/PLAN.md#why-the-extra-phase-must-vanish).
Take any integer −M≤m≤M for given integer
M≥1. Allow either sign and zero. The norm
and inner product use all three coordinates,
conjugating the first entry.

Choose horizontal origin at the true axis
for analysis. The device rotates about a fixed
parallel axis through b with |b|≤D/√K.
The observer knows D≥0, without knowing b.
Let R_θ rotate horizontal positions by θ.
The second input is

    W(x,z)=V(b+R_θ(x−b),z).

This convention fixes the sign of θ. Choose
θ and a reference phase β in radians. A
single reading reports X=+1 or −1, with

    Pr(X=±1)=‖V±exp(−iβ)W‖²/(4‖V‖²).

Each reading uses the same wave and fresh
randomness. Settings may use previous answers
and independent randomness. No other data
are available. We assume exact angles, exact
phase and equal gain in the two paths.

Let T(M,D,ε) be the least hard cap on readings
giving error probability at most ε for **every**
allowed wave and offset. Use 0<ε≤1/4. With
natural logarithms unless marked, predict
for D≥1 that

    T(M,D,ε) is of order log(2M) + D² log(1/ε).             (1)

The two constants will be absolute. In
particular a factor log M need not multiply
the large alignment cost. Feedback cannot
improve this order. We will also give exact
zero-error cost when centered and bounds for
small D. We leave the uniform order open
when D shrinks, M grows and ε is much
smaller than D².

## The correlation of a shifted copy

Use lengths in units of 1/√K, so |F|≤1 and
the displacement of the axis is d≤D. Put

    C(|a|)=⟨V,V(·+a,·)⟩/‖V‖²

for a horizontal displacement a. Rotating a
does not change the inner product since
both fields pick up the same phase. Reversing
a conjugates the result. Thus C is real and
|C|≤1. Factoring R_θ out of the argument of
W leaves displacement a=R_(−θ)b−b and gives

    s=|a|=2d |sin(θ/2)|,
    E X=C(s) cos(mθ−β).                                    (2)

Here b also uses scaled units. Integration
by parts gives ‖∇V‖²=∫F|V|²≤‖V‖². One can
first insert a smooth cutoff equal to one
inside radius R and zero past 2R, with
derivative bounded by a constant over R.
The cross term tends to zero by finite
mass and gradient energy. The squared norms
of the two horizontal derivatives agree by
rotation symmetry. Integrating a directional
derivative along a and using Cauchy–Schwarz
therefore gives

    2(1−C(s))‖V‖² = ‖V(·+a,·)−V‖² ≤ s²‖V‖²/2.

Thus **C(s)≥1−s²/4** without any radial
profile information.

## A finite menu, chosen without feedback

Put L=max(1,D). For each reading choose θ
uniformly on [0,1/L]. We also give a version
with a finite menu. Choose β independently
with equal probabilities on 0 and π/2.
Return the integer l in range maximizing

    Σ X cos(lθ−β)

over the readings. Use the least integer on
ties. For a competitor at distance k=|l−m|,
let Z be the true score minus its score on
one reading. We have |Z|≤2. Averaging the
two phases and using C≥3/4 gives

    E Z ≥ 3λ/8,       E Z²=λ,       λ=E[1−cos(kθ)].

Indeed the two phases give the real and
imaginary parts of the corresponding unit
vectors. For |t|≤1 the series gives
exp(t)≤1+t+3t²/4 since exp(1)<11/4.
Therefore

    E exp(−Z/4) ≤ 1−3λ/64 ≤ exp(−3λ/64).

By independence and Markov's inequality
the chance the competitor equals or beats
the true score in n readings is at most
exp(−3nλ/64).

For x=k/L, the continuous choice gives
λ=1−sin(x)/x≥(19/120)min(1,x²).
For x≤1 use the sine series through x⁵.
For 1≤x≤2 the ratio decreases since
sin x−x cos x is the integral of t sin t
from zero to x. For x≥2 use 1/x≤1/2.

For the finite menu divide [0,1/L] into
R equal intervals and use only the midpoints,
where R is the least power of two ≥8M.
The error in λ is at most x²/(24R²), by
integrating the second derivative remainder
from each midpoint. Since x≤2M this costs
at most min(1,x²)/384. Hence for the menu
λ≥(3/20)min(1,x²).

In both versions the exponent is at least

    n min(1,k²/L²) / c,

where c=135 for continuous settings and
c=144 for the finite menu. There are at
most two competitors per distance. For k≤L
use k²≥k and sum the geometric series. For
the others count at most 2M. Thus the whole
error probability is at most

    2/[exp(n/(cL²))−1] + 2M exp(−n/c).

Taking

    n=ceil(c max{ L² log(1+4/ε), log(4M/ε) })             (3)

suffices. This proves the upper order in
(1). It counts readings. Direct evaluation
of all scores takes order M n terms. A menu
choice uses log₂ R independent random bits
for the midpoint and one more for the phase.
We do not price phase accuracy or storage.

## A family that forces a cost

At fixed random seed a binary procedure
of depth n has at most 2^n leaves. Put a
uniform prior on 2M+1 waves, one per label.
For each leaf only one label can be returned.
Its probability under that label is at most
one. Summing and averaging over the seed
gives the necessary condition

    2^n ≥ (1−ε)(2M+1).                                    (4)

Here are admissible waves for all the labels.
In scaled coordinates x=(x₁,x₂), with r=|x|,
take l=|m|, a=2l+3, σ the sign of m
(use +1 at zero) and

    V=(x₁+iσx₂)^l (a²+r²)^(−a/2) (a²+z²)^−1.

These are smooth, bounded and positive in
amplitude off the axis. For fixed l the
horizontal factor is O(r^(−l−3)) at infinity
and its derivatives decay at least as fast.
The vertical factor and its derivative are
square integrable. Thus both required norms
are finite. Differentiation gives

    ΔV/V = a[3r²−(a−1)a²]/(a²+r²)²
           + (6z²−2a²)/(a²+z²)².

Use the continuous extension on the axis.
In absolute value the two terms are at most
(a−1)/a and 2/a². Indeed for u≥0,
|3u−(a−1)|≤(a−1)(1+u)² since a≥3, and
|6u−2|≤2(1+u)². Their sum is below one.
Returning to physical lengths multiplies
the coefficient F=−ΔV/V by K. Choose ω=1
and g>K+16 sup |V|². Then the prescribed
background 1−(F+16|V|²)/g is bounded,
continuous and positive as required. For
any finite list take one g large enough
for all of them. No coupled background
equation is assumed.

### Exact translation correlation for opposite turns

Keep the two waves m=±1 and d=D. The
vertical factor cancels. Both correlations
are identical, since conjugation preserves
their real values. In the plane use

    P_a(x)=a/[2π(a²+|x|²)^(3/2)].

We give the convolution argument explicitly.
The integral is one by polar integration.
The function is harmonic in (x,a) for a>0,
by two derivatives. For fixed b>0 both P_(a+b)
and the convolution P_a*P_b are harmonic
there. Derivatives can pass through the
convolution by bounds on derivatives of P_a
for a away from zero. Both have boundary
values P_b. Indeed P_a(x)=a⁻² P₁(x/a), so
its mass outside any fixed disk tends to
zero as a decreases to zero. Use uniform
continuity of P_b.

Both functions vanish uniformly at infinity.
For large a use sup P_a=1/(2πa²). For
large |x| one of |y| and |x−y| in the
convolution is at least |x|/2. Bound its
kernel by a constant over |x|² uniformly
in the parameter and integrate the other.
Apply the maximum principle on half balls
to both signs of their difference and send
the radius to infinity. On a bounded half
ball the principle follows by adding a
small positive multiple of |x|²+a², which
excludes an interior maximum by the sign
of the Laplacian, then sending that multiple
to zero. Thus P_a*P_b=P_(a+b).

The two horizontal fields are proportional
to (∂₁±i∂₂)P₅. The real part of their
translation correlation before normalizing,
apart from the constant, is the sum of the
two derivative correlations. By evenness
of P₅ and integration by parts this is
−Δ_x(P₅*P₅)=−Δ_x P₁₀. The boundary terms
vanish by decay. Differentiating and dividing
by the value at zero gives

    C(s)=(1−3x/2)/(1+x)^(7/2),        x=s²/100.             (5)

### A bound even if the next setting uses the answers

For two distributions on a finite set use
affinity ρ=Σ√(p_i q_i). Their total variation
distance is at most √(1−ρ²), by factoring
p_i−q_i into the sum and difference of square
roots and applying Cauchy–Schwarz. Equal-prior
error is at least half of one minus this
distance, by choosing the more likely label
on each outcome.

For one reading on the sign pair the two
means u,v are projections on (cos β,sin β,0)
of the unit vectors

    (C cos θ, ±C sin θ, √(1−C²)).

Twice the squared affinity minus one is
uv+√((1−u²)(1−v²)), at least the dot product
of those vectors by Cauchy–Schwarz on their
perpendicular parts. Hence

    ρ² ≥ 1−C(s)² sin²θ ≥ 1−H,
    H=max_θ C(s)² sin²θ.                                   (6)

At β=π/2 the first bound is exact. The
absolute difference of the two probabilities
of a plus sign is |C sin θ sin β|. Thus
the optimal one-reading score for the known
pair is (1+√H)/2, and a maximizing angle
also minimizes the affinity.

At any shared history of a deterministic
procedure, the settings are the same on
the two hypotheses. The sum of square roots
of the two joint probabilities over the next
outcomes is at least the square root of the
product of the two history probabilities
times √(1−H). Pad to n steps. Induction
gives total affinity at least (1−H)^(n/2).
The resulting error bound holds for each
seed, hence after averaging too. We get

    (1−H)^n ≤ 4ε(1−ε).                                     (7)

For the known pair alone it suffices that
(1−H)^n≤4ε². Repeat an optimal setting
independently. The means are opposites, so
a majority decision with fair ties achieves
equal errors. The average error is at most
half the product affinity by bounding each
smaller probability by the geometric mean.

Since (1−3x/2)²≤(1+x)³, (5) gives
C²≤1/(1+x)⁴≤1/(1+4x). Also s²≥D² sin²θ.
Maximizing t/(1+D²t/25) for 0≤t≤1 gives

    H ≤ 25/(25+D²).

For D>0 this excludes perfect recovery at
any finite cost. Equations (6) and (7) imply

    n ≥ log(1/[4ε(1−ε)]) / log(1+25/D²)
      ≥ D² log(1/ε)/125.                                    (8)

Indeed 4ε^(4/5)(1−ε) increases to a value
below one on 0<ε≤1/4, checked at 1/4 by
raising to the fifth power. Use log(1+t)≤t.
Together with (4) this proves the lower
order in (1).

## Which angle most clearly separates the signs?

For D>0 put A=D²/25 and u=sin²(θ/2), so
x=Au. By (5)

    H=max_{0≤x≤A} 4(1−x/A) G(x)/A,
    G(x)=x(1−3x/2)²/(1+x)⁷.

There is a unique maximizing x. To see this,
on 0<x<min(A,2/3) multiply the logarithmic
derivative by x to get

    1−x/(A−x)−6x/(2−3x)−7x/(1+x).                        (9)

It decreases strictly from one to a negative
value and crosses zero before x=1/6 if the
interval reaches that far. Beyond x=2/3,

    G(x)≤(9/4)x³/(1+x)⁷ ≤ (9/4)(3/4)³/(7/4)⁷ < G(1/10).

The middle bound follows by differentiation.
The extra factor 1−x/A favors the smaller
x as well. Thus the first root gives the
global maximum. In particular x<A/2 by (9).

As A increases, this root increases and u
decreases, directly from (9). The maximum H
decreases strictly since the partial derivative
in A of (1−x/A)/A is negative for x<A/2
and the x derivative of the objective vanishes.
Here the maximizing x varies smoothly by
the nonzero derivative in (9). Meanwhile
D²H=100(1−x/A)G(x) increases strictly, by
testing the old maximizing point. At infinity,
x tends to the first root of

    2−21x+12x²=0,      x₀=(21−√345)/24,

by dropping x/(A−x) in (9). Thus D²H tends
to 100G(x₀). At small D, (9) gives
u=1/2+O(A). Since 4u(1−u)=1+O(A²) and
C²=1−10x+O(x²), we have

    1−H=D²/5+O(D⁴).

## The centered sorter and a small offset

To tell three turns from four, even if the
sign is unknown, use θ=π, β=0. Predict
three for a minus sign, four for a plus.
This reads parity. By (2) its error is at
most D²/2, so one reading suffices for
D²≤2ε. For +1 versus −1 the parity
reading is useless on the pair above.
Use θ=β=π/2 to read the sign instead,
with error at most D²/4 for any allowed
wave of either sign and magnitude one.

For the whole range put B=ceil(log₂(2M+1)).
Start with r=0. At step j=0,…,B−1 the
current r is the recovered residue modulo
2^j. Use

    θ=π/2^j,        β=rθ.

If the answer is minus, add 2^j to r.
With the preceding bits correct and D=0,
the answer gives the parity of (m−r)/2^j
exactly, even for negative m. Take the
unique count in range with that residue,
declaring a fixed default if none exists.
At D=0 this achieves zero error in B
readings. The leaf count makes B necessary
for zero error.

For D>0 the chance of a first error at
step j is at most

    p_j=(D²/2) sin²(π/2^(j+1)).

The sum over all steps is below D² since
the sine squares sum to at most 1+π²/12
by using sin t≤t from j=1 on. Hence B
readings still suffice if D²≤ε.

For 0<D≤1/4 we can protect the early bits
more strongly. Repeat step j independently
an odd number r_j of times, taking a majority.
Conditional on a correct prefix, a union
bound over subsets gives error at most

    (4p_j)^(r_j/2) ≤ (5D²/4^j)^(r_j/2),

by π²<10. Take the smallest positive odd
r_j making this last bound at most
ε/2^(j+1). Summing the errors suffices.
The reading count is at most

    3B + 2 log(2/ε) Σ_{j=0}^{B−1} 1/log(4^j/(5D²)).

Indeed rounding up to an odd number costs
less than two, and the extra 2j log 2 in
the numerator contributes at most one.
At fixed M this recovers the order of
(4) and (8) as D decreases. With M growing,
many different bits may need protection.
Equation (3) gives a separate upper bound.

## Checks and challenges before scoring

Use standard Python with integers and
fractions. No pilot, random sample or
input table. All tested scores and costs
come from the formulas above. Require full
agreement on every field and comparison,
including table order and row counts.
Keep every missed forecast. Equality
misses a strict test. Unresolved or
disagreeing results stay open.

### Identities and exact centered tests

Check the radial and vertical Laplacians
by differentiation. For horizontal
V=r^l exp(imφ) f(r²), divide out the
angular power to obtain 4[(l+1)f′+r²f″].
For P_a check harmonicity from the same
formula at l=0 and the two derivatives in a.
Check the normalized negative horizontal
Laplacian at parameter ten in (5).
Verify both coefficient bounds, the square
comparison following (7), the sign and
zero polynomial of (9) with positive
denominators, the large-offset quadratic
and the second-lobe bound. Check the
constants used for (3) and (8). The driver
compares polynomial coefficients. The
checker can use enough exact values to
determine each polynomial. After clearing
denominators and canceling common powers,
use at least nine distinct values for each
variable of degree at most eight. The
continuous correlation identity, error
arguments and claims about every M,D
need proof review.

For M=1,…,128 test the centered sorter at
every signed count. Use direct parity in
the driver and exact phase modulo two in
units of π in the checker. Require distinct
answer strings for the 2M+1 inputs and
successful reconstruction of each in B
answers. Also check the centered parity and
sign comparisons for ±3 versus ±4 and
+1 versus −1. Each fixed comparison has
score one in one centered reading. With the
uniform prior over the whole range a single
centered reading scores at most 2/(2M+1)
by leaf counting, attained by returning
one representative of each parity.

### The sign pair

For j=−8,…,16 use D=2^j. In `angles.csv`
save 25 rows in this order with j followed
by lower and upper bounds on each of

    x at the maximum,    u=x/A,     H,    (1+√H)/2,
    Z=(1−H)/D² for j<0 and Z=D²H for j≥0.

Store the bounds as integers in trillionths
rounded outward. Require 0<x<1/6, 0<u<1/2,
0<H≤25/(25+D²) and scores strictly between
half and one. Require x to increase and u
and H to decrease strictly. Require D²H
to increase strictly throughout. Predict
the first H below 1/2 at D=4. Predict
.199<Z<.2 for D≤1/16 and 3.70<Z<3.72
for D≥128. Also predict 3.70<100G(x₀)<3.72.

### Reading budgets

In `budgets.csv` nest the same j, then
M=1,4,2³² and 1/ε=4,100,2¹²⁸ in order,
giving 225 rows. Store j,M,1/ε then the
following integers.

1. Minimum n passing the leaf bound (4).
2. Minimum n passing the sign pair bound (7).
3. Minimum n with (1−H)^n≤4ε² for the known
   sign pair.
4. The two values in (3), first c=135 then
   c=144.
5. B, then the sum of odd repeats for D≤1/4
   or zero if D>1/4.
6. A lower and an upper bound for T. Use
   the larger of tests 1 and 2 and the least
   applicable cost among (3), B if D²≤ε,
   and the sum of repeats if D≤1/4.
7. Two flags for sufficient one-reading
   guarantees, D²≤2ε for three versus four
   turns and D²≤4ε for the two signs of one.
   These are separate benchmarks regardless
   of the value of M.

Require positive ordered budget bounds
and test 2 no larger than test 3. Require
both (3) bounds and the pair costs to be
nondecreasing in D and in 1/ε. When D²≤ε
require the upper bound at most B. At
ε=1/100 predict the last D with each
one-reading flag is 1/8. Predict that
test 2 first exceeds test 1 at D=8 for
M=2³² and ε=1/100. For those M,ε and
every D≥128 predict test 3 divided by
test 2 lies strictly between 2.4 and 2.5,
and the finite-menu cost divided by test 2
strictly between 970 and 1,010.

### Independent comparisons

Use at least 128 fractional bits of
precision in intervals, rounding outward
when limiting denominators. Refine until
comparisons and output integers are certain.
Use the unrounded bounds for all tests.
In the driver bisect in x on (9) using
exact signs after clearing denominators,
then evaluate H via G. In the checker
bisect in u using the sign of

    (1−2u)(1−3Au/2)(1+Au)
    − Au(1−u)[3(1+Au)+7(1−3Au/2)]

on 0≤u≤min(1/2,1/(6A)). Compute H directly
from 4u(1−u) and (5). Use integer square
roots in the driver and bisection in the
checker. Compare adjacent storage grid
points in the checker.

For logarithms reduce by powers of two
to [1,2], keeping log 2 itself. The driver
uses log y=2 atanh((y−1)/(y+1)). After k
terms at t the error is bounded by
2t^(2k+1)/[(2k+1)(1−t²)]. The checker uses
log y=Σ t^i/i from i=1 with t=1−1/y,
tail at most t^(k+1)/[(k+1)(1−t)]. These
follow by integrating geometric series.
Check adjacent integer budgets directly
against the log inequalities. Use exact
integer comparisons for the powers in the
odd repetition rule, scanning in one
program and searching by bisection in the
other. Binding equality is allowed there.
