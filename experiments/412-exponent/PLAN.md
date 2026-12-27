# 412 · Can two counters beat every fixed sign test?

[407](../407-blind/) gives exponentially
small error when distinguishing +1 from
−1 with a shared unknown angle. How fast
can the error shrink? Does responding
to the answers help at that scale?

We predict a strict gain from a rule
using just two running totals to choose
the next comparison.

## Model and rates

Keep the [model of 407](../407-blind/PLAN.md#scope-and-predictions).
The two signs have equal prior. We have
n binary readings, an unknown angle
uniform on the circle and no fresh angle
errors. At a reading the observer chooses
one heading per hypothesis. The mean
answer is the cosine of the true angle
minus the heading for the true sign.
Given that angle and sign each answer
uses fresh independent randomness at
the selected settings.

Allow exact headings, free processing
and independent private randomness.
**Fixed** tests choose all settings
before the first reading. With feedback
we can choose them from earlier answers.
Either way take the more likely sign
given all answers. Randomizing the choice
of strategy cannot reduce optimal average
error. Randomizing an exchange of labels
and headings equalizes the success on
both signs, giving the same guarantees
for worst-sign and average accuracy.

Use natural logs and measure error eₙ
by the exponent

    −(log eₙ)/n.

An exponent tending to c means the
error is exp(−c n+o(n)). Larger is
better. We compare rates in the limit,
with no claim of the order of different
rules at a specific finite budget.

### Two schedules to compare

Use q=⌊n^(1/3)⌋ equally spaced headings
around a full circle. Take every ordered
pair of these headings once, in any fixed
order. For each pair spend m=⌊n/q²⌋
readings, starting two signed totals S,T
at zero. Ignore any unused readings.

* In the **grid schedule** use the two
  headings as given throughout the block.
* In the **counter schedule**, if |S|≤|T|
  use both as given and add the answer
  to S. Otherwise reverse only the
  heading for the second hypothesis and
  add the answer to T. For example, with
  answers +,+,− we first add to S, then
  T, then S. We are back at S=0,T=1,
  so we will add to S again.

The counters select readings only. Retain
all the answers for the final decision.

We give exact limiting rates F for the
grid and R for the counters. We also
give a variational formula for the
best fixed rate and an upper bound U
on it. We predict

    .26 < F < .27,
    F ≤ best fixed rate ≤ U < R,
    .29 < R < .31.                                          (1)

The strict U<R comparison requires the
finite enclosures below. The separate
comparison F<R will be analytic. We
leave the best feedback rate open. The
error bound 2⁻ⁿ of 407 implies a ceiling
of log 2 on any such rate.

## Replace two mixtures by their hardest pair

Fix a deterministic strategy. For each
sign and each angle the law is on full
answer paths. Use Pₐ for +1 at angle
a and Q_b for −1 at angle b. Use

    e(P,Q)=(1/2) Σ_paths min(P,Q)

for the error with equal prior. Write
e_* for the maximum of e(Pₐ,Q_b)
over the two angles chosen separately.

For the actual error eₙ with unknown
angle we have

    e_* /(n+1) ≤ eₙ ≤ (n+1)e_*.                             (2)

Indeed each path has probability a
trigonometric polynomial of degree at
most n in the angle. The settings along
that path are fixed even with feedback.
Thus **each** mixture equals an average
over any n+1 equally spaced angles by
the geometric sum. Include the maximizing
angles, one in each grid, for the lower
bound. For the upper bound use

    min(Σᵢ pᵢ,Σⱼ qⱼ) ≤ Σᵢⱼ min(pᵢ,qⱼ)

for nonnegative numbers. For example
if the second sum is larger, each row
on the right totals at least pᵢ.
This argument includes deterministic
answers and zero path probabilities.

### Error bounds for product distributions

For a pair P,Q and 0<s<1 put

    Z(s)=Σ P^s Q^(1−s),        C=sup_{0<s<1} −log Z(s).

Use 0 for a summand with either factor
zero and +∞ for −log 0. We call Z(1/2)
the affinity and C the Chernoff information.
Since min(P,Q)≤P^s Q^(1−s),

    e(P,Q) ≤ exp(−C)/2 ≤ Z(1/2)/2.                           (3)

Here is a matching bound at exponential
scale for the cases we need. Suppose
both laws are positive on all paths.
If unequal, Z has an interior minimum
since the endpoints are one and
Z(1/2)<1 by strict Cauchy–Schwarz.
Use a minimizer s there or take s=1/2
if equal. Under the probability law
P^s Q^(1−s)/Z(s), the log ratio
D=log(P/Q) has mean zero by differentiation.

For a product of independent blocks this
new law is again a product. If each
block contributes at most dᵢ to |D|,
the variance is at most Σᵢ dᵢ². Under
this law |D|≤2√(Σᵢ dᵢ²) with probability
at least 3/4 by Chebyshev. On those
paths min(P,Q)≥P^s Q^(1−s) exp(−|D|).
Thus

    e(P,Q) ≥ (3/8) exp(−C−2√(Σᵢ dᵢ²)).                     (4)

If a permutation exchanges P,Q, then
Z(s)=Z(1−s) so s=1/2 minimizes by
convexity of the sum of exponentials.

## One reading at specified phases

For relative angle θ in radians write

    u=log |cot(θ/2)|,       L(u)=log cosh u.

Except on the two axes giving deterministic
answers, the probability of answer w=±1
is exp(wu)/(2 cosh u). Reversing the
heading negates u. For two relative
angles with coordinates u,v the negative
log of Z(s) is

    D_s(u,v)=s L(u)+(1−s)L(v)−L(su+(1−s)v).                 (5)

This is nonnegative by convexity. It is
at most |u|+|v| since 0≤L(u)≤|u|.
Each single-answer log ratio has magnitude
at most 2(|u|+|v|).

Under a uniform relative angle the sign
of u is fair and independent of |u|.
The density of |u| on [0,∞) is

    p(x)=(2/π) sech x.

This follows by differentiating the
inverse θ=2 atan(exp(−x)) in the first
quadrant and folding by the four symmetries.

Use X,Y independent with density p and
independent fair signs σ,τ. Define

    F = E D_{1/2}(σX,τY),
    U = E sup_{0<s<1} D_s(σX,τY),
    R = E [(L(X)+L(Y))/2 − L(max(X,Y)/2)].                  (6)

All three expectations are finite by
p(x)≤2 exp(−x). We have F<R since

    [L((X+Y)/2)+L((X−Y)/2)]/2 > L(max(X,Y)/2)

for X,Y>0. Use evenness and strict
convexity, interchanging X,Y if needed.

## A ceiling for every fixed schedule

For a fixed list of n heading pairs
take the infimum over all phase pairs
a,b of

    C(Pₐ,Q_b)/n.

Call the result c(list). Take the
supremum over all finite nonempty
lists of any length and call it c*.
Then

    c* ≤ U.                                                  (7)

Indeed at almost every independently
uniform a,b the two laws are positive
products over the readings. Then C is
the supremum over s of the sum in (5).
Bound it by the sum of the individual
suprema and average. Each summand has
mean U regardless of the pair of headings.

The optimal fixed-schedule exponent has
a limit, equal to c*. For the lower
bound on this limit repeat any fixed
list, ignoring fewer than one list of
leftover readings. The information C of
identical repetitions of a product is
the number of repetitions times the
original value, also for zero probabilities.
Use (2) and (3) to obtain at least
c(list) in the limit inferior. Take the
supremum over lists.

### Why deterministic coins do not spoil the reverse bound

Choose a phase pair within 1/n of the
infimum in c(list). We can move both
angles to make each answer probability
at least n⁻¹², while increasing C by
at most o(n), uniformly over the lists.
We prove this for large n.

Shift one angle by a positive h random
with density 1/(3h log n) between n⁻⁴
and n⁻¹. A single answer probability
is sin²(d/2) where d in [0,π] is
the angular distance to its zero. The
new distance is at least |d−h| by the
triangle inequality on the circle. When
d>0 the positive part of the drop in
log probability is at most

    2 max(0,−log |1−h/d|)

by concavity of sine on [0,π/2].
If d=0 there is no loss to count.
The expected bound is O(1/log n)
uniformly by substituting t=h/d and
using finiteness of

    ∫₀² (−log |1−t|)/t dt.

The integrand stays bounded near zero
and has only an integrable logarithmic
singularity at one. Thus total losses
for both shifts over all 4n probabilities
are O(n/log n) in expectation. Also the
chance of any distance falling below
π n⁻⁶ is O(1/(n log n)) by the maximum
density and a union bound over intervals
of length at most 2π n⁻⁶. Hence we can
choose the shifts avoiding all these
intervals and with losses O(n/log n).
This gives the desired lower probabilities
by sin(d/2)≥d/π.

For every s the sum Z(s) after the
shifts is at least its original value
times exp(−O(n/log n)), by bounding
each path term. This proves the claim
for C. Apply (4) with dᵢ=12 log n for
each reading to the shifted pair, then
(2). The exponent is at most c*+o(1).
This proves the asserted limit, including
lists with coincident or repeated headings.

## What the two counters do

Fix two true angles a,b, one under each
hypothesis, and one block with the given
headings. Suppose first its two coordinates
u,v are finite. Write

    h=(u+v)/2,     g=(u−v)/2,
    t=(|h|+|g|)/2 = max(|u|,|v|)/2.

Under the two laws take the geometric
mean of each path's probabilities and
sum. The block affinity is exactly

    exp(−m[L(u)+L(v)]/2) E_f exp(hS+gT),                     (8)

where E_f averages the answers as fair
independent signs. Indeed at a reading
assigned to T we negated v, changing
the coefficient of the answer from h
to g. The two counters always hold
the actual signed answers added to them.

We prove

    cosh(t)^m exp(−o(m))
       ≤ E_f exp(hS+gT)
       ≤ 4(m+1) exp(t) cosh(t)^m.                            (9)

The lower bound is uniform for t up
to O(log m). The upper holds for every
m and t.

### Why the larger total cannot get too far ahead

Let M be the largest absolute total
ever attained. At the first time one
reached M the other already had absolute
value at least M−1, by the choice of
the smaller total. Thus at some prefix
j and some signs σ,τ we have

    σ Sⱼ+τ Tⱼ ≥ 2M−1.

The final value hS+gT is at most 2tM.
Bound its exponential by exp(t) times
the sum of exp(t(σ Sⱼ+τ Tⱼ)) over all
prefixes and signs. For each fixed
choice of signs the signed sum increases
or decreases by a fair unit at each
reading conditional on the past. Its
exponential has mean cosh(t)^j. This
proves the upper bound.

For the lower bound orient the totals
as A=sign(h)S, B=sign(g)T, using +1
at zero. Change the fair law by the
factor exp(t(A+B))/cosh(t)^m. This is
a probability law by the same calculation.
Whenever an oriented total is selected,
its increment now has conditional
mean d=tanh t. One can first draw two
independent sequences of such biased
signs, using the next unused entry from
the chosen sequence at each step.

With probability 1−o(1), every sum of
the first l entries of either sequence
for l≤m is within m^(3/4) of ld. Indeed
for one centered walk the probability
of any departure of that size is at
most m/m^(3/2). Stop at the first such
departure or at m. The stopped squared
sum has mean at most m by expanding the
square one step at a time and using
conditional mean zero before stopping.

On that event neither oriented total
goes below −m^(3/4) or drops by more
than 2m^(3/4) from any earlier value,
since d≥0. At the prefix where both
absolute totals were at least M−1,
both oriented values were at least
M−1−2m^(3/4). Hence the final A,B
differ by at most 1+4m^(3/4). Therefore

    hS+gT − t(A+B) = (|h|−|g|)(A−B)/2
                   ≥ −t(1+4m^(3/4)).

Undo the change of law on this event
to get the lower bound of (9).

## Rates for the complete schedules

For the grid let the function of two
relative angles be D_{1/2}(u,v). For
the counters use

    [L(u)+L(v)]/2 − L(t).

This too is nonnegative since
L(max(|u|,|v|)/2)≤L(max(|u|,|v|))/2.
The uniform averages of the functions
are exactly F and R in (6).

For either schedule and any true angles,
the full affinity is the product over
blocks, since the counters reset and
there is no other feedback between blocks.
For the grid the negative log affinity
per reading of a block is its function.
For the counters it is at least its
function minus [t+log(4(m+1))]/m by (9).
The negative log affinity is always
nonnegative, even at deterministic answers.

To handle the singularities, multiply
each function by a continuous cutoff
equal to one for t≤K and zero for
t≥K+1, linear in between. Extend by
zero at deterministic angles. For a
fixed K this gives a continuous function
on the two circles. The average on
the full q by q grid tends uniformly
in the shifts to its integral, by
uniform continuity. On the support
the error in the bound tends uniformly
to zero, and off it use nonnegativity.
Take n→∞ and then K→∞ using the
integrable bound |u|+|v|. Since
mq²/n→1, (2) and (3) now give limiting
lower bounds F and R on the two error
exponents. This argument uses only
the mq² readings actually taken.

### A symmetric pair gives the other direction

Take a=b a quarter grid step from zero,
using zero as one of the grid headings.
Distances from both deterministic angles
are at least π/(2q). Thus |u|,|v|=O(log q)
and both path laws are positive.
They are exchanged by a permutation
of paths. Transpose the grid of blocks
and, for the counter schedule, reverse
the sign of every answer assigned to T.
This reversal preserves the absolute
totals at every prefix, so the choices
of S or T are unchanged. On S readings
transposition simply exchanges u,v.
On T the transformed outcome negates
the effect of reversing one heading.
This proves the exchange term by term.

Consequently C for this pair is the
negative log affinity. In (4) we can
use a bound O(m log q) per block, so
the square-root cost is O(q m log q)=o(n).
By (9), since m is comparable to q,
the negative log affinity per reading
is the grid mean of the chosen function
up to o(1).

The grid means converge also without a
cutoff at these shifts. Indeed the fraction
with |u|>s, for s≥0, is O(exp(−s)+1/q)
by the interval lengths from p(x). The
same holds for v. As |u|,|v|≤O(log q),
the part of the mean of max(|u|,|v|)
above threshold K is bounded by

    O((K+1)exp(−K)+(K+log q)/q)

by integrating this tail bound and
including K times the tail fraction.
Both functions are bounded by twice
that maximum. Thus their grid means
tend to F,R respectively. Applying
(2) and (4) proves the matching upper
bounds on the error exponents.

The exact rates now follow. Even without
the numerical comparison, the counters
strictly beat this particular fixed grid
in exponent. To beat every fixed list
we still need U<R.

## Bound the three rates using rational arithmetic

Here is the planned certificate. Use
the square 0≤x,y≤14. Fold both signs
in (6). For x≥y the three integrands,
before multiplying by p(x)p(y), are

    f=[L(x)+L(y)−L((x+y)/2)−L((x−y)/2)]/2,
    r=[L(x)+L(y)]/2−L(x/2),
    u=[C(x,y)+C(x,−y)]/2,                                  (10)

where C(x,z) is the supremum in (5).
Reflect for y>x. All integrands are
nonnegative and at most x+y. The
contribution from outside the square
is at most

    τ=68/10⁶

since p(x)≤2 exp(−x), E X≤2, and
4(14+1+2)exp(−14)<τ. Use exp(1)>2.7
by positive terms of its series.

### What can happen between nodes?

Use a grid of spacing h=1/d on this
square. Here h is a spacing, separate
from (8). Write I for bilinear
interpolation from the corners of each
cell. For a function of one coordinate
with second derivative at least −1,
the linear interpolant plus h²/8 is
an upper bound, by adding half the
coordinate squared to make a convex
function. With second derivative at
most one the reverse bound holds.
Apply these estimates successively in
both coordinates, giving error h²/4
in each permitted direction.

Put δ=h²/4. We use

* |f−If|≤δ. This follows from (10),
  evenness and 0≤L″≤1.
* u≤Iu+δ. Apply the bound to each
  D_s, whose second derivative in
  either coordinate is at least −1.
  The supremum preserves this upper
  bound using the corner suprema.
* r≥Ir−δ. Indeed the subtracted
  function L(max(x,y)/2) is convex as
  the maximum of two convex functions.
  For the other direction r≤Ir+δ
  except on cells cut by the diagonal.
  On these cells use r≤Ir+h by the
  coordinate Lipschitz bounds 1/2
  from the two formulas on either side.
  The total probability of these cells
  is at most h since p(y)≤1 and their
  vertical sections have length h
  except at grid lines. Thus it suffices
  to add h² to the integrated upper
  bound for r.

### Evaluate the corners

Set T=10²⁰ and m=14d for this calculation.
Use

    Aᵢ=floor(T L(i/(2d)))        for i=0,…,2m,
    Bᵢ=floor(T sech(i/d))        for i=0,…,m.

For f,r at (ih,jh), i≥j, replace each
L in (10) by the corresponding A/T.
Use evenness for negative indices.
For the C terms take l=j and l=−j.
If i=l use zero. Otherwise C(ih,lh)
is the greatest height of the chord
through L at lh,ih above L between
these points. This follows directly
from (5), including the two endpoints
by continuity.

Replace this C by the maximum over
integers l≤k≤i of

    [ floor(((k−l)A_{2i}+(i−k)A_{2|l|})/(i−l))
        − A_{2|k|} ] / T.                                   (11)

By monotonicity of L on the nonnegative
half we can take k≥0. More explicitly,
the chord has nonnegative slope and
L is even, so reflecting a negative k
cannot reduce the result. The unrounded
gap has second derivative at least −1,
so the grid loses at most h²/8. The
rounding in the chord costs less than
2/T, and the rounding of L at k costs
less than 1/T in the opposite direction.

Call the three resulting node arrays
f′,r′,u′, clipping at zero if necessary.
For f and r absolute errors are at most
2/T. For u we use only u≤u′+2/T+h²/8
at the nodes.

### Integrate the interpolants

For a nonnegative array G on the grid
define

    W(G)=Σᵢⱼ Gᵢⱼ wᵢ wⱼ,
    wᵢ=h(bᵢ₋₁+4bᵢ+bᵢ₊₁)/6

for interior indices. At an endpoint i
with sole neighbor k use h(2bᵢ+bₖ)/6.
Use bᵢ=Bᵢ/T for W₋
and bᵢ=(Bᵢ+1)/T for W₊. These weights
integrate IG times the two linear
interpolants of b, one per coordinate.
Indeed the integrals of the square of
one endpoint basis function and the
product of the two on one interval
are h/3 and h/6.

The second derivative of sech has
magnitude at most sech. Its maximum on
one interval is at most exp(h)<2 times
the minimum for h≤1/8. By the same
interpolation error bound, sech lies
within relative error δ of its linear
interpolant, with the error measured
relative to that interpolant.

Use π₋=3.14159, π₊=3.14160, checking
the bounds as below. Put

    low(G)=4(1−δ)² W₋(G)/π₊² − δ − 2/T,
    high(G)=4(1+δ)² W₊(G)/π₋² + δ + 2/T + τ.

The function errors are integrated
against the true density of total mass
one. The factors in W account for
replacing the density only when
integrating the nonnegative interpolants.
Together the bounds above give

    low(f′) ≤ F ≤ high(f′),
    low(r′) ≤ R ≤ high(r′)+h²,
               U ≤ high(u′)+h²/8.                            (12)

## Finite checks before scoring

Use standard Python with exact integers
and rational bounds. No random choices
or inputs. Keep all misses, including
equality on strict tests. Leave an
affected claim unresolved if a required
check or independent replay fails.

### Rate bounds

In `bounds.csv` take d=8,16,32,64 in
order. Record d, the lower and upper
bounds on F, the upper bound on U, and
the lower and upper bounds on R, in that
order from (12). Round the final bounds
outward in billionths. Require the four
rows to admit common values with F≤U.
At d=64 require U's upper bound strictly
below R's lower bound for the conclusion
against **all** fixed schedules. Predict
on the stored bounds

* The intervals for F and R at d=64
  lie strictly within (.26,.27) and
  (.29,.31) respectively.
* Already d=32 shows strict separation.
  At d=64 the gap of R's lower bound
  above U's upper bound exceeds .002.

Use these two routes for the arithmetic.

* In the driver compute exp x for
  0≤x≤14 by summing through degree 160
  with tail bounded by twice the next
  term. Use cosh x=(exp x+1/exp x)/2
  and monotonicity for exp x≥1. For
  the logarithm divide by powers of
  two to reach [1,2], and for y there
  or at two put z=(y−1)/(y+1). Sum
  2Σ_{k≥0} z^(2k+1)/(2k+1) through
  k=60, bounding the tail by twice
  the next term. This follows by
  integrating a geometric series and
  z≤1/3. Use the same sum at two for
  the removed log factors. For (11)
  check convexity of the integer L
  samples by adjacent differences.
  Find the maximum before flooring
  by binary search on the sign of the
  differences. Flooring preserves a
  maximizing choice.
* In the checker use the even series
  for cosh through degree 192 with
  tail bounded by twice the next term.
  Extract 128 fractional bits of log₂
  by repeated squaring after reduction
  to [1,2). Divide by two whenever the
  square reaches two. This doubles
  the fractional log and removes its
  integer part, giving the next bit.
  Use a final width 2⁻¹²⁸. Multiply by
  log 2 from Σ_{k≥1} 2^(−k)/k through
  k=160 with tail at most 2⁻¹⁶⁰. For
  (11) scan j from zero to i at fixed
  i. The maximizing k can move right
  for the same sign, left for opposite
  signs, since the chord slope increases
  with its left endpoint by convexity.
  Check neighboring inequalities before
  flooring. Check integer convexity here
  too.

Take exact zeros and ones where known.
Allow outward rounding of intermediate
intervals to multiples of 2⁻⁴⁴⁸. Require
all decisions on powers, bits, floors
and final integer bounds to be determined.
Use π/4=4 atan(1/5)−atan(1/239) in the
driver and atan(1/2)+atan(1/3) in the
checker by angle addition, with 24 terms
and the next term of each alternating
series. Compare headers, orders, all
fields and forecasts.

### Test a single group of readings

In `cycles.csv` take

    (a,b) = (1,1), (2,1), (2,2), (3,2), (2,1/2), (3,1/3)

in that order and m=2,4,…,16 increasing
within each. Here a,b denote factors,
with exp(u)=a² and exp(v)=b² in (8).
Then exp(h)=ab, exp(g)=a/b and
exp(t)=max(a,b,1/a,1/b). All powers in
(9) used here are rational.

In 48 rows record a,b,m, the exact mean
M=E_f exp(hS+gT), the ratio M/cosh(t)^m
and the ratio

    M / [cosh(h) cosh(g)]^(m/2).

The latter compares with a fixed schedule
assigning half the readings to each
counter. A ratio below one gives smaller
affinity in this phase pair. It need
not predict a smaller finite error. Use
reduced fractions and integers for
denominator one.

The driver propagates counts of paths
by the ordered signed totals, choosing
S on a tie. The checker lists every
answer sequence, verifies the bound on
the two absolute totals at the first
record, flips the T answers and checks
the resulting S,T and its invertibility.
Check the product in (8) after removing
the common factor, by multiplying the
appropriate rational weight at each
answer. Both require M>0, the upper
bound in (9) and the fixed comparison
ratio one at m=2 and at a=b=1.
Predict

* At m=4 the ratio against the fixed
  comparison exceeds one for (2,2)
  and is below one for (2,1/2).
* At m=16 both these ratios are below
  one.

The checker can group paths by final
counters and perform the path-weight
test with integer numerator and
denominator products. There are fewer
than 525,000 paths over the full menu.
The rate grid at its largest uses
897² node pairs before symmetry and
fewer than 1,800 distinct argument
values for L. Aim for seconds to a
minute per program on one CPU. The
limiting statements need separate
review of the analytic proof.
