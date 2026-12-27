# 415 · How many places must we look at an uneven wave?

[411](../411-filter/) reads the count
with one channel per frequency. What
if we just look at the direction of
the arrow in a few places?

We predict two different answers near
the limit of a quarter turn of angle
error. With a fixed range of counts
and a fixed speed budget the best
number of sites grows like the reciprocal
of the remaining angle margin. Choose
each site after seeing the earlier
answers and the cost grows only like
the logarithm of that reciprocal.

We ask both for the count and for just
the yes or no answer to “Is it prime?”

## Instrument and predictions

Measure angles in turns and positions
in laps. The frozen ring has angle

    u(x) = n x + φ + f(x)   modulo one,
    1 ≤ n ≤ N,    |f′| ≤ δ,    n + f′ > 0.

Here N≥4 and n are integers, φ is
unknown and f is real, C¹ and periodic
of period one as in 411. Absorb f(0)
into φ so f(0)=0. Speed means the
change of angle per unit of position.
Allow any δ≥0. One is a nonprime.

Each look at an exact position x gives
u(x) plus any error of magnitude at
most η, modulo one. The errors need
not be random or related at different
sites. Store answers and reuse them,
including at the end of a full lap.
No new information is guaranteed by
revisiting a site. We require certainty
for every allowed input and error,
including ties. Use deterministic rules
and count distinct positions in the
worst case. Private randomness with
the same guarantee for each seed cannot
lower this cap.

Allow arbitrary settings, storage and
processing, including ordinary arithmetic
on a recovered count and knowledge of
all labels. We charge no time for these
operations. **Fixed** rules choose all
positions in advance. **Adaptive** rules
can use the earlier reports to choose
the next position.

For η≥1/4 certainty is impossible. At
each point two arrows are at distance
at most 1/2, so their error intervals
always overlap. We can answer every
query identically on a prime and a
nonprime.

For 0≤η<1/4 put

    α = 1−4η,    B = max(1,⌈δ⌉),
    R = log N / log(1/η)   for η>0,   R=0 at η=0.

Use natural logs. Predict the following
bounds uniformly, with absolute constants.
A comparison in order means upper and
lower bounds up to positive constant
factors.

* For **either goal** the minimum
  adaptive cost has order

      B log(2/α) + R.                                        (1)

* For **either goal** the minimum fixed
  cost lies between

      c (B/α + R)    and    C (B+R)/α.                       (2)

  In particular this gives the order
  when η stays away from a quarter turn,
  also when η tends to zero. It gives
  the order near a quarter turn when
  log N=O(B). We leave a gap in the
  explicit bounds in other joint limits.
* For fixed rules the minimum costs
  of the two goals have the **same
  order even within that gap**. For
  adaptive rules this already follows
  from (1).

We also predict two exact results.

* For either type of rule, two sites
  suffice exactly when

      4mη + 2δ < 1,                                          (3)

  where m=N to read the count. To give
  the prime label take m=N−1 if N is
  composite and m=N−2 if N is prime.
* At δ=N the minimum fixed cost for
  the count is ⌈2N/α⌉. It is exactly
  the same for the label if N or N−1
  is prime.

These are guarantees over finite lists
with perfect control of positions.
[335](../335-precision/) allows a chance
of error with independent noise.
[336](../336-current/) uses an average
over starting positions. Neither feature
is available here.

## Exactly two sites

One look never suffices since the
initial angle is free. Write ‖a‖ for
distance to the nearest integer, and
let D be the set of positive gaps
between counts needing different
answers. For the count, D is 1 through
N−1. For the label, D contains 1 through
m−1 and no multiple of m.

Indeed for an even gap d≤N−2 use prime
2 and the even nonprime 2+d. For an odd
gap d≤N−3 use 3 and 3+d. When N is
composite, gap N−1 is missing, and
2 and N also give N−2. When N is prime
it is odd. Gap N−2 is missing since
1 and N−1 are both nonprime while
2 and N are both prime. Gap N−1
occurs between 1 and N. Here 2m>N−1.

Even with feedback prescribe a first
report, say zero, then take the shorter
separation t∈[0,1/2] to the second
site. Reverse the direction of comparison
if necessary. The possible differences
of reports at count n lie in

    n t + [−δt−2η, δt+2η]    modulo one.

For 0<t<1/2 and δ≤1/2 all values are
attainable. One can use any constant
drift r∈[−δ,δ] on the shorter arc.
Extend it continuously as f′ on the
rest of the ring with zero total
integral and the same bound. For example
use linear ramps of length b at both
ends to a constant −r(t+b)/(1−t−b)
in between, with 2b<1−2t. The speed
remains positive even at count one.
Choose both errors freely and adjust
φ to give the prescribed first report.

Thus for 0<t<1/2 certainty requires

    min_{d∈D} ‖dt‖ > 2δt + 4η.

The left side is at most min(t,1/m).
Use d=1 and the closest pair among
0,t,…,(m−1)t on the circle. Equality
holds at t=1/m. After subtracting
2δt the greatest possible value is
therefore (1−2δ)/m. At t=0 or 1/2
even steady waves with gap two agree.
At δ=1/2 this rules out two looks
at every η. Larger budgets include
the same examples. This proves (3),
including the strict inequality at
the threshold.

## Lower bounds with many sites

### A packing argument on one answer path

For η>0 follow the answers from count
two with steady speed and no errors.
Suppose there are s≥1 sites x₁,…,x_s.
Put Q=⌈1/η⌉. For

    r=0,…,⌊(N−2)/2⌋

form the vectors of residues modulo
one of 2r(x_i−x₁) for i=2,…,s.
If their number exceeds Q^(s−1),
two vectors lie in the same box of
the regular Q by … by Q subdivision.
Take the positive difference d of
their indices. Steady count 2+2d can
give all the same answers by matching
the first angle and using errors of
magnitude at most 1/Q at the others.
The rule therefore needs at least
a constant times 1+R looks, since
log Q≤2 log(1/η) and there are ⌊N/2⌋
vectors. This proves the R term even
for the adaptive prime decision.

### Hidden starting angles near a quarter turn

Use steady counts 3 and 4 with starting
angles −θ/2 and θ/2, 0≤θ≤1. Whenever

    |x+θ−k| ≤ 2η

for an integer k, both can report
(7x−k)/2 modulo one. At fixed x the
valid θ intervals have length 1−α
and repeat at spacing one. A single
site excludes at most α of the unit
interval in length. Fixed sites need
at least 1/α looks.

For an adaptive rule, keep a closed
interval of possible θ. If its length
is w≤1, the valid part after a query
has length at least w−α and at most
two component intervals. Retain the
longer one and answer using its k.
Thus as long as the bound is positive
we can retain length at least 2^(−s)−α
after s queries. Including the one-look
obstruction proves the lower bound
of order log(2/α).

### Hide a turn in any of many arcs

For δ≥8 take ⌊δ/4⌋ disjoint arcs
of length 4/δ with disjoint interiors.
Keep the true count three with steady
speed. In any **one** arc an alternative
count four could make its extra turn.
In that arc put the extra angle at x
equal to

    G(δ(x−t)),

where t can be anywhere in the middle
interval of length 1/δ. Take G zero
up to −1 and one after 1. Its derivative
rises linearly from zero to 2/3 on
[−1,−1/2], stays there through 1/2,
then falls linearly to zero at 1.
The integral of this derivative is one.
Outside the arc continue the extra
angle constantly at either end to give
one additional turn over the lap. This
is an admissible count four. Its speed
is between 3 and 3+2δ/3.

In each arc the count three may answer
with error +η before t and −η after t.
Both answers are possible at t for
the true count. The same replies are
possible for the alternative whenever
G≤2η on the left or G≥1−2η on the
right. In the other arcs the alternative
agrees exactly in angle with count three
and can copy any allowed reports.

For α≤1/2 the obstruction at a query
inside the arc is just

    |δ(x−t)| < 3α/4,

using the central slope of G. Thus
if the sites are fixed we need at least
2/(3α) queries **in each arc** to
exclude every center. With feedback
keep a possible interval of centers in
each arc independently. Each query
retains a choice of side of length at
least (w−3α/2)/2 if the old length is
w, measured in units of 1/δ. After s
queries in one arc we can keep at least
2^(−s)−3α/2 in those units while positive.
The replies never exclude the true
count three. If an arc runs out of
centers we may just use arbitrary valid
answers for three there. As long as
one center survives anywhere the prime
decision is impossible.

For every α at least one position per
arc is needed to detect an extra turn
there. These arguments give order B/α
as a fixed lower bound and B log(2/α)
as an adaptive one, using the preceding
pair for δ<8. Taking the larger of each
bound and the packing bound suffices
for the sums in (1) and (2).

## Recovering the count with fixed positions

### Put back the missing whole turns

Subtract a reference c x from the
reported angles. Suppose the remaining
true rate has magnitude at most H.
Across an interval of length h the
difference of these reports, before
reduction modulo one, has magnitude
at most

    H h + 2η.                                                (4)

We call a choice of whole turns to put
back a **lift**. When Hh<α/2 there
is at most one possible lift in (4).
If none exists, reject this rate bound.
With unique lifts, sum them. The errors
cancel at the interior points. Around
a full lap use the initial report again
at the end and subtract c there. The
sum is exactly n−c. This holds even
for a noninteger reference.

### A faster rule at very small angle error

Suppose η≤1/64. Start with an interval
of width W=N for n. As long as W>8B,
use the current center as c and look
at 0 and at

    t=1/[2(W+2δ)].

Equation (4) with H=W/2+δ gives at
most 1/4+2η<1/2. Use the unique lift
and divide by t, then add c to get
a new estimate of n with error at most
δ+2η/t. Use the new width

    W′=2δ+8η(W+2δ).

Thus all positions are determined
before seeing the reports. Iterate the
width rule. After l steps the width
is at most (8η)^l N+3B by the geometric
sum. For η=0 one step already suffices
when needed. Otherwise
log(1/(8η))≥log(1/η)/2. We need only
O(1+R) positions here.

At width at most 8B use the new center
and (4) with H=5B on a full grid of
16B sites. The result is exact since
5/16+2η<1/2. This proves both upper
bounds at these errors.

### A short arc for each range of gaps

Now let 1/64<η<1/4, so R is comparable
to log N. Compare any two candidates
with gap d by subtracting the smaller
one times x. For d≤4B, H=5B works for
both. A full regular grid with more than
10B/α sites gives the count by (4).
The same grid handles all such pairs.

For larger d cover the gaps by ranges
[L,2L] with L=4B,8B,16B,… while L<N.
For a pair in a range, use [0,2/L]
with more than 9/α equal subintervals,
including both endpoints. Here
H=2L+B≤9L/4 so the lifts are unique.
Subtracting the smaller count as before,
the two intervals of possible totals
are centered at zero and 2d/L, each
of radius at most 2δ/L+2η. They are
disjoint because

    (d−2δ) 2/L ≥ 1 > 4η.

Thus this arc separates every pair in
the range. If a lift is impossible or
the total fits neither, the two candidates
are both excluded. One can keep a list
and discard an impossible count at each
comparison until only one remains. All
positions can be fixed. Taking the
least integers satisfying the bounds
costs O((B+log N)/α), proving (2).

### Why the fixed prime decision has comparable cost

Even when (2) leaves a gap we can
compare the best fixed tests. The count
always gives the label. To go the other
way take any successful fixed set of
sites for the label.

For large N with δ<N/16 let H₀=⌊N/2⌋.
For every d≤N/4 there are a prime p
and a composite p+d in [H₀,2H₀).
This is [393, the simpler bound](../393-gaps/PLAN.md#a-simpler-first-bound)
with N there replaced by H₀ and any
fixed 0<ε<5/37. Indeed
H₀−H₀^(32/37+ε)>N/4 eventually.
The input uses [Thorner and Zaman,
Theorem 1.1](https://arxiv.org/pdf/2108.10878v2#page=1)
and [their lower bounds (1.2) and
(1.7)](https://arxiv.org/pdf/2108.10878v2#page=2).
Only this comparison of fixed costs
uses that result.

Any two counts n,n+d giving the same
reports at these sites could have
their slopes changed by p−n. This
means adding (p−n)x to both waves and
both lists of reports, with the same
errors. The resulting speeds are positive
since p>δ. This would contradict the
label guarantee at these fixed sites.
Equivalently one can use the label rule
on the shifted reports to exclude one
of n,n+d in each comparison. Thus only
gaps d>N/4 need further tests. A constant
number of the short arcs just described
starting at L=N/4 suffices, adding
O(1/α) sites. The arc proof works for
all η<1/4 when δ≤L/4.

For δ≥N/16, or any bounded N, the
full grid with more than 2(N+δ)/α
sites suffices at cost O(B/α), by (4).
In all cases the extra cost is bounded
by a constant times the minimum fixed
cost for the label. We obtain no small
numerical value for that constant.

## A faster adaptive rule near a quarter turn

### Split just the unresolved intervals

If Hh≤1/8 we can resolve (4) with at
most O(log(2/α)) extra looks on the
interval. Whenever two lifts fit, look
at the midpoint and treat both halves
the same way. Add their results. If
none fits at any stage, reject the
bound.

There is **at most one** unresolved
child of an unresolved interval. To
admit two lifts the reported difference
must be within Hh−α/2 of a half turn
modulo one. Two such children would put
the parent within Hh of a whole turn,
too far from half a turn. After halving
until Hh<α/2 every remaining lift is
unique or impossible. This proves the
cost, including for a wrong guess of
H. It suffices also to process a whole
lap with O((H+1) log(2/α)) positions.
A terminal inconsistency with the
guessed bound may always be rejected.

Applied to the previous pair tests,
this gives cost O(B log(2/α)) per
pair for a small gap and O(log(2/α))
for a large one. For the latter, start
each short arc with 36 subintervals
so Hh≤1/8. We will need only a bounded
number of these tests.

### Narrow the list before splitting

We give an existence argument with
explicit but large constants. Keep
1/64<η<1/4. Group the counts in blocks
of B consecutive integers, the last
possibly shorter. Partition φ modulo
one into 64 equal arcs. Use a list of
block and arc pairs. Initially keep all
of them. For each pair i let c_i be
the smallest count of its block, and
b_i the center of its arc.

At 0≤x<1/(128B), a true pair gives
a report within

    η + 1/128 + 1/128 + 1/128 ≤ 1/4+3/128

of the mark c_i x + b_i modulo one.
The allowances are for the initial
direction, the width of the block and
the drift. Thus each answer lets us
discard all marks outside the indicated
arc around that answer.

If K>2²⁴ pairs remain, some x in this
short interval discards at least 1/8
of them whatever the answer. To see
this let e(x)=exp(2πix) and write

    z_r(x) = K⁻¹ Σ_i e(r(c_i x + b_i)),       r=1,2.

Choose Q divisible by 128 with Q>2N.
Average |z_r|² over x=j/(QB),
0≤j<Q. Different blocks give zero
cross terms by the geometric sum since
(c_i−c_l)/B is an integer. Each block
has at most 64 entries, so the mean
is at most 64/K. Restriction to the
first Q/128 sites raises this upper
bound at most 128 times. Hence at
one of these sites

    |z₁|² + |z₂|² ≤ 2·64·128/K < 1/1024.

Fix this x and any reported angle y.
Let v_i=cos(2π(c_i x+b_i−y)). Their
mean is at most 1/32, while the mean
square is at least (1−1/32)/2, by the
double-angle formula. Each retained
mark has v_i≥−1/4 since sin(6π/128)<1/4.
There v_i²≤3v_i/4+1/4. Everywhere
else the same bound with an extra
3/2 holds. If fewer than 1/8 were
discarded the mean square would be
at most

    3/128 + 1/4 + 3/16 < (1−1/32)/2,

a contradiction. One may choose x by
a finite search minimizing the largest
number of marks in a closed arc of
the required length. The trigonometric
estimate only proves the existence
of a good site.

Iterating takes O(1+log N) looks until
at most 2²⁴ pairs remain. For each
surviving block subtract c_i x and
resolve a whole lap with H=2B. The
sum gives the only possible count in
that block, or rules the block out.
Resolve the remaining candidates by
pair tests as above. A true candidate
always survives. This proves (1).
The large constant and potentially
expensive searches make this a bound
on the order of the reading cost.

## An exact fixed optimum at δ=N

Every allowable speed is in (0,2N].
Use a regular grid of

    q=⌈2N/α⌉

sites. The noisy difference of reports
over a step is in (−2η,2N/q+2η].
This interval has length at most one
and is open at its lower end. So the
lift is unique even at equality. Sum
around the ring to get the count.

With fewer sites there is a gap longer
than α/(2N). In its interior take a
subarc of length

    α/(2N)<t<1/N.

Compare counts N−1 and N. Choose A=1
if α=1. Otherwise take
α<A<min(1,2Nt). On the subarc use
speeds b and b+A/t for small b>0,
and on its complement use speeds

    (N−1−bt)/(1−t),      (N−A−bt)/(1−t),

respectively. These speeds give the
required total turns. All are positive
and strictly below their upper bounds
2N−1 and 2N, since t<1/N and A<2Nt.

Choose the initial angles so the second
minus the first crosses from (1−A)/2
to (1+A)/2 on the short arc. Everywhere
outside, the difference stays within
(1−A)/2≤2η of a whole turn. For a
C¹ construction, smooth both lifted
angles by averaging over translations
by a small symmetric interval around
zero. This preserves winding, positivity
and the speed bounds. Every measured
angle stays the same since the original
lifts are linear on neighborhoods of
all the sites. Thus the two inputs can
still give identical readings.

This proves the claimed minimum for
the count. Whenever N or N−1 is prime
these consecutive counts have different
labels, giving the same minimum for
the prime test.

## Finite checks before scoring

Use standard Python integers and exact
fractions, without input files or random
choices. There are no new pilots. Keep
all misses including equality on strict
tests. If a control fails or a replay
disagrees, leave the affected result
open. The analytic guarantees need
separate review.

### How far apart to put two sites

In `cases.csv` use N=4,…,100 in order,
then goal 0 for count and 1 for label,
then δ=0,1/4,1/2. For each of these
582 rows give N, goal, δ, first missing
gap m, and the maximum of

    min_{d∈D} ‖dt‖ − 2δt,     0≤t≤1/2.

Give the largest t attaining it and
the smallest d attaining the inner
minimum there. Last give the success
bit for two sites at η=1/512. Use
reduced fractions, including integers
for denominator one.

The driver forms D directly from all
pairs using the classroom prime list
through 100. Search all rational t in
this half interval with denominator
at most 2(N−1). Indeed each distance
is linear with integer intercept and
slope d or −d between its corners.
All corners and intersections of
nonparallel pieces have such a
denominator. The common linear penalty
leaves all these breakpoints unchanged.
A largest maximizing point is among
them even with a flat segment.

The checker forms labels by crossing
out products with both entries at least
two. Verify the gap claims directly.
Use (3) and the closest-pair proof for
the maximum. At δ>0 the bound from
min(t,1/m) gives largest t=1/m. At
δ=0 equality requires 0,t,…,(m−1)t
to give equally spaced residues by
summing the consecutive spacings.
Thus take the largest r≤m/2 coprime
to m and use t=r/m. Every d∈D then
has distance at least 1/m since no d
is a multiple of m. Evaluate all gaps
at that t for the last tie. Test the
error bit by comparing 4η to the
reported maximum in the driver and
by (3) independently in the checker.

Require the controls for m, the
maximum and the tie choices throughout.
Predict

* For N≥7 the selected spacing at
  δ=0 exceeds the one at δ=1/4, for
  both goals. For every N both goals
  have the same selected spacing at
  δ=1/4 as at δ=1/2, comparing each
  goal with itself.
* Through N=100 all δ=0 rows succeed
  at η=1/512. At δ=1/4 the count
  succeeds through 63 and the label
  through 64, with failure above those
  limits. At δ=1/2 none succeed.

As an example, suppose the ring has
1 to 100 turns and δ=0. An error of
exactly 1/400 turn in each reading
already prevents certainty in the
count at two sites. Yet a separation
of 1/99 lap still gives the prime label.
Only counts 1 and 100 are tied at that
spacing. Both are nonprime. Two sites
stop sufficing for the label when η
reaches 1/396 turn.

### A case where every arc needs another look

Take δ=N at N=4,7,20,98. In each
case N or N−1 is prime. For each N
use k=2,3,4,6,8,12,16,20 in order
and set

    α=3·2^(−k−2),       η=(1−α)/4.

Use the selective splitting rule with
reference c=N and bound H=N, starting
at q=8N equally spaced sites. Use the
closed test (4) at every interval.
If there are two lifts, always bisect,
even if other information might already
resolve them. The greatest possible
depth is k−1. At level k−2 the interval
length h has Nh=2α/3, and at level k−1
half that is strictly below α/2.

Here is a witness attaining that depth
on **every** starting arc. Take count N.
For the residual angle after subtraction
of Nx alternate between −α/4 and α/4
at consecutive starting sites, beginning
with the negative one. Within each arc
make the entire transition in its
leftmost length h. Use a trapezoidal
velocity, rising in magnitude linearly
from zero to 6N/7 over the first h/8,
staying there until 7h/8, then returning
linearly to zero. Choose the sign for
the transition.

The signed area has magnitude 3Nh/4
or α/2, giving exactly the desired
change. The full field stays strictly
forward. On the plateaus add errors
with the same sign and magnitude η.
This gives residual reports ±1/4.
At the midpoint of the transition
report zero residual, which is exact.
Until the last split, every interval
containing the transition has opposite
quarter-turn reports at its ends and
two possible lifts. The remaining
halves outside it have equal reports.
The last split resolves the ambiguity
with the exact midpoint. Thus this rule
uses qk sites in the worst case. A
full dyadic refinement with the same
depth uses q·2^(k−1). We do not claim
this adaptive rule is the best one.

In `budgets.csv` give 32 rows with
N,k,α,η, the initial number q, the
depth, the fixed optimum ⌈2N/α⌉, the
full dyadic cost, the number of extra
looks taken by selective splitting,
its total cost and its recovered count
on this witness.

The driver visits each starting arc
and explicitly splits when (4) has
two solutions. Evaluate at queried
sites by integrating the linear pieces
of the pulse. Form the actual reports
modulo one before subtracting the
reference. Use integer lower and upper
limits on the possible lifts. Sum the
resolved noisy differences. Check the
speed and error bounds, exact continuity,
the full turn count and all position
costs.

The checker uses the alternating signs
and total pulse area. Verify the pulse
height and duration, that the plateaus
report ±1/4 within the error budget,
and that the exact midpoint reports
zero. Test the number of lifts and the
resolved differences at each level in
both orientations by direct integer
enumeration after subtraction. Use
reflection and repetition to check
the totals. Verify adjacent lengths
in the dyadic grid and the fixed
optimum with strictness at the indicated
endpoints. Confirm the two final labels
at N−1,N. Check both tables completely,
including headers, fields and row order.

Require the witness to attain depth
k−1 on each arc and both costs to
match the formulas. Predict

* At k=2 and 3 the optimal fixed
  schedule uses fewer positions than
  this adaptive rule. From k=4 onward
  in the menu the adaptive rule uses
  fewer. At k=20 it wins by a factor
  exceeding 17,000 at each size.
* The full dyadic cost exceeds the
  optimal fixed cost and never exceeds
  1.5 times that cost.

These tests evaluate site counts. They
do not run the large fixed schedules
or the sector elimination search.
Aim for seconds to a minute per program
on one CPU.
