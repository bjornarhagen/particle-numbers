# 335 · Can a camera that never moves read the whole count?

[333](../333-coins/) predicted exact recovery given the
exact frequency. With the same hidden radius it found
that a bounded number of noisy angles cannot even retain
an advantage in a growing two-list test. How many more
looks do we need to read **every count** reliably?

## Predictions

Use the same movie and random radius

    angle = nx − t νₙ(R) + error   modulo one,
    νₙ(R) = 2R(√(R²+n²)−R),
    R = 1 + Σ_{j≥1} eⱼ 4^(−j),

where the eⱼ are independent fair zero or one digits.
Use one radius for the whole experiment, independent
of the count n. Promise only 2≤n≤M with M≥3. The
observer knows M and the radius law and can use an
independent private seed. Each angular error is uniform
on [−ε,ε], independent of all other errors, n, R and
the seed. All choices and decisions are measurable and
use only this public information, the seed and earlier
reports. Times and positions are exact. Score success
for each n over the radius draw and all randomness.

* At **x=0 only**, predict O(log M) looks suffice for
  any fixed success probability below one and any
  fixed 0<ε<1/2. All times can be chosen in advance
  and bounded by a polynomial in M.
* With even arbitrary positions, times, stopping and
  feedback, predict a matching lower bound in order
  for the expected number of looks at any fixed
  positive success probability.
* For a control replace the radius law by a uniform
  draw on the same interval [1,4/3]. At x=0 predict
  even the exact frequency leaves the best average
  success for uniform counts asymptotic to 4 log M/M.
  Allowing free positions should restore a logarithmic
  cost for either law.

For frequency bins the [old bound](../333-coins/PLAN.md#discard-at-least-one-descendant)
discards at least one branch every h digits. At
neighboring large counts h grows with the range,
and its bound can call for order √M (log M)² bits.
A serious alternative is that the same cost in looks
is unavoidable with a camera fixed at the origin.

## A constraint on paired coin sequences

At depth b use the 2^b radius intervals left by keeping
the first b digits and allowing every possible tail.
Each has length l_b=4^(−b)/3 and mass 2^(−b). Distinct
intervals at depth j are separated by at least 2l_j.
Use a frequency interval of width

    w = 4^(−b)/100

containing the true frequency. Return the smallest
candidate count in 2,…,M whose possible frequency
intervals at depth b meet it. The intervals are the
images of the radius intervals by the corresponding
increasing functions ν. A mistake at n requires some
m<n and a match between a source interval for n and
a target interval for m. A match means radii r,s in
these intervals such that

    |νₙ(r)−νₘ(s)|≤w.

Set d=(n−m)/m. By the [stretching proof of 333](../333-coins/PLAN.md#matching-a-larger-count-to-a-smaller-one-stretches-the-radius),
g(r) defined by νₘ(g(r))=νₙ(r) satisfies

    |g(r)−s|≤5w/4,      1+d < g′ < 19/10.

The derivative bounds hold between any two matches.
On this region g is defined throughout and g/r>n/m.
We can assume d<1 since otherwise no match is possible.

Consider any source prefix of length j≤b. All matches
from its descendants have target radii in **one**
depth-j interval. Indeed the distance between two such
target radii is at most

    (19/10)l_j+5w/2 < 2l_j.

Now suppose matches come from **both** children of a
source prefix. For j+1≤b the two radii are at least
2l_{j+1} apart, hence the corresponding target radii
in the same order differ by more than

    2l_{j+1}−5w/2 > l_{j+1}.

Thus the two target children must also be different,
in the same order. With both branches present the
next digit of the target always equals the next digit
of the source.

### Count the forced digits

View each matching source prefix of depth b as a leaf
of a binary tree. Its target prefix is unique by the
first inequality. Write the word of b digit differences,
target minus source, using −1,0,1. Every nonzero digit
requires that just **one** of the two source branches
can lead to a match.

Choose an integer k in 1,…,b. There are at most
2^(b−k) matching leaves with at least k nonzero digits.
Indeed start at the root of the surviving tree if
nonempty. Follow a fair coin when both branches survive
and the only option otherwise. Each such leaf then has
probability at least 2^(−b+k) in this walk.

The leaves with fewer than k nonzero differences have
at most

    L(b,k) = Σ_{j=0}^{k−1} binom(b,j) 2^j

possible words. For a fixed word the difference s−r
is fixed up to ±l_b. Thus g(r)−r lies in an interval
of length at most 2l_b+5w/2 < 4^(−b). Its derivative
exceeds d. The possible r therefore lie in an interval
of length at most 4^(−b)/d. Put q equal to the least
nonnegative integer with 4^q≥1/d. If q≤b this last
interval can meet at most two half-open cells of
length 4^(q−b). Each such cell contains at most 2^q
source intervals at depth b by the digit rule. If q>b
the same bound on their number holds trivially.

Consequently the fraction of matching source intervals
is at most

    2^(−k) + 2^(1+q−b) L(b,k).                              (1)

For k=⌈b/6⌉ we have L(b,k)≤10^(b/6)(1+2/10)^b
by inserting 10^(−j) in each term. This is at most
2^(5b/6) since 10(6/5)^6<32. Also 2^(q+1)≤4/√d.
Hence the matching fraction is at most
(1+4/√d)2^(−b/6), also valid when d≥1 since then
there are no matches.

Sum over smaller counts using

    Σ_{m=2}^{n−1} √(m/(n−m)) ≤ √n Σ_{j=1}^n 1/√j ≤ 2n.

The total risk at each n≤M is bounded by **9M 2^(−b/6)**.
The same bound applies to any frequency estimate giving
an interval of width w containing the truth, even if this
interval depends on the count and the radius. If the
interval can miss, add the probability of a miss.
For 0<δ<1 take

    b = 6 ⌈log₂(18M/δ)⌉.

This assigns δ/2 to the risk from the radius and leaves
δ/2 for frequency measurement. The precision uses
O(log(M/δ)) bits. The bound concerns possible mistakes
and can be quite loose.

## Can noisy angles deliver this precision?

At x=0 negate each report. Its ideal angle in turns is
tν for the unknown frequency ν in [0,4M].

### Double the time

For ε<1/6 start at t₀=1/(8M). Lift the first report to
[−ε,1/2+ε]. This interval has length below one and
contains the true noisy reading before wrapping. At
every next step double the time. Lift the new report to
the value nearest twice the previous lifted report.
The correct lift is within 3ε<1/2. This is deterministic
for every allowed error sequence. Stop at the first
time t with 2ε/t≤w. The lifted angle divided by t gives
the needed interval when padded by ±ε/t. This takes
O(log(M/δ)) shots. We require exact timings.

### Random times even for a nearly full turn of noise

For any 0<ε<1/2 put g=1/2−ε, T=8/w and h=g/(4T).
Take independent uniform times in [0,T]. Use candidate
frequencies 0,h,2h,… through ⌈4M/h⌉ h. Keep a candidate
f if every negated report is within ε+g/4 of tf modulo
one. A grid point within h of ν always passes because
Th=g/4.

For |f−ν|≥w/2, condition on one angular error. The
relative phase t(f−ν) ranges uniformly over an interval
of length at least four. Complete laps starting from
one end cover at least 3/4 of it. On each lap a fraction
1−2(ε+g/4)=3g/2 rejects this candidate. Thus each shot
rejects it with probability at least g. For J shots
the risk of any such survivor is bounded by

    (1+⌈4M/h⌉)(1−g)^J.                                      (2)

Take enough shots to put (2) at most δ/2. Center the
interval of width w on the first survivor. This works
for every ν except with the stated probability over
the experiment. Again O_ε(log(M/δ)) looks suffice. Both
methods keep times O((M/δ)^12) since w=4^(−b)/100.
We have not minimized that exponent. The claims count
looks only. Checking the grid and all the radius
prefixes by enumeration can be very expensive.

## Lower bounds for any program

Take uniform counts 2,…,M. Let p>0 be the success
probability averaged over those counts, τ the number
of reports and c=1/(2ε). With a cap J the joint density
of the padded reports given a count and seed is bounded
above by c^J. Even at fixed radius each conditional
density is bounded by c given the preceding reports.
Since only one answer can be correct for each history,

    p ≤ c^J/(M−1).

For finite expected cost use a comparison experiment
with the same rule and seed but independent uniform
angles. On success paths stopping at j for count n the
true probability at fixed n is bounded by c^j times
the comparison probability of stopping there and
answering n. Divide by c^j, sum over n,j and divide by
M−1. The comparison experiment need not always stop.

    E[1_success c^(−τ)] ≤ 1/(M−1).

By convexity conditional on success,

    Eτ ≥ p E[τ | success] ≥ p log((M−1)p)/log c.

This lower bound permits all positions and times,
including random settings and feedback. For ε=1/2
all reports are uniform so p≤1/(M−1) directly.

## Compare the cost with a uniform radius

Change only the law of R to uniform on [1,4/3]. When
x=0 even infinitely many angular readings can tell us
at most what is available from exact ν. Given ν one
can simulate them all. Use the same uniform counts
2,…,M as for the lower bound.

For frequency V and candidate n with V in its allowed
range, the radius required and the density are

    rₙ(V) = V/[2√(n²−V)],
    fₙ(V) = 3(2n²−V)/[4(n²−V)^(3/2)].

This follows by differentiating as in [329](../329-radius/).
At any fixed V the density decreases in n among the
possible counts. Thus the best rule returns the smallest
possible count. Both frequency endpoints increase strictly
with n. For n>2 this rule is correct above the upper
endpoint V=ν_{n−1}(4/3) of the previous count, and
otherwise a smaller count fits. Endpoint ties have
probability zero. Thus for this rule the probability
of success given n is p₂=1 or, for n>2,

    pₙ = 3(4/3 − max(1,rₙ(V)))
       = min(1,4[1−√(1−(2n−1)/(n²−V))]).

Since V=O(n), this gives pₙ=4/n+O(1/n²). Averaging
from 2 to M proves the predicted **4 log M/M** leading
behavior. This average bounds any common guarantee at
x=0 for the uniform radius.

Give the observer free choice of position for either
radius law. Choose independent uniform positions at
time zero. Keep the counts whose predicted angles fit
within ε on every shot. The truth always fits. For a
wrong count the difference in predicted angles makes
a nonzero integer number of complete laps as position
varies. The survival probability per look is exactly
2ε. Thus J looks leave risk at most (M−2)(2ε)^J per
input by summing over the wrong counts.

## Challenges before scoring

Use standard Python with integer and rational bounds
in `precision.py` and independently in `check.py`. No
input tables or new pilot. The tests share some count
pairs with 333. There the depths were even, and we
have seen the overlap results through depth 16.

### Are differences really forced?

For b=3,7,11,15 take n=m+1 for

    m=4,31,63,64,65,95,127,255,511,1023,4095,16383,65535.

Add (n,m)=(68,64),(80,64),(528,511),(1169,1023).
Use all 2^b intervals at each count. Test every match
under the closed tolerance rule. Make one row in
`branches.csv` per (n,m,b). Save in order

* n,m,b and q from (1),
* total matching source prefixes and count with at least
  k=⌈b/6⌉ nonzero differences,
* number of distinct difference words among the others,
  and the largest multiplicity of any word among **all**
  matches (zero if none),
* the smallest minimizing threshold t and the minimum
  right side of (1) over t=1,…,b in place of k, without
  clipping to one,
* the [333 bound](../333-coins/PLAN.md#discard-at-least-one-descendant)
  (1), using the least h with 4^h≥4n/(n−m).

Require the total to obey both bounds as a fraction,
the two groups at k to obey their individual counting
bounds, and each difference word to occur at most
2^(q+1) times. The target must be unique at each
surviving prefix and the next digit must agree whenever
both choices survive. The driver uses the exact endpoint
comparison from 333 and tests the order and length of
the common prefix between adjacent source words and
their targets. These lengths agree because every split
is shared. The checker uses separate root bounds with
inner and outer comparisons as in 333. Verify each
prefix directly by grouping the pairs.

Predict at b=15 that the optimized digit bound beats
the 333 bound in every row. Also predict some word
repeats at this depth, that both groups at k are
nonempty in at least one row and that some matches
survive in each adjacent pair at m≥1023. These are
finite comparisons of the proofs. Matching intervals
might still be distinguished by the actual reports.

### What does a 99% guarantee cost?

Use δ=1/100, M=8,16,32,64,128,256,512,1024, and
ε=1/8,1/4,7/16. For each pair save in `shots.csv`

* M, ε and the chosen b=6⌈log₂(18M/δ)⌉,
* the least b under the old bound with
  (M−2)(1−2^(−h))^floor(b/h)≤δ/2, 4^h≥4M with h least,
* the least integer cap J permitted by (2ε)^J ≤
  1/[(1−δ)(M−1)] from the general lower bound,
* the least sufficient J by the uniform position bound
  with risk ≤δ,
* the number of looks given by doubling, counting the
  initial look, only at ε=1/8 (blank otherwise),
* the least J making (2) at most δ/2,
* the optimal average accuracy with the exact frequency
  for a uniform radius, rounded down in billionths.

Require each integer minimal under its stated rule,
the sufficient caps at least the necessary cap and all
rows using the same M to agree where ε does not enter.
Check 10(6/5)^6<32, the error allocations and the
3ε lift condition. On the four pairs of endpoint errors
±ε on consecutive looks also try the nearest-lift rule
directly. Compare the correct new lift with both adjacent
wrong lifts, translating the ideal new angle to zero.
Require success throughout at 1/8 and a strictly closer
wrong lift on at least one pair at each larger width.
These tests concern a guarantee for every allowed error.

The driver may double an integer search limit then
bisect. The checker must verify the inequalities by
clearing powers and denominators. For the density
control use inverse radius bounds from integer square
roots. Independently bisect on the radius using the
exact endpoint comparison with zero tolerance. Use at
least 80 bits after the binary point for square roots
and the radius search, allowing exact comparisons when
the endpoints touch. Enclose the whole sum before
checking the billionth.

Predict a strictly smaller b than the old guarantee at
M≥128 and that doubling takes fewer looks than (2) at
every tested M where it applies. Predict the uniform
radius score strictly decreases on this grid, falls
below 25% at M=64 and below 3% at M=1024.

Keep each miss separate. A straddled threshold or a
disagreement leaves the affected result open. The
tests compare guaranteed budgets, numerical intervals
and local steps of the proof. No finite comparison
establishes the general bounds or tests a physical
sensor.
