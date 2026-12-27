# 356 · How much does the block tell the camera?

[352](../352-powers/) gave the camera a range. It could
not recognize all squares with a fixed number of simple
brightness comparisons. [353](../353-root/) also gave
away the index of one of about N^(1/4) equal blocks.
Then one comparison sufficed. Could a much smaller hint
work, such as one of log N blocks?

We predict a boundary **between fewer than any power
of N and a fixed positive power of N**. It applies to
squares and all other fixed integer powers from two up.
The number of lights can depend on the chosen power of N.
There is no single positive fraction of the digits that
every camera needs.

## Test and information budget

Use the balanced lists of [352](../352-powers/PLAN.md#a-fair-test-with-two-close-counts).
Fix an integer r≥2. Put K=N^(1/r). Let M be any positive
integer depending on N with M=o(K) and divisible eventually
by every fixed positive integer. Draw k uniformly from
the integers with N≤k^r and k^r+M<2N. Toss a fair coin
to choose the hidden count n=k^r or n=k^r+M. The latter
is strictly between successive powers for large N.
There are H∼(2^(1/r)−1)K eligible roots.

Use [the sign tests of 352](../352-powers/PLAN.md#allowed-comparisons).
Each sign can compare a bounded number of ordinary movie
angles or polynomial angles using a real trigonometric
polynomial of bounded degree. Use fixed degree limits also
on the polynomial angles. Allow arbitrary coefficients
and positions, all positive radii, exact ties and waiting
times up to N^a in absolute value for fixed a≥0.
Use measurable choices based on the known range and
lists, previous answers and an independent private seed.

Add a **location question**. The camera can partition
[N,2N) into B≥2 contiguous intervals with integer
endpoints and learn which contains n. Charge log₂ B bits
for that question, irrespective of the interval lengths
or which answer occurs. This is a menu size cost. It
need not equal the average code length for the answer.
Add the charges on the actual path. Allow new partitions
after earlier lights or location answers, even with a
different B. Each chosen partition must cover the range
before its answer is known. Nothing else about n is
supplied.

We make three claims.

1. With a bounded expected number of sign tests under
   each list and expected location cost o(log N) under
   each, the best accuracy tends to 50%. This includes
   one free index with B=N^o(1), such as B=⌈log₂ N⌉.
   In fact to sustain a fixed positive advantage with
   bounded expected signs, the expected location cost
   must be Ω(log N) on **each** list.
2. For each fixed 0<ε<1, a single question with
   B=⌈N^ε⌉ nearly equal intervals and one sign test of
   fixed size depending on ε and r suffice to recognize
   **every** r-th power among all counts in the range
   for all sufficiently large N.
3. Without a location hint one can achieve the second
   result with ε log₂ N+O(1) sign tests, with the same
   dependence of their size on ε and r. The first
   claim gives no matching lower bound on growing
   numbers of adaptive sign tests.

All asymptotic claims allow N to run through any sequence
tending to infinity. Claim 1 holds along every allowed
sequence of cameras and schedules. When taking the best
score at each N, fix the camera size and expected sign
count bounds and a common o(log N) upper bound function
on the expected location cost first. A positive lower
bound on a ratio to log N can depend on the fixed camera
limits and the desired advantage.

## First isolate an interval

Consider any integer interval [X,X+W) inside the range
with relative length

    δ=W/N,       1/δ=N^o(1).

Here N^o(1) means bounded above by N^c eventually for
every fixed c>0. Restrict k to those roots for which
**both** counts belong to this interval. Use the same
uniform choice of root under the two labels. We will
show that the gap in probability of any event determined
by a fixed bounded number of signs tends to zero along
every such sequence of intervals and settings. The
settings may depend on the interval. For now no further
location questions are asked.

The interval of roots has length comparable to Kδ by
the derivative of the root, since W≫M. This remains
true of the number of available roots in any one fixed
residue class modulo q, with constants depending on q.
We use this fact both for averaging and for the passage
to signs.

### A large mean on a shorter interval

Write e(u)=exp(2πiu). Consider a fixed integer combination
Θ(n) of the angles. It is convenient to include all
settings that might be used on a finite decision tree,
even ones on different branches. Use [the basis of
352](../352-powers/PLAN.md#a-useful-basis-for-all-radii)
with an even d≥a+2 at least as large as all allowed
polynomial degrees. Recall

    Θ(n)=P(n)+V(n/N),       V(y)=Σ c_i B_i(y),      deg P≤d.

The B_i are divided differences of √(1+s(y²−1))
in s∈[0,1], using all distinct radii in this list.
The polynomial P is unrestricted. For A=max |c_i|
(zero for an empty sum), 352 proves A=O(N^(a+2)).
If A>0, V/A has a subsequence converging with derivatives
of all fixed orders near [1,2]. For the limiting function
f, the derivative of order rd+1 of f(v^r) is not
identically zero. This holds even for colliding parameters
and parameters tending to the endpoints.

On either list write n=k^r+Δ, with Δ=0 or M. Suppose
the magnitude of the mean of e(Θ(n)) over our roots
in a fixed residue class modulo q stays above a fixed
positive number. We claim that on a subsequence there
is a polynomial R with integer coefficients of degree
at most d and an integer Q≥1 such that

    Q=O(1),   osc_{X≤n≤X+W} (Θ(n)−R(n)/Q) = O(1).           (1)

Here osc is the maximum minus the minimum on the **real**
interval, including the parts between sampled powers.
The numerator may change with the index. There is no
bound on the constant term or on individual coefficients
of R. It suffices for the claim to hold on a subsequence
because we will separate bounded costs from costs tending
to infinity.

### Look for one derivative that survives

Pass to a subsequence with δ convergent. We first
show that for some fixed integer J≥rd+1 we have

    A δ^J = O(1).                                            (2)

If A is bounded this is immediate. Otherwise pass to
A→∞, with the compact limit above. In v=k/K put

    f_N(v)=V(v^r+Δ/N)/A,       v₀=((X−Δ)/N)^(1/r).

Take v₀ converging to v★. The functions f_N converge
with their derivatives to f(v^r). If δ→0, some derivative
of the limit of order J≥rd+1 is nonzero **at v★**.
Otherwise analyticity would make the derivative of
order rd+1 identically zero. If δ has positive limit
use J=rd+1 directly.

Suppose A δ^J tends to infinity along a further
subsequence. Work in x=(v−v₀)/δ, whose interval has
length comparable to one and mesh q/(Kδ). The term
outside P in Θ is a large multiple of a function,

    A δ^J g_N(x),       g_N(x)=δ^(−J) f_N(v₀+δx).

We have A δ^J=o((Kδ)^J) since A=O(N^(a+2)) and
J≥rd+1. The J-th and (J+1)-st derivatives of g_N
are bounded. When δ→0 the J-th derivative tends
uniformly to the nonzero value chosen above. For
positive limiting δ it converges to a nonzero analytic
function, bounded away from zero off arbitrarily small
fixed neighborhoods of its finitely many zeroes on
the limiting interval.

Now [the differencing argument of 352](../352-powers/PLAN.md#rule-out-a-growing-nonpolynomial-term)
applies with order J, length scale Kδ and amplitude
A δ^J. Only those two derivatives are needed. Indeed
J−1 differences leave P(k^r+Δ) constant. The first
two derivatives of the remaining differenced phase
integrate the J-th and (J+1)-st derivatives over the
shift box. The same choice of shifts as in 352 makes
the first derivative large away from the exceptional
neighborhoods, while keeping both derivatives o(Kδ).
The Riemann sum and integration by parts then contradict
the large mean, exactly as there. This proves (2).

### Recover a rational polynomial in the count

Taylor expand V(v^r+Δ/N) about v₀ through order J−1.
Call this polynomial T(v). Its coefficients in ordinary
powers of v are O(A), since v₀ is bounded and each
basis function has bounded derivatives. On the real
interval corresponding to X≤n≤X+W the remainder has
size O(Aδ^J) and v derivative O(Aδ^(J−1)). It therefore
has bounded variation. These estimates also hold for
bounded A without taking a normalized limit.

Summation by parts gives a prefix of our progression
of length comparable to Kδ where

    e(P(k^r+Δ)+T(k/K))

still has mean bounded away from zero in magnitude.
Use [the ordinary polynomial estimate of 350](../350-signs/PLAN.md#when-a-mean-stays-large)
in the index i starting at one, k=b+qi. It gives a
rational polynomial of bounded common denominator
whose coefficient errors in degrees j≥1 are
O((Kδ)^(−j)). Thus the error polynomial has bounded
oscillation on the **whole** real interval, because
|i|=O(Kδ) throughout. This includes the possible
extra root lengths from extending either list to the
whole interval in n, since M=o(W).

We must convert the rational polynomial in i to
one in n, despite the short interval. Substituting
i=(k−b)/q keeps a bounded common denominator. Since
b=O(K), the coefficient errors at k^j for j≥1 become

    O(δ^(1−J) K^(−j)).

For j above rd or not divisible by r, the original
coefficient comes solely from T and is
O(δ^(−J) K^(−j)) by (2). Both bounds are o(1), since
1/δ=N^o(1). Thus the corresponding bounded-denominator
rational coefficient is **exactly zero** eventually.
What remains is a rational polynomial of degree at
most d in k^r=n−Δ. This is a polynomial in n of the
same bounded denominator since Δ is an integer.
Putting back the exact Taylor remainder proves (1).

### Return to exact comparisons

As in [352](../352-powers/PLAN.md#from-averages-to-exact-signs),
choose a sequence of intervals and tests with an event
gap bounded away from zero, if possible. For each
integer row giving Θ use the smallest positive integer
bounding both Q and the oscillation in (1). Pass to a
diagonal subsequence on which each cost stays bounded or
tends to infinity. The bounded rows form a subgroup by
addition of rational approximations. If a nonzero
multiple of a row has bounded cost so does the row,
by division. Use a basis of this subgroup as the
initial rows of a fixed integer matrix with integer
inverse as in [350](../350-signs/PLAN.md#separate-the-angles-that-can-stay-close).

Put z=(n−X)/W. For those initial rows take a common
fixed denominator Q in (1). Work on one residue of k
modulo Q. The rational polynomial parts then agree
modulo one on both lists since Q divides M eventually.
Subtract them and add back their values modulo one
on the residue. Subtracting integers to reduce the
values at z=0 makes the resulting functions bounded
on [0,1] by (1). These are exact polynomials plus
sums of square roots of positive quadratics in z,
with bounded degrees and counts. Both lists use the
same functions.

Each residue has limiting probability 1/Q. Within
one residue the variable z has the same limiting
distribution on both lists. To see this, pass to
X/N→c and δ→δ₀. The difference M/W tends to zero.
At the first label the proportion through z=t in
[0,1] is

    [(X/N+δt)^(1/r)−(X/N)^(1/r)]
    / [(X/N+δ)^(1/r)−(X/N)^(1/r)] + o(1),

by counting the roots, using Kδ→∞. At δ₀=0 this
tends to t. Otherwise substitute the limits. In
both cases the limit has bounded density.

Call the remaining transformed angles w. For every
fixed nonzero frequency in w, even multiplying by
e(λz) for fixed real λ, its exponential has vanishing
mean. Otherwise (1) on a subsequence would give
bounded cost there, since λz has bounded oscillation.
That contradicts divergence of the cost for this row.
Hence the law of (z,w) approaches the product of
the stated z law and uniform measure on the remaining
circles, using the same continuous tests as in 352.

Now [350's argument for signs](../350-signs/PLAN.md#keep-a-tiny-brightness-difference-honest)
applies directly. The exact functions are bounded
and have the required algebraic form. Coefficient
ratios admit a bounded number of cuts at each fixed
mesh. The common limiting law has no atoms in z to
charge moving cut points. The sublevel estimates
are weighted by the limiting probabilities of the
pieces, summing to one. This contradicts the fixed
event gap and proves the interval assertion.

## Let the camera ask where to look

First cap the total location cost by b_N=o(log N)
and the sign count by a fixed m. Truncate before
either bound would be exceeded, retaining a flag.
At a fixed seed the whole decision tree has at most
3^m 2^b_N leaves. Indeed if each branch at each node
were chosen uniformly the probability of reaching
each leaf would be at least 3^(−m) 2^(−b_N). Include
unreachable branches as immediate stops if needed.
Every question costs at least one bit or one sign,
so the tree has finite depth.

Take the common refinement using the cut points of
**all** location questions on this tree. It has
J=N^o(1) intervals. The sum of the numbers of cuts
is at most the number of leaves minus one, by summing
the child count minus one over internal nodes. On a
given refined interval every location answer is
fixed at the node where it could be requested.
Only a tree of depth at most m in the signs remains.

At most J−1 pairs are split by a cut, because
the intervals [k^r,k^r+M] are disjoint for large N.
Discard these pairs. Also discard all intervals
shorter than N/(J log N). They contain at most
O(K/log N+J) powers in total by the derivative bound
for the root and rounding endpoints. These losses
are o(H). On every remaining interval the preceding
proof applies to its intact pairs. The errors are
uniform, since otherwise a worst sequence of such
intervals would contradict that proof. Both labels
have exactly the same weight on each intact set.
Thus averaging over intervals and seeds gives o(1)
gap for any event in the truncated observations,
including the flag.

### Expected costs

Suppose even one label has expected location cost
o(log N) on a subsequence. On that subsequence take
b_N=o(log N) large enough that this label exceeds it
with probability o(1). For expectation E_N take
b_N=√((1+E_N) log N). With sign expectation
bounded by C the flag probability there is at most
C/m+o(1) by Markov's inequality. On the other label
it is at most C/m+o(1) by the truncated comparison.
Thus the original decision probabilities differ by
at most 2C/m+o(1). Letting m grow after N proves
claim 1, including the separate lower bounds by
contradiction. With equal priors the advantage over
guessing is half the probability of deciding power
under the first label minus half that probability
under the second.

## How a larger hint helps

Choose a fixed positive integer l so 1/(2l+2)<ε.
Split into ⌈N^ε⌉ nearly equal blocks. Each is contained
in a window about its midpoint X with half-width
o(X^(1−1/(2l+2))). By [354](../354-quadrature/PLAN.md#how-close-must-the-root-be)
l movies and a reference give one exact brightness
comparison recognizing every power in such a window
for sufficiently large N. Its times are O(X^(1/r−2)),
and the product of l unit arrows is an allowed fixed
trigonometric expression. This proves claim 2.

Alternatively at launch use position 1/(4N). As n
runs from N to 2N−1 the angle in turns stays in
[1/4,1/2), where its cosine in turns strictly
decreases. A brightness threshold can split the range
at any chosen count. Binary search among the blocks
takes at most ⌈log₂ ⌈N^ε⌉⌉ tests, proving claim 3.
The same search for n itself would take ⌈log₂ N⌉.
Neither argument makes a bounded number of prior
signs suffice.

## How good is the hint alone?

With no lights at all, take one partition into B
intervals, 1≤B≤2H. Allow the cuts to use both lists
in advance. We claim the exact best accuracy is

    1/2 + ⌊B/2⌋/(2H).                                      (3)

The labels alternate on their sorted support. The
difference of the two list counts in an interval is
therefore −1, 0 or 1. The differences sum to zero,
so at most ⌊B/2⌋ intervals favor powers. Starting from
the decision shifted everywhere, each favorable
interval earns one more correct answer out of 2H.
Isolate each of the first B−1 supported counts in
its own interval to attain the bound. A different
upper bound for any specified partition is 1/2 plus
the number of split pairs divided by 2H. Intact pairs
always give one right and one wrong answer.

## A one-movie challenge between the two scales

For squares use exactly the settings of [353](../353-root/PLAN.md#the-square-case-in-one-identity),
even on blocks wider than those guaranteed there.
Split at N+⌊iN/B⌋. In each block let X be its inclusive
left endpoint, y=n/X and s=√y. The test says square
if ‖Φ‖≤1/(8√X), in turns, where

    Φ=√X [1+y−√((1+y²)/2)],
    Φ−√n=√X (s−1)^4 / [2(1+s²−s+√((1+s⁴)/2))].

The error increases with y≥1, as shown by the curvature
bound in 353. Uniformly over all blocks when B→∞,

    8√X (Φ−√n) = (n−X)^4/(8 X³) · (1+O(1/B)).              (4)

Indeed s−1=(y−1)/(s+1) and all other factors in the
denominator stay within O(1/B) of their values at one.

Suppose N^(1/8)≤B=o(N^(1/4)). There is no wraparound
to the next whole turn for large N on either of the
paired lists. In fact n−X<N/B and the displayed
identity gives

    0≤Φ−√n≤√N/(64 B^4)≤1/64.

Also √(k²+M)−k=o(1). For the shifted count the root
alone is already at least 1/(2√(2N)) above k since
M≥1. Thus all shifted counts are rejected. For the
powers, (4) gives a yes interval from X of length

    (8^(1/4)+o(1)) X^(3/4),

strictly inside each block at its far end. This holds
uniformly even in the last block, so removing the final
M counts does not affect that interval. The number of
squares in it is (8^(1/4)/2+o(1)) X^(1/4) by taking
square roots and allowing for rounding. Summing over
blocks by a Riemann sum and dividing by H gives the
fraction of true squares accepted,

    (C+o(1)) B/N^(1/4),
    C = 8^(1/4) · 2(2^(5/4)−1) / [5(√2−1)].

Accuracy is one half plus half this fraction. This
calculation concerns the single prescribed camera.
For B growing only logarithmically the no-wrap bound
can eventually fail. Claim 1 still applies then.

## Finite tests before scoring

Use standard Python with integers and fractions. No
pilots or input tables. Take r=2, K=2^j for j=8,12,16,20
and N=K². As in 352 choose M=b! with b largest such
that (b!)²≤K. Check the root endpoints and separation
of the two lists. Use the following five schedules,
keeping both rows if two schedules coincide.

| Schedule | Number B of blocks |
| --- | ---: |
| three | 3 |
| log | 2j |
| eighth | 2^(j/4) |
| quarter | 2^(j/2) |
| support | 2H |

### How many pairs split?

In [split.csv](split.csv) save j,N,M,H, schedule, B,
the number of pairs split by the equal or nearly
equal partition, the best accuracy from that index
alone and the optimum (3) over arbitrary cuts.
Use exact fractions.

The driver places each pair in blocks and counts
the more numerous label in each block. Also count
the correct decisions on the construction attaining
(3). The checker counts each label through each
boundary by integer square roots. Just before a
boundary the cumulative excess of powers over
shifted counts is one for a split and zero otherwise.
Check that every block is wider than M so no split
is counted twice. The sum of positive changes of
this excess gives the improvement in correct counts
over H. Compare the constructed optimum to (3).

Require all scores between 1/2 and 1, the equal
partition score at most (3) and at most the bound
from split pairs. At each j predict that the log
schedule gives exactly 50% on equal blocks, and
that even the support schedule on equal blocks
scores below 55% despite a 100% optimum for chosen
cuts. The pairs occupy only a small fraction of
the gaps between successive squares.

### How much of a block still works?

Use the log, eighth and quarter schedules. For each
hidden count supply its actual equal-partition block
and apply the displayed movie rule. In [scales.csv](scales.csv)
save j, schedule, B,H, the number of accepted squares
and accepted shifts, balanced accuracy and
8√X (Φ−√n) at the last count of the first block,
in billionths rounded to nearest with ties upward.
This last count need not be on either list. It
tests the drift in units of the angular threshold.

All three schedules on these ranges have B≥N^(1/8).
Check that the drift bound 1/64 plus M/(2K) is below
1/2. Thus the nearest integer to the measured angle
on either list is k. The driver checks each case by
comparing

    8(X+n)±1     with     √(32(X²+n²)) + √(64 k² X).

Use signs and squaring twice, including equality.
For the first block endpoint replace k² by n in
the radical sum to bound the drift. The checker
uses the fourth-power identity and outward root
bounds to locate the last count in each block with
drift at most one threshold by binary search, then
counts squares directly through that endpoint. It
checks the rejection of all shifted counts by the
no-wrap and minimum displacement bounds. The k in
the driver's comparison is used only to verify the
angle against the known label. The camera itself
uses a brightness threshold, with no input k.

Require zero accepted shifts, accuracy strictly above
50% and perfect decisions on the quarter schedule.
On both other schedules predict at each j≥16 that
the first block endpoint exceeds one threshold and
the actual fraction of squares accepted is within
10% of C B/N^(1/4). These finite ranges meet the
no-wrap condition even on the log schedule. Use
unrounded comparisons with rigorous root bounds.

Compare every field and both row counts (20 splits
and 12 movie tests). Count a tie as a miss for a
strict prediction. Report all misses and leave tests
affected by disagreement or inconclusive bounds
unresolved. The finite controls illustrate the
mechanisms. They cannot rule out all other cameras.
