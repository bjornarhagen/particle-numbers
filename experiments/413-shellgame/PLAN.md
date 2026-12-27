# 413 · Is the three-dimensional shell empty?

Pick one hidden integer n uniformly from
1 through N=2^m. Is there an integer point
on the sphere of squared radius n? For
example 6 has (1,1,2), while 7 has none.
How many binary readings reveal which
kind of shell we have?

## Predictions

As in [396](../396-capacity/), choose
position x in laps and reference t in
turns. A reading gives one sign s with

    Pr(s | n,x,t) = [1+s v cos(2π(nx−t))]/2.

Use independent fresh randomness, the
same n and fixed visibility 0<v≤1.
Allow arbitrary real positions and
references, arbitrary processing and
independent private randomness. Fixed
settings are chosen before seeing any
answers. Adaptive settings and stopping
can use the whole history.

Take m≥3 and put K=⌊(m−1)/2⌋.
At v=1, for **certainty** predict

* the minimum fixed cap is 4K−1,
* the minimum adaptive cap is 2K+1,
* the obvious adaptive rule costs
  3−5·4^(−K) on average,
* the best adaptive average tends to
  **three**, even allowing unlimited
  time on rare inputs and settings
  giving partly random answers.

We do not claim an exact finite minimum
of the average over arbitrary settings.
At v<1 certainty with almost sure finite
stopping is impossible.

For a **small chance of error**, with
a hard cap d, predict that any fixed
accuracy short of certainty is attainable
at fixed positive v with a bounded number
of readings independent of m, even with
fixed settings. The cost for error at
most ε is of order log(1/ε) as ε tends
to zero with the range large enough.
We give explicit constants, leaving
the sharp exponent open. These are
average errors under the stated prior.

## Read the low bits

Use Legendre's three-square theorem as
stated in [Cochrane, Theorem 13.6.1, p. 122](https://www.math.ksu.edu/~cochrane/m706/m706s19/m706s19notes.pdf#page=122).
The notes prove only the easy direction.
The shell is empty exactly for

    n=4^i(8b+7),   i,b nonnegative integers.                (1)

Indeed a sum of three squares divisible
by four must use three even numbers, and
no three squares sum to seven modulo
eight. We use the theorem for the converse.
There are K possible layers i=0,…,K−1
and their probabilities are 1/(8·4^i).

At v=1, given n≡r modulo 2^j, use

    x=1/2^(j+1),     t=rx.

Plus retains r and minus adds 2^j
modulo 2^(j+1). Start at j=0, r=0.
Take the following steps.

1. Read parity.
2. For odd n, check if n is 3 modulo
   four. If so, check whether it is
   7 modulo eight. Only 7 gives empty.
3. For even n and m<5 return filled.
   Otherwise read the next bit. At
   2 modulo four return filled. At
   0 modulo four start again with
   n/4 and m−2, rescaling the positions
   to read the new count.

The minimum fixed and adaptive caps
follow from [396's mixed splits](../396-capacity/PLAN.md#certainty-for-any-labels).
Group counts by their low bits and
split on the next bit whenever both
labels remain. The total number of these
splits gives the fixed cap and the most
on one path gives the adaptive cap.
For K=1 there are three on one path.
Every extra layer adds four splits in
total, two on the longest path. The
average for the rule starts at 7/4
and goes from A to 9/4+A/4, giving
the formula above.

With a cap d, return filled if time
runs out. Then at full visibility the
error is

    (4^(−a)−4^(−K))/6,
    a=min(K,max(0,⌊(d−1)/2⌋)).                             (2)

Indeed an empty count in layer i takes
2i+3 signs. For large enough m, finding
successive layers therefore beats down
the error by a factor four every two
readings, with no gain on alternate
readings. The same rule at any d needs
at most 2d fixed readings by asking
every possible question in advance
through that depth. There are at most
two live groups at each depth. Below
we test whether some settings can beat
(2) in small examples.

## What prevents a shortcut on average?

We need more than the adversary for
the longest path in 396. Even a very
long path might have tiny probability.
Write T for the stopping time of any
rule giving certainty. It is enough to
consider each deterministic tree after
fixing its random seed. Almost every seed
gives certainty for every count since
there are only finitely many counts.
For a bound at depth d extend each early
stop through d with unused readings.

At v<1 both signs have positive probability
at every node, so any decision at finite
depth is possible for both labels. This
proves impossibility there. Also each
lower bound at v=1 on error or cost
holds at lower visibility, since flipping
each v=1 sign independently with probability
(1−v)/2 simulates that instrument.

### A matrix of shifted counts

For any path of length d at full
visibility its probability at n equals
|P(n)|² where

    P(n)=∏ᵢ ([1+sᵢ exp(2πi(nxᵢ−tᵢ))]/2).                 (3)

The product uses one factor, including
the division by two, for each reading.
The path determines all its settings,
even with feedback. Expanding gives
at most D=2^d exponentials in n.

Take any finite set H of L distinct
integer shifts and a center n₀ keeping
the counts below in range. Form the
complex matrix with entries

    M_ab=P(n₀+a−b),     a,b in H.

Every exponential gives a matrix of
rank at most one by separating a,b.
Thus the rank is at most D. The trace
is L P(n₀). Cauchy–Schwarz gives

    Σ_{a,b} |P(n₀+a−b)|² ≥ (L²/D)|P(n₀)|².                (4)

Indeed the trace is the matrix inner
product with the orthogonal projection
onto the column space, whose sum of
squared entry magnitudes equals the
rank. This uses no assumption that the
frequencies are on a grid. In particular
there is no neglect of destructive
interference on a finite interval.

### Hard counts exist after every fixed number of readings

Use both the original task A and task B
in which n is called empty when **2n**
is empty. Each has the same instrument
on 1,…,N. Task B arises after learning
that the original count is even and
dividing it by two. Its empty set is

    n=2·4^i(8b+7).

For task A set J=d+1 and take all
centers

    n₀=4^J (8b+7),       R=8·4^J

where R is their spacing. For task B
double both n₀ and R. In either case
put H equal to all numbers with J
base-four digits from {0,2} in A,
or {0,1} in B, including leading zeros.
There are 2D shifts. For distinct a,b
the exact power of two in a−b has
odd exponent in A, even in B. It comes
from the lowest differing digit, so
adding n₀ preserves that exponent.
Thus every off-diagonal count is filled.

At a center with room for all these
shifts **no path with positive probability
there can stop by d**. Otherwise that
path would declare empty. Its matrix
would be diagonal with nonzero constant
diagonal, of rank 2D>D. The same applies
if the path contains unused readings.

Now take H=0,…,R−1 instead. Use all
centers between R and N−R inclusive,
with N a multiple of R. Sum (4) over
paths still undecided after d and over
these centers. At each center their
probabilities sum to one. A given count
occurs on the left at most R times.
For each a there is just one possible
b modulo R, fixing the center. Using
at least N/R−2 centers gives

    Pr(T>d) ≥ (1−2R/N)/2^d                                (5)

for either task. For each fixed d
this has limit lower bound 2^(−d).
By itself that sums to two readings.
The next step accounts for the extra
one in the original task.

### When the first reading does not reveal parity

Call a reading perfect parity if the
two parities give opposite deterministic
signs. Assume N sufficiently large, say
N≥512. On a given answer, the counts
eliminated by one reading are a single
residue class modulo q if x is rational
of reduced denominator q and there is
any elimination. Indeed nx−t is fixed
modulo one for the impossible answer.
For irrational x at most one count is
eliminated. If q=1 the elimination of
every count means an impossible path,
which we disregard.

In task B, a possible first answer can
never establish empty, since the filled
counts include 1 and 2, and one proper
class cannot cover both. To establish
filled, one class must cover all empty
counts. Those include 14,30 and 56.
Their differences have greatest common
divisor two. Hence only perfect parity
can stop after one. Without it, T>1
always. Compared with (5) this adds
1/2 to the limiting mean lower bound.

For task A even two possible readings
cannot establish empty. Indeed the
filled counts have proportion at least
5/6 by (1). Two residue classes with
denominators at least three or singletons
cover at most 2N/3+2. If one class is
a parity, the other must cover at least
the pair 1,3 or the pair 2,4, so must
cover the entire other parity. The
path is then impossible.

To establish filled one has to eliminate
all empty counts, already impossible in
one reading since 7,15,28 have differences
of greatest common divisor one. With two
readings one eliminated class must cover
**all** counts 7 modulo eight.
Otherwise on that progression each set
removes at most one in two positions
and if either removes at most one in
three, or only one position, the two
cannot suffice. Thus both must remove
alternate positions. This requires
q/gcd(q,8)=2, hence q=16 for both.
Those two odd classes leave 28.

The class covering 7 modulo eight has
q=2,4 or 8 and covers no evens. The
other must cover 28,60,112, hence has
q=2 or 4 and removes 0 modulo q. These
are all the required covers.

Without perfect parity at the first
reading, at most one depth-two path
can therefore be terminal. At q=4 the
only useful first eliminations are 3
or 0 modulo four. At q=8 only 7 modulo
eight works. The opposite sign shifts
the eliminated class by q/2, never
giving another useful first elimination.
For the second reading one prescribed
parity of empty counts must be removed
in full, possible on at most one sign.

That terminal path has probability 1/4.
Each cosine averages to zero and so
does their product by the full periods
two, four or eight if the denominators
differ. With both denominators four,
one eliminates the class 3 and the other
0 modulo four. Where one cosine is
nonzero the other vanishes. Thus without
perfect parity

    Pr(T>1)=1,      Pr(T>2)≥3/4.

These add 1/2 each to (5). In particular
the two lower bounds on the limiting
average without perfect parity are
three for A and 5/2 for B. To pass to
the limit use E T=Σ_{d≥0} Pr(T>d),
first summing any fixed finite number
of terms, then letting that number grow.

### What happens if the first sign reveals parity?

In task A the odd branch after rescaling
is the uniform test of a single residue
modulo four. Its optimum average cost is
3/2. Indeed filled counts have proportion
3/4 so no possible first sign proves
empty. A sign proving filled must exclude
the entire target residue, requiring
denominator two or four and giving
probability 1/2. Both signs cannot prove
filled. The bit rule attains the bound.
The even branch is task B on half the
range. In B only the even branch requires
work and that is A on half the range.
Affine changes of the hidden integer
simply rescale x and translate t.

Let a,b be the lower limits over m of
the best averages for A,B. The preceding
alternatives and conditioning give

    a ≥ min(3, 7/4+b/2),
    b ≥ min(5/2, 1+a/2).

Here all bounds for nonparity first
settings are uniform over the settings.
Thus they hold for the infimum too.
Substitution gives a≥min(3,9/4+a/4),
hence a≥3. The rule above supplies the
matching upper limit, and similarly
b=5/2. In particular the uncertainty
in the intermediate signs gives no
limiting saving, even if used in
choosing later settings.

## How small can the error be at a fixed cap?

Return to task A. With D=2^d, take the
least positive integer k with 6^k≥2D.
Put B=16^k. Whenever N≥8B we predict
for **any** settings

    error ≥ 1/(8B).                                        (6)

Use all centers n₀=B(8b+7). They have
room for shifts of magnitude less than
B, and the resulting intervals for
different centers do not meet.

Use H consisting of the L=6^k numbers
with k base-sixteen digits in

    {0,3,6,8,11,14}.

Again every off-diagonal count in the
matrix is filled. At the lowest differing
digit, differences between different
residues modulo eight are ±3 or ±6
modulo eight. The first avoids 7, the
second gives exactly one factor of
two. Within a residue the difference
is ±8 modulo sixteen, hence has exactly
three factors of two. Each shared lower
digit contributes a factor of sixteen.
This improves the simple base-four
construction above.

Sum (4) over the paths declaring empty.
If their total probability at n₀ is p,
the diagonal contributes Lp. Thus the
off-diagonal sum of error probabilities
is at least

    L(L/D−1)p ≥ Lp.

A count is represented at most L times
for this center. Therefore the filled
counts around it have total error at
least p. Add 1−p at the center and
sum over centers. This proves (6), also
for randomized rules and any v by the
simulation above.

For large enough m this gives
Ω(2^(−4d/log₂ 6)) against the full
visibility upper bound O(2^(−d))
in (2). The two exponents differ.

### How much can larger shift sets buy?

Consider sets of shifts modulo 4^l such
that every nonzero difference stays
filled for **all** choices of the higher
digits in either direction. The precise
condition on each difference is

* its power of two has odd exponent, or
* that exponent is even and its odd part
  is fixed modulo eight at 3 or 5.

Indeed when even, the odd part must
avoid both 7 and −7 modulo eight.
With just two bits left it could be
one of either forbidden pair and its
translate by four, so this case needs
at least three bits.

Let S_l be the maximum size. We have
S₀=1, S₁=2, and for l≥2

    S_l=max(2 S_{l−1},6 S_{l−2}).                          (7)

If only one parity occurs, split by
residue modulo four and remove the
last two bits in each group. This
gives at most 2 S_{l−1}. If both
parities occur, every even residue
modulo eight must differ by ±3 from
every odd one. Those edges form a
cycle of length eight. A complete
bipartite subset with both parts
nonempty has at most three vertices
since all degrees are two and the
cycle has no four-cycle. Thus there
are at most six classes modulo sixteen.
Remove four low bits within each to
get the other bound. Both constructions
are realized using either {0,2} in
base four or the six digits above in
base sixteen, then any optimal set for
the remaining digits. Hence

    S_{2k}=6^k,         S_{2k+1}=2·6^k.

This optimality refers to the stated
shift condition only.

### Why a sparse amplitude by itself has limits

Here is an obstacle to improving the
argument using only the frequency
count in (3). Take B=16^k and use
e(x)=exp(2πix). Begin with f₀=1 on
the one-point group. On residues
modulo 16^j set

    f_j(y+16^(j−1)b)=f_{j−1}(y) [1−e(7b/16)]

for 0≤y<16^(j−1), 0≤b<16. Exactly
15^j values are nonzero. In its
expansion in e(r x/16^j) as a function
of residue x, all frequencies r are
either zero or in empty layers (1)
with membership determined by these
4j bits. The constant coefficient is
one. Indeed the first term repeats the
old function so multiplies its frequencies
by sixteen. The second term is e(7x/16^j)
times a function of y alone, giving
frequencies 7 modulo sixteen.

Consequently the function

    [Σ_{x=0}^{B−1} f_k(x) e(−nx/B)/B]
    · [Σ_{r=0}^7 e((n−7B)r/(8B))/8]

is one at n≡7B modulo 8B and zero at
**every filled count**. The first
bracket returns the coefficient at n
modulo B. The second kills multiples of
B outside the target class. Yet there
are at most 8·15^k exponentials here,
a vanishing fraction of B. Thus one
cannot insist on a constant times B
terms just from these vanishing conditions.
This example need not be a path of
the instrument.

### Bounded error at lower visibility

For any 0<v≤1 let q=1−v²/8.
Take an integer l≥1. With d fixed
readings we can achieve

    error ≤ 2^l q^d + 2^(−l).                              (8)

Independently draw each x uniformly
among multiples of 2^(−l) modulo one,
with t independently zero or a quarter
turn with equal chances. Guess the
most likely residue modulo 2^l from
all the signs, breaking ties to the
least residue. Use that guess for the
first l steps of the bit rule.

For two different residues let p,r be
their plus probabilities at a setting.
Their sign affinity

    √(pr)+√((1−p)(1−r))

is at most 1−(p−r)²/2 by Cauchy–Schwarz
applied to products of sums and differences
of square roots. Averaging (p−r)² over
t gives v²/4 times one minus the cosine
of the phase difference. That cosine
averages to zero over x. Thus expected
affinity is at most q.

On signs favoring the competitor or
tying, the true probability is bounded
by the geometric mean of the two.
Sum over such sequences and use the
product of affinities, then independence
of settings, to get at most q^d on
average. Sum over competitors. A correct
residue leaves only the error in (2)
at depth l, bounded by 2^(−l). This
proves (8), also for some deterministic
fixed list by averaging over all lists.

Taking l=⌈d log₂(1/q)/2⌉ for d≥1 gives
error at most 3q^(d/2). Together with
(6) this proves the claimed logarithmic
cost for fixed v. For example to use
the lower bound one can first fix d and
then take m≥3+4k as in (6).

## Finite checks before scoring

Use standard Python, integers and exact
sign decisions. No data inputs or random
choices. Keep all misses, including ties
on strict predictions. A failed control
or disagreement leaves the affected claim
open. The large-range limits and all-setting
bounds need separate proof review.

### Count the points and the necessary questions

In `costs.csv` take m=3,…,18 in order.
Record m, the number of empty shells,
the fixed cap, the adaptive cap, the
average cost of the bit rule and the
shift maximum S_m from (7). Give
rationals as reduced fractions with
no denominator for integers. Require
all the stated formulas at these sizes.

The driver builds the label list by
(1) and follows the bit rule on each
count. Count distinct pairs (depth,
residue at that depth) queried on
any path. The checker marks sums of
three integer squares by enumeration
with repetitions and zeros allowed.
Compare the entire label list to (1).
Independently build the binary tree
of low residues, collapsing pure
groups. Sum sizes of mixed groups
for total path length. At every m,
for d from zero through m, both
programs check (2) by counting actual
empty leaves beyond the cap.

Use the recurrence and closed form for
S_m separately. As controls, at l=1,2
the driver builds maximum sets by
extending legal increasing lists. The
checker tests all subsets. Use the
low-bit condition directly and a test
of all higher continuations through three
additional bits respectively. For k=1,2,3
check every ordered pair of distinct
shifts in the six-digit construction
at the center 7·16^k using the two
methods of labeling. These centers
and all tested neighboring counts
are below 2^18.

### Could a surprise be hiding in the random answers?

Take just N=32. Use settings

    x=c/2^j,      t=e x modulo 1/2

for all empty counts e=7,15,23,28,31.
Allow c=1 at j=1,…,5 and also c=3
at j=3,5. Identify duplicate settings.
Reducing the reference modulo half a
turn just exchanges sign names. This
gives 1,2,4,2,6 settings by j, fifteen
in total. This menu includes all the
bit questions needed for the label.
At the deeper questions some settings
give partly random answers to every
count in the other parity.

For v=1 then v=1/2, and d=0,…,4
in order within v, record ten rows
in `errors.csv`. Each gives v,d and
three error probabilities. Give (2)
at full visibility as a reference
for both menus, then the **best fixed**
and **best adaptive** probabilities
of error on these settings at the
given v, with repetition allowed.
Last give a separate minimum average
cost for certainty at v=1 under cap
**five**, using the same menu. Repeat
this one result on every row.

Each of those last three quantities
occupies eight columns, giving its
exact rational coefficients in order
on the basis

    1,h₁,…,h₇,    h_k=ζ^k+ζ^(−k),   ζ=exp(2πi/32).

Use reduced fractions as before.
Indeed ζ has minimal polynomial
X^16+1 by the power-of-two case of
the cyclotomic polynomials, or apply
Eisenstein at two after translating
by one. Multiplication by ζ^7 shows
the eight basis entries are independent
since the resulting polynomials have
distinct degrees at most fourteen.
To multiply use h₀=2, h₈=0, evenness,
h_{k+16}=−h_k and

    h_k h_l = h_{k+l}+h_{k−l}.

Write b=2/v. Each likelihood factor is

    (b+s h_r)/(2b),    r=32(nx−t) modulo 32.

For a signed history keep the two
likelihood sums over counts, one per
label, before dividing by 32. Use the
following recursions.

* At the error cap use the smaller sum.
  At an adaptive question minimize
  over settings the sum of the two
  continuation costs. Divide the root
  result by 32. A fixed test sums over
  answer strings for a single list of
  settings. Take the least such total
  over all lists up to permutation.
* For certainty use zero when either
  label sum is zero. Otherwise at the
  cap disallow the history. At earlier
  depths minimize as above, now adding
  the two current label sums to charge
  one reading on every surviving path.
  At depth five only the possible labels
  matter. Check this by intersecting
  sets of possible counts.

All settings visited on a path are
known. Products and future costs depend
only on the histogram of signed settings.
There are at most binom(34,4)=46,376
histograms through depth four per v,
and binom(34,5)=278,256 at depth five,
needed only for the certainty feasibility
checks at v=1. At d=4 there are 3,060
fixed lists up to order, with sixteen
answer strings per list.

The driver multiplies the likelihood
factors at each count in integer
polynomials modulo X^16+1, clearing
the common denominator. Use recursion
with stored results for adaptive costs
and direct answer strings for fixed
ones. To compare two basis expressions
test coefficient equality first.
Otherwise enclose the positive h_k
from h_k=√(2+h_{2k}) in order of
decreasing number of factors of two
in k. Use integer square roots and
outward rounding to multiples of
2^(−128), requiring strict decisions.

The checker expands each product as
a sum of at most 3^d terms before
summing over n. For example a term
ζ^(nA−B) contributes its sum over
one label, computable once per A,B
modulo 32. Work up from histories of
greatest length and group outcomes
of repeated fixed settings with
binomial multiplicities.

For exact sign comparisons in the
checker write an expression as
X+h_j Y, initially j=1, with X,Y
using only indices divisible by 2j.
This uses h_{(2r+1)j}=h_j h_{2rj}−h_{(2r−1)j}
for r≥1 to remove the higher odd
multiples. Take signs recursively in
the smaller basis with j doubled.
When X,Y have opposite signs compare
their contributions by the sign of
X²−(2+h_{2j})Y², accounting for the
sign of X. The recursion ends with
rational signs.

Require all fields, orders and headers
to agree. Check that more readings do
not increase either optimum error, that
the adaptive error is at most the fixed
one and at full visibility is at most
(2). Require the optimum mean for
certainty to be at most 43/16. Aim
for a few minutes per program on one
CPU.

### Menu forecasts

* At full visibility the second reading
  already beats (2), even for a fixed
  test. For example use x=1/4 then
  x=3/8, both with t=7x. Declare empty
  only on two pluses. Those occur with
  probability 1/4 overall by orthogonality,
  always on all four odd empty counts,
  and with positive probability on 28.
  Thus more than half of the counts
  weighted by this path are empty.
* Predict the adaptive optimum at full
  visibility matches (2) at d=3,4, and
  the optimum mean with certainty and
  cap five is exactly 43/16.
* At half visibility predict no gain
  over always guessing filled through
  d=3, then a strict gain at d=4 even
  without feedback.

These optimizations concern the given
fifteen settings only.
