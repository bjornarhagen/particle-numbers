# 416 · Can a perfect prime answer come early?

[397](../397-splits/) found that a
certain decision about a prime label
can take about as many binary readings
as finding the entire hidden count.
But that was a worst case. For another
label [413](../413-shellgame/) needs
only three readings on average in
the limit. Can we often stop early
for primes as well?

We predict a difference between the
two possible answers. **Every path
that says prime with certainty** needs
nearly the full number of readings.
On the full list the average over all
counts can be much smaller. Screening
changes even the order of that average.

## Instrument and predictions

Keep one pure count n in [N,2N) for
integer N. The full list uses all
counts there. The screened list removes
multiples of primes through
z=⌊√(10 log₂ N)⌋, as in 397. All prime
labels are supplied. The question is
only how many observations the observer
needs for the label of the unknown input.

At real position x in laps and reference
t in turns, each sign s uses fresh
randomness with probability

    [1+s cos(2π(nx−t))]/2.

Allow an independent private seed,
arbitrary precision, unrestricted
processing and settings chosen from
earlier signs. Stop with the correct
label after finitely many readings with
probability one on each promised count.
Write T for this random cost. One can
fix almost any seed and retain these
guarantees on **all** promised counts,
since the list is finite. A possible
path then means a finite answer string
having positive probability at the
specified count.

Let L=log N with natural logarithms
unless marked. Write π(y) for the
number of primes through y, and let
r be zero on the full list and π(z)
after screening. As N grows we predict

1. On every possible path ending with
   a prime decision,

       T ≥ log₂ N − r − log₂ L − log₂ log L − O(1).         (1)

   This is asymptotically sharp in
   the leading term. On every input
   we can always finish in ⌈log₂ N⌉
   signs by [396](../396-capacity/).
   Since r=O(√L/log L), this pins
   even the smallest possible cost
   on primes to leading order. The
   same is true of the least conditional
   average given prime.
2. Over a uniform count in the promised
   list the minimum mean cost has order

       L/log L    on the full list,
       L          after screening.                         (2)

   These orders apply also to the best
   conditional averages given composite
   while still requiring certainty for
   **both** labels. Order means upper
   and lower bounds up to constant
   factors. Take infima if needed.

We give different arguments for these
claims. The proof of (1) needs only
elementary estimates. For the lower
bounds in (2) we use a theorem on prime
counts in arithmetic progressions
without a conjectured gap for real zeros.
Neither result estimates the cost of
preparing the lists.

## A necessary test for each positive path

Write e(x)=exp(2πix). As in [413](../413-shellgame/PLAN.md#a-matrix-of-shifted-counts),
at a fixed path with d answers the
probability is the squared magnitude of

    P(n)=∏ᵢ ([1+sᵢ e(nxᵢ−tᵢ)]/2).

In particular it is positive exactly
when no factor vanishes. From a path
that says prime at n₀ build

    F(n)=P(n) ∏_{p removed} (1−e(n/p)).

Here the extra factors run over the r
primes of the screen only. They are
for the proof, with no additional
measurements. Then F(n₀)≠0 but F
vanishes on **every composite** in the
full interval, since even one wrongly
labeled possible path violates certainty.

Put b=d+r, D=2^b. We claim

    π(min(N−1,⌊N/D⌋)) ≤ b.                                 (3)

Fix any prime p in that count. The
interval contains at least D consecutive
multiples of p. Each is composite since
p<N. Expand F on multiples n=pk as a
sum of at most D exponentials in k.
After combining terms with equal bases
each term is a constant times w^k with
w nonzero and all bases distinct. The
first as many zero equations as there
are terms give an invertible Vandermonde
matrix, since its determinant is a
product of base differences times the
starting powers. Thus

    F(pk)=0 for every integer k.                           (4)

We must still charge different primes
to **different** factors. Every factor
has an empty zero set, one isolated zero,
or zeros on one residue class u modulo
q≥2. Indeed two integer zeros force a
rational position, and then the reduced
denominator gives the spacing. A factor
identically zero is impossible at n₀.

For each such q let q′ be its largest
divisor coprime to p. By the Chinese
remainder theorem there are infinitely
many multiples of p equal to n₀ modulo
all q′ at once. Choose one avoiding
the finitely many isolated zeros. By
(4) some periodic factor vanishes there.
Its u satisfies

    u ≡ n₀ modulo q′,        u ≢ n₀ modulo q.

In particular p divides q. A single
factor cannot serve two different
primes. The least common multiple of
the two corresponding q′ would be q,
forcing u≡n₀ modulo q. This proves (3).

If b≥log₂ N there is nothing further
to show for (1). Otherwise b=O(L) and
(3) forces N/2^b=O(L log L). Indeed
π(y) is at least a positive constant
times y/log y for large y by [380](../380-grids/PLAN.md#how-many-counts-survive-a-longer-screen).
For example, with A(t) there and a
sufficiently large fixed H, the estimate
A(t)=log t+O(1) gives A(y)−A(y/H)≥1.
Each summand is at most H(log y)/y.
Apply this at y=C L log L with C
sufficiently large. This gives (1)
by taking logarithms.

## The cost on composite counts

We will prove that for some constants
c,κ>0 any possible path through a
count *surviving the screen through*
y=κL needs more than cL readings,
for either label. Here N is sufficiently
large, so y>z and the prime direction
already follows from (1). The rest of
the proof deals with paths that say
composite.

### The needed estimate on primes

We use [Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/2108.10878v2#page=1)
and [their (1.2), (1.5), (1.7)](https://arxiv.org/pdf/2108.10878v2#page=2),
as in [393](../393-gaps/PLAN.md#a-simpler-first-bound).
Here we spell out the change for moduli
allowed to be small **fixed powers** of N.

For a reduced residue a modulo Q≥2
let U(Q,a) be the sum of log p over
primes p in [N,2N) in that residue.
Write φ(Q) for the number of reduced
residues. For some sufficiently small
absolute γ>0 and all large N, uniformly
for Q≤N^γ,

    1/2 ≤ U(Q,a) / [λ(Q,a) N/φ(Q)] ≤ 3/2,                (5)
    λ(Q,a) ≥ c₀ Q^(−1/2)

with some absolute c₀>0. For each Q
the multiplier is identically one, or
it has the form

    λ(Q,a)=1−b_Q χ_Q(a)

where χ_Q is one real character modulo
Q and 0≤b_Q<1 independent of a.

Indeed take x=2N−1, h=N. Their
multiplier has the displayed form
by its integral definition. The lower
bound follows from (1.2) with exponent
1/2 and (1.7) even in the presence
of the exceptional real zero.
Fix ε=1/100 in their theorem. For
γ sufficiently small, the main term
is at least c₀ N^(1−3γ/2), eventually
exceeding x^(32/37+ε). The denominator
in their exponential error is at most
γ log N + o(log N), since x/h≤2.
Thus with their constants fixed we can
take γ so small that the relative error
is below 1/2 for all large N. We do
not require that error to tend to zero
at fixed γ.

Suppose a is a reduced residue modulo
W, and p is a prime outside W with
Wp≤N^γ. Among the primes counted in
U(W,a), the fraction **by log weight**
in any specified residue modulo p is
at most

    6/(p−1).                                               (6)

The zero residue gives none, since
p<N. For the others apply (5) directly
to all p−1 extensions modulo Wp.
The multiplier is either constant
on these extensions or has average
one there and maximum at most two.
Indeed the character factors over
the two coprime parts by the Chinese
remainder theorem. If the component
on p is nontrivial it takes both
signs equally often by multiplication
by a unit where its value is −1.
Thus (6) follows by summing the lower
bound in (5) and comparing with its
upper bound on any one extension.
There is no need to relate exceptional
zeros for different moduli.

### Keep a residue clear of the early eliminations

Suppose a composite decision at count
n₀ survives through d≤cL readings,
with n₀ in the stronger screen. This
means every factor along that path is
nonzero at n₀, but their zeros cover
all primes in the interval. Those
primes belong to both promises.

There are at most d sets to avoid.
Keep singletons separately. Enlarge
each periodic class to a single residue
modulo some prime power p^a that still
misses n₀. Such a power exists since
otherwise the original congruence
would hold at n₀ by the Chinese
remainder theorem. Let d_p count
the enlarged classes assigned to p.

For each p≤y we can choose a unit
class modulo p^j avoiding all its
assigned classes, with

    1≤j≤2+d_p/(p−1).                                       (7)

Here a unit is a residue nonzero
modulo p. Follow n₀ down the tree of
residues modulo successive powers
of p. At level one there are p−2
other unit residues. At each later
level there are p−1 other children
of the previous residue of n₀. If
one of these other branches meets
no assigned class, it works. Each
assigned class can meet only one
such branch since it misses n₀.
Through level

    J=2+⌊d_p/(p−1)⌋

there are J(p−1)−1>d_p other
branches. This proves (7), including
p=2 and classes specified by very
high powers.

Combine these choices into one reduced
residue a with modulus W. Then

    log W ≤ 2 Σ_{p≤y} log p + Σ_{p≤y} d_p log p/(p−1)
          ≤ C y + d

for an absolute C by [380](../380-grids/PLAN.md#how-many-counts-survive-a-longer-screen)
and log p≤p−1. Take κ so small that
Cκ<γ/8, then 0<c<min(γ/8,κ/48).
Now W≤N^(γ/4). Our available prime
weight U(W,a) is at least
c₀ N/(2 W^(3/2)) by (5).

For each remaining assigned class
at y<p≤N^(γ/2), its reduction modulo
p excludes at most a fraction
6/(p−1)≤12/y by (6). Together they
exclude at most 12d/y<1/4.
For larger p there are at most

    N/(W N^(γ/2))+1

counts in the intersection, by
coprimality. This also covers isolated
zeros. Multiplying by d log(2N)
gives o(U(W,a)), since W≤N^(γ/4).
All other constraints have already
been avoided. Some prime remains
possible, a contradiction.

### Average cost

By [380's screen count](../380-grids/PLAN.md#how-many-counts-survive-a-longer-screen),
the proportion passing the stronger
screen is asymptotic to a positive
constant divided by log y. The same
argument there covers y=κL, since
the number of terms in the truncated
inclusion and exclusion is still
N^o(1). Among those passing the usual
screen the fraction tends to

    lim (log z)/(log y) = 1/2.

The prime proportion in the full
interval is O(1/L), negligible in
these comparisons. Thus the same
estimates hold when conditioning on
composite under either promise.
Multiplying by the lower bound cL
on all these paths proves the lower
orders in (2).

After screening the bit rule already
gives the matching order. On the full
list try this two-stage adaptive rule.

1. Take Q=⌊L^(1/5)⌋. Use the fixed
   list x=1/q, t=j/q for every
   q=2,…,Q and j=0,…,q−1. Repeat
   each setting ⌈Q² log Q⌉ times.
   Keep all counts on the full list
   giving positive probability to
   this history. Stop if their labels
   all agree.
2. Otherwise finish with at most
   ⌈log₂ N⌉ new signs using the
   adaptive bit rule. Return the
   supplied label.

The true count is retained almost
surely, so the answer is certain.
Consider a residue j differing from
the true one at a given q. The chance
of a minus at its setting is

    sin²(π(n−j)/q) ≥ 4/q² ≥ 4/Q²

by concavity of sine on [0,π/2].
That sign excludes every count in
the residue. The chance it never
appears at this setting is at most
Q^(−4). Hence with probability
1−O(Q^(−2)) all survivors agree
modulo every q on the list.

On this event, if the true count fails
the screen through Q, no prime on the
list can remain. Hence the probability
of needing the second stage is at most

    O(1/log Q) + O(Q^(−2)) = O(1/log L).

Here we applied the same screen count
from 380 at Q, using just the shorter
screen in the inclusion and exclusion.
This bound also holds conditional on
composite. The fixed list costs
O(Q⁴ log Q)=o(L/log L), and the second
stage adds O(L/log L) on average.
This proves the upper orders in (2).

## How short can a lucky path be?

Fix a promised target n. Call the
opposite counts those with the other
label. Let d(n) be the shortest possible
path to the correct answer at n, among
rules giving certainty on the whole
promise. Let f(n) be the same minimum
when each sign on that path is forced
at n.

Then d(n) is the smallest number of
classes

    m ≡ u modulo q,     2≤q≤N,    0≤u<q,    n ≢ u modulo q         (8)

that together contain all opposite
counts. Each sign on a possible path
excludes at most one such class. An
isolated zero or one hit from a longer
period can use q=N on this interval.
Conversely set x=1/q, t=u/q and take
the minus sign for each chosen class.
These settings can be fixed in advance.
If all give minus, announce the target
label. Otherwise use the adaptive bit
rule to finish with certainty.

At n this path has probability

    ∏ sin²(π(n−u)/q) > 0,                                     (9)

which can be tiny. A different target
can use a different rule. Averaging
these shortest lengths gives a lower
bound on the best mean cost. It does
not by itself give a rule achieving
that mean.

For f(n) the exact answer is simpler.
Count the distinct k such that an
opposite m has m−n divisible by 2^k
and no higher power of two. A sign
forced at n can exclude m only if
2(m−n)x is an odd integer. In that
case x is rational and its reduced
denominator has exactly k+1 factors
of two. Thus a single such setting
can serve only one k. Conversely
x=1/2^(k+1), t=nx forces plus at n
and minus for every such m. Use the
same fallback for other answers. In
this argument the original real
settings are allowed, including
denominators above N.

For a **single** rule valid and
deterministic at all targets use the
bits in increasing order of k. Skip
any bit that is already forced among
remaining candidates. Read each other
bit as in 396 and stop as soon as all
remaining labels agree. For its cost
g(n) we have

    d(n) ≤ f(n) ≤ g(n) ≤ ⌈log₂ N⌉.                            (10)

The distinctions in (10) matter.
At N=16 on the full list with target
17, the opposite counts include 16,
27, 21 and 25, with differences
having four different k. Yet the
three classes of residue zero modulo
2, 3 and 5 cover all opposite counts
and miss 17. Thus d(17)≤3<4=f(17).

### What changes if every sign must be forced?

Suppose each sign has to be forced
at **every** target still possible
at its node. Then g is optimal at
each count individually. Indeed let
k be the lowest bit that varies in
the remaining set. If all signs agree
we learn nothing. Otherwise 2(m−n)x
is integral for every pair, and odd
for some pair. Thus x is rational.
Integrality for a pair differing
first at bit k shows its denominator
in lowest terms has at most k+1
factors of two. Oddness for some
pair requires at least k+1. With
exactly k+1 factors, opposite signs
occur precisely for pairs differing
at bit k. This leaves only the split
taken by the bit rule whenever both
labels remain. Apply the argument
at every node, fixing the seed first.

By (5), at an odd composite n and
every k≥1 with 2^(k+1)≤N^γ, there
is a prime in the interval congruent
to n+2^k modulo 2^(k+1). The residue
is odd, so (5) gives positive weight.
This prime belongs to both promises.
Hence even f(n) is at least a positive
constant times L. Odd composites make
up nearly half the full list and
nearly all the screened list. Thus
the best mean with all signs forced
has order **L on either list**.
Comparison with (2) shows that on
the full list allowing random answers
saves a factor of order log L, even
though the final decision must be
certain in both models.

## Finite controls before scoring

Use standard Python on one CPU, no
external inputs. In increasing order
take

    N = 16,17,23,24,25,27,31,32,33,47,48,49,63,64,65.

At each N take the full promise first
then the screened one. Use z=0 on
the full list and the exact threshold
on the other, i.e. the largest j with
2^(j²)≤N¹⁰. Both calculations use
the supplied prime labels through 129.
The driver uses the small literal list
and the checker verifies it independently
against the complement of products
of integers at least two. Do all this
once before considering any target.
We score signs for the label only.

For every promised n compute d, f
and g exactly. Require (10) and, on
prime inputs, (3) at the measured d.
Use B for the least nonnegative d
passing (3), calculated independently
of the path search. Guard promises
with only one label. All three costs
are then zero at every target.

Save two tables with exact integers
or reduced fractions, writing whole
numbers without a denominator.

### depths.csv

One row per promise, 30 rows in all.

    N screen z count primes B
    p_min p_max p_mean c_min c_max c_mean
    mean forced bits p_gap c_gap

Use screen 0 or 1, total promised
size and number of primes, then B.
Give the minimum, maximum and mean
of d for primes and for composites
separately. Give the means of d, f
and g on the whole promise. Use p_gap
and c_gap for the numbers of primes
and composites with d<f. Use zeros
for empty groups. All means weight
each member equally.

### witnesses.csv

Use the least prime n attaining p_min.
Save one shortest path from (8) for
that target with all minus signs,
in order of use. Sets tied for size
can give different witnesses. One
row per step, grouped in promise order.

    N screen target depth step q u left certain

Give the target n and its d(n).
Number the steps from one. Record
the number of promised counts left
after all exclusions through that
step. Use certain=1 if the answer
string so far has probability one
at the target, and 0 otherwise.
This tests q even with n−u congruent
to q/2 on **each** step so far.
Require strictly fewer candidates
after each sign and the prime label
for all final survivors.

At depth zero save one row at step
zero with q=u=0, the promised size
left and certain=1. Skip the promise
here if it has no prime.

### Independent routes

The driver makes masks on the
opposite counts directly from (8).
Keep the earliest (q,u) in increasing
order for any equal mask and discard
strict subsets. Use increasing depth
from zero, branching on an uncovered
count with fewest choices, ties to
the least count. Try the masks that
cover it in decreasing number of new
hits, ties by increasing (q,u). Save
the first solution. Compute f from
differences and g by splitting the
whole promise into a tree.

The checker uses only prime powers
through N. Indeed any class in (8)
can be enlarged to one of those
missing n, as in the proof above.
Use the first separating power of
each prime for each opposite count.
In a recursion for the minimum on a
remaining set, select the largest
remaining count and minimize over
its classes, keeping only maximal
intersections with the remaining set.
The checker can start with g as an
upper bound. For f count distinct
bit positions of first disagreement
via binary exclusive-or, and for g
follow the possible counts at each
target by successively doubling the
modulus. Check the saved settings
directly on the original promises,
with the independently established
optimum, target and step counts.
Any shortest valid witness suffices
for the check.

Both may cache subproblems, prune
when the sum of the largest available
coverage sizes is insufficient and
use the equivalent question of whether
a given budget suffices. Each target
uses at most 65 bits in a mask, depth
at most seven. After taking maximal
classes a single count gives at most
18 choices, one per prime through 65.
Cap each search at one million distinct
states per target, a state being a
remaining set and budget, or just a
remaining set for direct minimization.
Keep any cap hit or disagreement as
unresolved. The checker always repeats
both tables' tests. Use `--details`
for extra reporting.

### Forecasts

Keep any arithmetic miss. Predict
both searches finish below their
caps and every list contains primes.
Also predict

* on the full list at N=64, p_min=5,
  strictly above B, with p_gap>0
  and a saved path with final
  certain=0,
* at every full N, c_min=1,
  p_mean>c_mean and mean<bits,
* after screening, only primes for
  N through 24 and for 31 through
  49 in the menu. For the other
  screened lists, predict exactly
  one composite, p_min=p_max=1
  and c_mean>p_mean.

The last contrast tests the effect
of a small promise where only one
count needs excluding for a prime
answer. These finite controls do
not determine the constants in (2).
