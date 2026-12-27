# 380 · Can one average replace a precise angle?

[371](../371-frames/) lets a camera select
one place and time per look. Now collect the
launch arrows at many places at once. Combine
their projections into **one** number. The
camera receives only this number plus noise.
How many places and how much accuracy does
it take to beat guessing on growing lists?

## Device and prediction

As in [360](../360-marks/), toss a fair coin
to choose a uniform prime or uniform screened
composite in [N,2N). The screen removes the
multiples of every prime through
z=⌊√(10 log₂ N)⌋. Keep the same n for all
measurements. The score is the mean of the two
probabilities of a correct decision. Write
L=log N with natural logarithms unless marked.

A grid of size q≥1 takes the signed projection
of the unit arrow on its direction at zero,
at each of the q positions j/q laps for
j=0,…,q−1. Average the projections. A finite
geometric sum gives

    G_q(n)=Σ_{j=0}^{q−1} cos(2πnj/q)/q
          = 1 if q divides n, 0 otherwise.

All grids start at zero. At one look choose
a finite convex mixture with weights w_q≥0,
Σ w_q=1. Report only

    Σ w_q G_q(n) + U,        U uniform on [−η,η].

Fresh independent noise enters **after** the
average. No individual arrow or grid reading
is available. Allow measurable choices based
on N, both lists, previous reports and an
independent seed. Allow arbitrary computation
and exact settings. Taking several looks
requires new readings of the same launch
field or preparing the same launch again.

Fix nonnegative exponents before optimizing.
Use the following limits.

* The noise half-width is η=L^(−α)/4.
* Allow at most L^κ distinct grids per look
  and L^β distinct positions per look. Either
  or both caps may be absent. Count a shared
  position only once in a look.
* Allow at most L^γ looks. Also consider a cap
  of K L^γ on their **expected** number under
  each label, with fixed K≥1.

Define the exponent h by

    h = min(α+γ, κ+γ, β, (β+γ)/2).

Omit κ+γ for no grid cap and both terms
containing β for no position cap. For either
look budget predict limiting best score

    1/2            if h≤1/2,
    1−1/(4h)       if h>1/2.                                  (1)

Thus for a single look the relevant exponent
is the smallest of α, κ and β/2 among the
active constraints. With no caps on grids or
positions, a half-width 1/(4L) predicts 75%.
We allow any fixed exponents here, even h>1.
No estimate of prime counts by residue is
needed. The result concerns this restricted
method of averaging the launch field.

## How many counts survive a longer screen?

We give the elementary estimates because
the product of the grid sizes need not be
small compared with N. For real t≥2 write

    V(t)=∏_{p≤t} (1−1/p)

over primes. Then V(t)∼c/log t for some c>0.
Here are details sufficient for this ratio.
For an integer m≥1 the product of primes
in (m,2m] divides the central binomial
coefficient, at most 4^m. Summing on dyadic
intervals gives Σ_{p≤t} log p=O(t). Separating
primes at √t gives π(t)=O(t/log t).

In log(⌊t⌋!) each power p^k contributes
⌊t/p^k⌋ log p. The terms k≥2 contribute O(t)
in total by convergence of Σ_{m≥2} log m/m².
Dropping the floors for k=1 costs O(t) by
the dyadic estimate. Comparing log(⌊t⌋!)
with the integral of log x therefore gives

    A(t)=Σ_{p≤t} (log p)/p = log t + O(1).

Partial summation gives the reciprocal sum

    Σ_{p≤t} 1/p = A(t)/log t + ∫₂ᵗ A(x)/(x log² x) dx
                = log log t + constant + o(1).

The integral of the error converges. The
terms of degree two and higher in log V
also have a convergent sum, proving the claim.

For any fixed a>0 take t=max(z,L^a), or
just t=z. The fraction in [N,2N) surviving
the screen through t is

    V(t) + o(1/log L).                                         (2)

Indeed truncate inclusion and exclusion
through degree ⌊√L⌋ and one degree earlier.
This brackets the answer, since for a count
hitting r>0 primes the partial alternating
sum through degree k equals (−1)^k times the
binomial coefficient choosing k from r−1.
Each intersection probability equals the
reciprocal product plus an error at most 1/N.
The number of terms is at most
(1+t)^(⌊√L⌋+1)=N^o(1).
Replacing intersection probabilities with
the reciprocal products gives the same
brackets for independent hits of probabilities
1/p, hence brackets V(t). The gap there is
at most (Σ_{p≤t}1/p)^k/k! for k=⌊√L⌋,
which is o(1/log L).

All primes in our range pass both screens
for large N and their fraction is O(1/L).
Consequently among the screened composites
the fraction passing the longer screen is

    ρ(a)+o(1),       ρ(a)=min(1,1/(2a)).                     (3)

Use ρ(0)=1. In particular each such composite
list has size at least a constant times
N/log L for fixed a. Constants may depend on
the fixed exponents.

We will also use a lower bound of order N/L
on the prime list size. With B(x)=Σ_{p≤x} log p,
the same binomial estimate gives
B(x)≤x log 4+O(log² x). Indeed on each interval
(u/2,u] use m=⌊u/2⌋, allowing one extra integer
above 2m, and sum over u=x,x/2,…. In the other
direction the central coefficient at 2N is
at least 4^N/(2N+1). In its logarithm each
power p^k≤2N contributes either zero or log p
by the factorial formula. Powers with k≥2
cost O(√N log N), by charging each base
through √(2N) at most log(2N). The primes
in (2N/3,N] contribute zero. Thus

    N log 4 − O(√N log N) ≤ B(2N/3)+B(2N)−B(N).

The upper estimate on B(2N/3) leaves a
positive multiple of N, as needed.

## Why the remaining grids reveal little

Fix δ>0. Compare a uniform prime with a
uniform screened composite that also survives
through Y=L^(h+δ). For either label, every
grid with 1<q≤Y contributes zero. Grid one
contributes the known offset w₁, taken as
zero when it is absent. At q>Y we have

    Pr(G_q=1) ≤ O(log L/q) + O(L/N).                        (4)

There are at most N/q+1 multiples among N
consecutive integers. Use (2) for composites.
For primes the only possible hit is q=n.
This proves (4) even for q of order N or
larger, including choices tailored to the
two given lists.

### Charge only for the first difference

For expected counts truncate at
⌈L^(γ+δ/2)⌉ looks, giving an arbitrary answer
if cut off. The change in accuracy under the
original lists is O(K L^(−δ/2)) by Markov's
inequality. Use this same cap in the proof
for the hard budget. Pad shorter paths with
ignored readings of grid one.

Use a reference transcript with the same
independent seed but reports w₁+U at every
look. Its settings use its own earlier
reports. This transcript is independent of n.
At a step with matching previous reports
write S=Σ_{q>Y} w_q G_q(n). Couple the true
and reference reports to coincide except
with probability

    min(1,S/(2η)).

Indeed draw the reference report uniformly.
Keep the value on the overlap of the two
intervals and on the rest draw uniformly
from the new part of the shifted interval.
After any difference use fresh independent
reports. This gives the required true
conditional laws.

The probability of a first difference at
any specified step is bounded above by the
mean of this quantity evaluated along the
reference path. We can drop the indicator
of all previous matches since the quantity
is nonnegative. Now the reference settings
are independent of n and (4) applies even
to an adaptive observer. Use the bound below
corresponding to a term attaining h.

* For α+γ use S/(2η). The weights sum to at
  most one on these grids, giving a bound
  O(L^α(log L/Y+L/N)) per step.
* For κ+γ use the probability of any hit,
  at most O(L^κ(log L/Y+L/N)).
* For β there are no such grids because
  q positions are needed for a single grid.
* For (β+γ)/2 each grid q>Y uses φ(q)
  positions of reduced denominator exactly
  q, disjoint across q. Here φ(q) counts
  integers from 1 to q coprime to q. By
  inclusion and exclusion,
  φ(q)/q=∏_{p|q}(1−1/p)≥V(q). Since q≤L^β,
  the sum of q over these grids is at most
  O(L^β log L). Summing (4) using
  1/q≤q/Y² gives at most
  O(L^β(log L)²/Y²+L^(β+1)/N) per step.

In each case multiplying by the cap still
gives o(1). Thus both transcript laws agree
with the same reference law up to o(1) in
total variation. If the reference answers
prime with probability u, the two chances of
success in this comparison are u+o(1) and
1−u+o(1). Even granting perfect success on
all other composites, (3) gives a balanced
score at most 1−ρ(h+δ)/2+o(1). Take the
limit superior and send δ down to zero.

## Attain the bound in batches

For h≤1/2 a constant answer suffices.
Otherwise fix 1/2<a<h and use the grids
of prime size above z through L^a. Divide
them into batches of at most

    ⌊min(L^α, L^κ, L^(β−a))⌋

each, omitting absent caps. Each allowance
is at least one and the product of this
batch size with ⌊L^γ⌋ eventually exceeds
L^a, by the strict inequalities defining a.
Each batch fits the position cap even if
we pay separately for every position in
every grid. Use a single equal mixture per
nonempty batch. Any hit raises the mean by
at least L^(−α)=4η, including when α=0
and the batch uses a single grid.

Call composite if any reading exceeds η.
Primes always pass and precisely the
composites surviving through L^a pass.
By (3) the score tends to 1−ρ(a)/2.
Let a increase to h. This proves (1).

The construction uses at most L^a grids
and L^(2a) position uses in total. A mixing
weight at one site on a grid in a batch
of m is 1/(mq). The positions and these
weights are rational, with numerators and
denominators taking O(log L) bits apiece.
List the contributions separately at any
shared site. Exact rational placement is
an assumption. A position error of at most
ε laps can change a projection by up to
4πNε using the derivative bound, so
ε<η/(4πN) suffices to keep the extra
error below η. With that error use the
threshold 2η and the same 4η separation.
The accuracy of placement in this sufficient
condition can cost order log N bits.

## Small lists with fixed noise

Use N=128,256,1024,8192,65536 in order and
the same screened lists. Take the first eight
primes above z as grid sizes in increasing
order. They are all below N. In this section
all settings are chosen with both lists known.

For fixed mixtures indexed by i let s_i(n)
denote their signals before adding independent
uniform noise of half-width η. Prime signals
are zero. For each composite the probability
of still appearing in the prime box
[−η,η] on every read is

    ∏_i max(0,1−s_i(n)/(2η)).

Inside the box each composite's density is at
most the prime density. Outside it the prime
density vanishes. Thus a best rule calls
prime inside the box and composite outside.
The score is one minus half the average of
this product over screened composites. In
particular for one reading the score is

    1/2 + average min(1,s(n)/(2η))/2.                        (5)

### Spread out or read twice?

At η=1/8 use equal weights on each batch.
For every N compare the following rules.

1. Read the first four grids at once.
2. Read the best subset of four of the eight
   at once. Choose the smallest mask on ties,
   setting bit j for grid j, starting at zero.
3. Combine all eight in one reading.
4. Read that same mixture twice independently.
5. Read the first four together, then the
   last four together.

One grid hit in a batch of four gives
signal 1/4=2η. Touching noise intervals
overlap with probability zero. In a batch
of eight a single hit gives only half this
signal. Every pair of distinct prime grids
shares exactly the origin. Charge
1+Σ(q−1) distinct positions for a reading
of those grids, summing costs across readings.

Also give a separate observer the full
**noiseless** angle at the single position
1/p for the first grid size p, uncharged in
this comparison. This identifies the whole
remainder modulo p. Optimize its decisions
per remainder. It also bounds what could be
done with a noisy projection at any one
position j/p.

### Can unequal weights help?

Keep just the first five grids. For
η=1/3,1/4,1/5,1/6,1/8 in order use one
reading. Compare the best equal mixture
on any nonempty subset with the optimum
over all real convex weights.

Intersect the simplex Σ w_j=1, w_j≥0 with
all hyperplanes

    Σ_{j∈A} w_j = 2η

for nonempty proper subsets A of the five
indices, including subsets never hit on the
given lists. In each closed piece (5) is
affine. Indeed each hit subset contributes
either its linear part or its constant cap,
and both agree on the cut. A maximum occurs
at a vertex. Select the lexicographically
least vector of weights among all maximizing
vertices. For best equal subsets use the
least mask as above.

At each vertex four independent constraints
hold as equalities besides the sum. Otherwise
we could move along a line in both directions
while satisfying the active constraints and
all strict inequalities, contradicting the
vertex property. The 30 cuts and five zero
faces give at most 52,360 systems per η.
Keep only independent systems giving
nonnegative weights. Vertices can be reused
for every N.

## Evidence and forecasts before scoring

Use standard Python integers and fractions.
No pilots, sampling or input tables. The
driver crosses out multiples and builds a
histogram of hit subsets. For the plain
angle use per-remainder correct weight
max(Cu,Pv) out of 2PC with P primes, C
screened composites, u primes and v composites
on that remainder. Find vertices by eliminating
the fifth weight and evaluating determinants.

The checker tests each classroom label, sums
the overlap widths of the noise intervals
for each hit pattern and subtracts weighted
errors for the plain reading. Solve the
five simultaneous equations with exact row
elimination. Both methods may cache a
vertex's coordinates as affine functions
of 2η before testing feasibility. Use no
floating comparisons. The small tables need
fewer than 80,000 raw counts in total, with
at most 32 hit masks in the weight search.
Aim for seconds to tens of seconds per pass.

* In `batches.csv` save five rows with N,z,
  P,C, the eight grid sizes, composite counts
  with zero, one and at least two hits, the
  plain angle score and the best four-grid
  mask. Then save the score and total position
  cost of each rule 1 through 5 in order.
* In `weights.csv` save 25 rows by N then η.
  Save N,η, best equal mask, its score and
  position cost, the five chosen weights in
  order, their score and position cost.
  Charge for positive weights only.

Compare all fields, order and row counts.
Use integers and reduced fractions. Require
valid counts and costs, scores from 1/2
through one, and nonnegative weights summing
to one. Require the plain angle to do at
least as well as detection by the first
grid alone. Require rule 2 at least as good
as 1, rule 4 at least as good as 3, and 5
at least as good as all four other mixtures.
Require the unrestricted weight score to
reach at least the best equal subset score.
Check explicitly that the unrestricted score
cannot exceed the result of giving away every
hit on the five grids.

* At each N predict the first four beat
  the plain angle. Predict the best four
  strictly beat the first four at least once.
* At each N predict two readings of eight
  beat the single reading of eight, and the
  split into batches beats two repeats.
* Predict some strict gain by optimizing
  real weights over equal subsets. Separately
  predict no such gain when 1/(2η) is integral.

Keep all misses, including equality on a
strict forecast. Disagreement leaves the
affected result open. In the guide compare
the cost of a single mixture with the point
observation in 371. The limiting argument
and its assumptions require proof review.
