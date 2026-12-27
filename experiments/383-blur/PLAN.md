# 383 · When does a tiny blur erase a grid signal?

[380](../380-grids/) averages launch arrows
at exact positions. What if each site collects
light from a narrow region instead? Predict
a gradual loss across the list, even with
a blur much narrower than the gap between
neighboring sites on the grids we use.

## Instrument and prediction

Use [380's device and two lists](../380-grids/PLAN.md#device-and-prediction).
The class is equally likely to be prime or
screened composite. Within that class draw
a uniform n in [N,2N). Cross out multiples
of primes through z=⌊√(10 log₂ N)⌋. Other
logs are natural. Put L=log N and y=n/N.

Before combining sites, integrate each
projection against a Gaussian of standard
deviation σ laps centered at the intended
position and wrapped around the ring. This
is a deterministic spatial average. At
zero width take the original point value.
The chosen width is common to all sites
and all looks. Consider the fixed scale

    σ = c √(log L)/N,      c≥0,      D=2π²c².

The projection cos(2πnx) at each position
x is multiplied by

    B(y)=exp(−2π²σ²n²)=L^(−D y²).

Indeed if g is the unit normal density then
f(s)=∫ exp(isu)g(u) du satisfies f(0)=1
and f′(s)=−sf(s) by g′(u)=−ug(u) and
integration by parts. Use s=2πnσ. Wrapping
changes no phase for integer n.

Use anchored grids j/q for 0≤j<q and weights
w_q≥0 with finite support and sum one. The
entire report of a look is

    B(y) Σ w_q G_q(n) + U,    G_q(n)=1 if q divides n, else 0.

Use fresh independent uniform noise U on
[−η,η] with η=L^(−α)/4. Settings can use N,
both lists, all previous reports on the same
n and an independent seed. Require measurability.
No site or grid values or hints about n are
reported separately. Allow exact positioning
of the nominal centers.

Use at most L^κ grids and L^β distinct nominal
positions per look. Either cap may be absent.
Use at most L^γ looks, or at most K L^γ
in expectation under each label for fixed
K≥1. All exponents are fixed and nonnegative.
Define

    A=α+γ,          M=min(κ+γ,β,(β+γ)/2),
    H(y)=min(A−D y²,M),
    F(h)=1/2 if h≤1/2, else 1−1/(4h).

Drop terms of M for absent caps and take
M=∞ if neither cap applies. For either look
budget predict limiting best balanced score

    ∫₁² F(H(y)) dy.                                         (1)

This can be strictly between guessing and
the score at zero blur. If D≥A−1/2 then
even removing both hardware caps still
leaves the limit at 1/2. For γ=0 we predict
that one fixed mixture and one threshold
attain (1) with no reading of y.

## Account for the slowly changing brightness

Even grid one now gives some information
about y. To cover that possibility in the
upper bound, give the observer a block of
counts containing n. Divide [N,2N) into
⌈L^E⌉ consecutive blocks of nearly equal
integer lengths, with E>A+3 fixed. Let a
block start at y₀ in units of N, with length
W counts. Thus W∼N/L^E.

The prime count on every block is
(1+o(1))W/L uniformly. For example use
[Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/2108.10878v2#page=1)
with modulus two, the sole odd residue, x
the last integer in the block and interval
length W. There is no nonprincipal character
for this modulus. The multiplier in their
theorem is one. Use exponent margin 1/12,
since W exceeds x^(7/12+1/12) eventually.
Their denominator in the exponential is o(L)
as log(x/W)=O(log L). Divide the weighted
count by L+O(1). No uniform estimate across
growing moduli is needed.

The [elementary screen estimate of 380](../380-grids/PLAN.md#how-many-counts-survive-a-longer-screen)
also holds uniformly in these blocks. For
0≤a≤A+1, the same truncation has N^o(1)
terms, each with endpoint error at most
1/W. The product estimate is uniform for
t=max(z,L^a) because z tends to infinity.
The block's screened composite count is
(1+o(1)) W V(z), with V(z) the product of
1−1/p over primes through z. The fraction
also passing through L^a is

    ρ(a)+o(1),      ρ(a)=2(1−F(a)).

Each label therefore gives every block
probability (1+o(1)) W/N. We can average
the two conditional accuracies with equal
weights on each block, then weight blocks
by W/N, at a total cost of o(1).

## Upper bound on each block

Fix 0<δ<1 and truncate at ⌈L^(γ+δ/2)⌉ looks
as in 380. The expected cap costs o(1)
on the whole list by Markov's inequality.
We need no expected cap within a block.
For the comparison on this block use all
its primes and only those screened composites
also passing through

    Y=L^a,          a=max(0,H(y₀))+δ.

All grids with 1<q≤Y contribute zero.
For q>Y either of these conditional lists
gives

    Pr(G_q=1) ≤ O(log L/q + L/W),

by counting multiples and using the block
sizes above. On the prime list only q=n
can hit.

Use [the reference transcript of 380](../380-grids/PLAN.md#charge-only-for-the-first-difference)
with its first-grid term now w₁ B(y₀).
At each step, replacing w₁ B(y) by this
term costs O(L^(α−E) log L) in probability
of different reports, since |B′|≤4D log L
and shifting a uniform interval by s costs
at most |s|/(2η). Even after multiplication
by the cap this tends to zero.

Charge for the other grids along the reference
path, which is independent of n within the
block. The chance of a first difference per
look due to these terms is bounded by each
applicable expression below, up to constants.

* By the summed weights and B(y)≤B(y₀), use
  L^(α−D y₀²)(log L/Y+L/W).
* By the grid count, use L^κ(log L/Y+L/W).
* If β attains H(y₀) there is no grid q>Y.
  Otherwise the distinct-position bound of
  380 gives L^β(log L)²/Y²+L^(β+1)/W.

Use the expression for a term attaining
H(y₀). Even if H(y₀) is negative the exponent
a is at least H(y₀)+δ. After multiplying by
the cap we get o(1) uniformly. As in 380,
the comparison laws thus agree in total
variation up to o(1). Grant perfect answers
on all other composites. This bounds the
block score by F(a)+o(1). Sum over blocks
and send δ down to zero. Continuity of F
and H gives (1) as an upper bound.

## One reading without the block

Suppose γ=0. If H(1)≤1/2, guessing attains
the bound. Otherwise put u=min(α,M). Take
all prime grids z<p≤L^u. Their number is at
most L^u and the sum of their sizes is at
most L^(2u), fitting any active caps. Give
grid p weight proportional to

    2^(−⌈log₂ p⌉).

The sum of these unnormalized weights is
bounded above by a constant, by the
[reciprocal prime sum in 380](../380-grids/PLAN.md#how-many-counts-survive-a-longer-screen).
The product estimate there also gives a
positive sum eventually since u>1/2.
Thus each normalized weight is at least
a fixed positive constant times 1/p.
This distributes weight across scales in
one reading. Call composite above η and
prime otherwise. No prime is called composite.

On a block starting at y₀, fix

    a=max(0,H(y₀)−δ)

for any fixed δ>0. If a>1/2, a hit at
any prime p above z through L^a contributes
at least a constant times L^(−D y²−a).
This exceeds 2η uniformly for large N since
α−D y²−a≥δ−O(L^(−E)). The detection is
then certain. On all other blocks we can at
least count the correct prime answers.
The block estimates thus give a lower score
bound F(a)−o(1) with equal label weights.
Sum over the blocks, then send δ to zero.
The single mixture never needed the block.

## Several readings without feedback

Suppose γ>0. Fix δ>0. Take the finite mesh
of exponents a=1/2+jδ for positive integers j
with a<min(A,M). For each a use the prime
grids z<p≤L^a. Group them in batches of
size at most ⌊L^b⌋, filling each batch
before starting another, where

    b=min(a,κ,β−a)

with omitted terms as usual. Then b≥0.
Each batch fits the caps. A pass over these
grids takes at most O(L^(a−b)) readings.
Here a−b<γ by the strict inequalities
a<κ+γ and 2a<β+γ when those caps apply,
and γ>0. Give each a an equal share of
⌊L^γ⌋ readings, rounding down. With a
nonempty mesh this pays for at least a
positive constant times L^(γ−a+b) full
passes per exponent for large N. For an
empty mesh just guess.

Use equal weights in each batch. Call
composite if any report exceeds η.
Primes again pass. On each block choose
the largest mesh exponent a≤H(y₀)−δ
for the analysis. If there is none use
the trivial lower bound 1/2. For a hit on
one of these grids, the shifted interval
passes above η with probability at least

    min(1, 2 L^(α−D y²−b))

in each pass. The passes use independent
noise. The product of this lower bound and
the number of passes tends uniformly to
infinity. In the unsaturated case the net
exponent is A−D y²−a≥δ−O(L^(−E)).
Consequently the probability of missing
such a hit tends uniformly to zero. The
score in this block is at least F(a)−o(1).
Even including the case of no eligible
mesh point this is at least
F(H(y₀)−2δ)−o(1). Summing and sending δ
to zero attains (1). Each fixed mesh gives
a lower bound on the best score. We need
no uniform starting N across meshes.

## What still needs precise placement?

The one-reading construction takes one
noisy number from at most L^(2u) nominal
sites. With a common power-of-two denominator
at most 2L^u the integer numerators of the
unnormalized weights sum to O(L^u). Use this
sum as the denominator when normalizing.
Each grid weight and each site weight after
division by p takes O(log L) bits, as does
each nominal center j/p. Keep contributions
at a shared site separate in this description.

For positive γ the schedule uses at most
L^γ reads. At exponent a one batch costs at
most L^(a+b) site uses and L^b grids, also
with rational centers and weights taking
O(log L) bits each. Multiply by the number
of looks assigned to a for an upper bound
on that part of the schedule. The cost counts
one blurred integral per distinct center per
reading. It assumes a known common profile,
unit gain and exact combination before noise.
It gives no construction of that profile
from finitely many point sensors.

An uncontrolled displacement of a nominal
center is another source of error. A shift
of at most ε laps changes a projection by
at most 4πNε, even after integration. Under
either lower-bound schedule the resulting
change in transcript law is at most
L^γ·4πNε/(2η) in total variation by coupling.
For instance ε=η/(4πN L^γ log L) suffices
for a vanishing error. This assumes the
displacements are set before the fresh noise.
The sufficient tolerance can require order
log N bits of physical positioning accuracy.
Exact short descriptions of the nominal
positions do not guarantee such accuracy.

The dependence on width comes from n cycles
in one lap. Already σ of order √(log L)/N
can remove every advantage in (1) because
the spatial average is then a negative power
of L. At any fixed positive width the largest
possible mean, even for grid one, is at most
exp(−2π²σ²N²). Coupling to pure noise after
the same truncation shows the best score
tends to 1/2 for every fixed set of exponents.

## Evidence and forecasts before scoring

Use standard Python integers and fractions.
No pilots, sampling or input tables. Compare
every field, row count and order. Store each
score as a lower and an upper integer in
trillionths, rounding outward and keeping
an exact endpoint if present. Use interval
arithmetic with at least 128 fractional bits,
rounding outward at every finite-precision
step. Tighten until the stored bounds and
comparisons are certain. Use exact rational
operations for the zero-width controls and
for constant integrands. Keep every miss,
including equality in a strict forecast.
Unresolved comparisons or disagreements
leave the affected conclusions open.

### Limiting scores

Use the following six menus in order.
A dash means the cap is absent.

| Menu | α | γ | κ | β |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 0 | — | — |
| 2 | 0 | 1 | — | — |
| 3 | 1 | 0 | 3/4 | — |
| 4 | 1/2 | 1/2 | — | 1 |
| 5 | 2 | 0 | — | — |
| 6 | 1 | 1 | — | 2 |

Within each use D=0,1/16,1/8,1/4,1/2,1,2
in order. In `limits.csv` store 42 rows with
menu number, D, A, M (−1 for no cap), then
the lower and upper bounds on (1).

Split [1,2] where A−D y² meets the cap M
or reaches 1/2. Use rational comparisons
before computing any needed square roots.
If D=0 or H(1)≤1/2 or M≤A−4D the answer
is constant. Otherwise there is one interval
[u,v] of positive length with
1/2≤A−D y²≤M. The score on that part is
its length minus a quarter of

    ∫ᵤᵛ 1/(A−D y²) dy.

For the driver take the endpoint difference
of atanh(y√(D/A))/√(AD). Use the series for
atanh x from integrating the geometric series
for 1/(1−x²). After k terms bound the tail
by x^(2k+1)/((2k+1)(1−x²)). In the checker
integrate the first k terms of

    (1/A) Σ_{j≥0} (D/A)^j y^(2j)

directly. Bound the integrated tail by
2(v−u)(1−1/(2A))^k. This uses
D y²/A≤1−1/(2A)≤3/4. Use integer square
roots in the driver and bisection in the
checker. Include the constant portions on
either side.

Require the zero-width scores from (1) of
380 and nonincreasing scores as D increases.
Require menus 1 and 2 to agree throughout,
and likewise menus 3 and 4. At D=1/8 predict
menu 1 scores below 2/3. At D=1/4 predict
menus 1 and 3 give identical scores. At
D=1/2 predict menu 5 still exceeds 2/3.

### Finite averages

Use the [five lists and first eight prime
grids of 380](../380-grids/PLAN.md#small-lists-with-fixed-noise)
in order, η=1/8. Here measure the physical
width by b=2π²σ²N²/log 2, giving attenuation

    B(y)=2^(−b y²).

Use b=0,1/8,1/4,1/2,1,2 in order. This b is
a width parameter independent of the batch
size exponent used in the proof. Evaluate
five rules. For each of the first four take
equal weights within a reading.

1. Read the first four grids.
2. Read all eight.
3. Read all eight twice, with independent
   noise on the two answers.
4. Read the first four and the last four
   in separate looks.
5. Read all eight once with normalized
   weights proportional to 2^(−⌈log₂ p⌉).

As in 380 the prime signal is zero and the
composite signals are nonnegative, so call
composite if any reading exceeds η. Compute
the miss probability at a given composite as
the product of max(0,1−4B(y)s_i) over looks
with unblurred signals s_i. Subtract half the
average miss probability from one to score.

Rule 4 must do at least as well as rule 3.
When neither of the split signals reaches
2η after attenuation, its miss probability is
the product of two numbers in [0,1]. For the
repeated mixture the probability is the square
of their mean. If either signal reaches 2η
the split already has zero miss probability.

The driver crosses out multiples, then uses
the binary digits of b y² and successive
square roots of 1/2 with outward rounding
to multiply the needed powers. All arguments
b y² have finite binary expansions. The
checker tests labels individually, computes
exp(−b y² log 2) by its alternating series
with next-term error after the terms decrease,
and finds scores from overlaps of intervals.
For log 2 use 2 atanh(1/3) and the tail above.
For shared positions the driver counts
1+Σ(p−1) per look. The checker uses sets of
rational positions.

Save `readings.csv` with 30 rows by N then b.
Include N,z,P,C,b, with P,C the prime and
screened composite counts. For each rule in
order save total site uses across readings
then both integer bounds on its score. Use
the same site count convention as in 380.
Require all scores in both tables between
1/2 and one. At zero width require the first
four rules to agree with the following known
scores of 380.

| N | First four | All | Repeated | Split |
| ---: | ---: | ---: | ---: | ---: |
| 128 | 1 | 27/28 | 55/56 | 1 |
| 256 | 1 | 14/15 | 29/30 | 1 |
| 1024 | 159/194 | 145/194 | 167/194 | 189/194 |
| 8192 | 593/830 | 2231/3320 | 983/1328 | 671/830 |
| 65536 | 5405/7911 | 5140/7911 | 3713/5274 | 5999/7911 |

Check nonincreasing scores in b, rule 4 at
least as good as 3 and 3 at least as good
as 2. At each N predict rule 4 strictly beats
3 at every b. At b=1/2 and b=1 separately
predict the dyadic mixture beats the equal
mixture of eight and loses to the first four.
At b=2 predict every score below 3/5.

The finite work needs fewer than 80,000
raw counts before screening across all N.
Cache the square roots or log 2. Aim for
seconds to tens of seconds per pass on one
CPU. The checks cover specific finite lists
and the evaluation of (1). The limiting
comparison and attainment need proof review.
