# 396 · How many binary answers reveal the count?

[390](../390-projections/) asks whether
binary signs can give a useful guess of
one label of a hidden count. Here ask for
the whole count. Does using earlier signs
to set up the next reading help? How does
asking for certainty change the answer?

## Instrument and predictions

Choose one integer n in [N,2N). Use one
pure count throughout. At position x in
laps and reference direction t in turns
obtain a sign s with

    Pr(s | n,x,t) = [1+s v cos(2π(nx−t))]/2.

Use fixed known visibility 0<v≤1. Every
reading uses fresh randomness and the
same n. Allow any measurable choices,
independent seed, known prior, arbitrary
precision and unrestricted processing.
Count the signs with a hard cap d. Allow
repetition. Write **fixed** if all settings
are chosen before the first sign. Allow
each **adaptive** setting to use all earlier
signs. In both cases guess one integer
after the readings. Score the probability
that the guess equals n.

Use natural logarithms unless marked.
Write L=log N. Allow any prior whose largest
point mass is O(L^A/N) for some fixed A≥0.
Examples include a uniform count, a uniform
prime, a uniform screen survivor, a uniform
screened composite, and the balanced mixture
of primes and screened composites from 390.
The screen removes multiples of primes up
to ⌊√(10 log₂ N)⌋. The [elementary bounds
of 380](../380-grids/PLAN.md#how-many-counts-survive-a-longer-screen)
give at least a constant times N/L counts
in each of these lists for large N. No
hypothesis on zeros of L-functions is needed.

### Vanishing error

Use 0 log 0=0. Put

    C(v) = [(1+v) log(1+v)+(1−v) log(1−v)]/2,
    I(v) = 1−w+log((1+w)/2),     w=√(1−v²).

For any fixed 0<ε<1 we predict

* With fixed settings, the best score tends
  to zero if d≤(1−ε)L/I(v), and to one if
  d≥(1+ε)L/I(v). The construction works
  uniformly in n, averaging over settings
  and signs.
* With adaptive settings, the best score
  tends to zero if d≤(1−ε)L/C(v). At v=1,
  d≥⌈log₂ N⌉ gives certainty, matching
  the threshold since C(1)=log 2. For
  v<1 the fixed construction still works.
  We leave open the sharp adaptive threshold
  at reduced visibility.

For instance I(1)=1−log 2. At full visibility
fixed settings therefore cost about 2.26
times as many signs as adaptive settings
in the leading term for vanishing error.
These statements concern sign counts only.

### Certainty

For this separate question take any finite
set of M possible counts, each with positive
probability. At v=1 predict the exact minimum
with fixed settings is **M−1**. At v<1 and
M≥2 certainty is impossible at any finite
cap, even with adaptive settings. All sign
sequences then have positive probability
for every count after the seed is fixed.

## One setting per split

Take v=1. Organize the counts by their
binary digits starting with the least
significant one. At depth j group by
residue modulo 2^j. Each group can have
one or two nonempty children at the next
depth. Stop when each count is alone.
There are M−1 two-child groups, since
each split adds one group. In a group
of residue r use

    x=1/2^(j+1),       t=r/2^(j+1).

The plus sign identifies residue r and
the minus sign identifies r+2^j modulo
2^(j+1). Read one sign for every split,
then follow the resulting path from the
root. This fixed rule works even though
the signs off that path may be random.
An adaptive rule can just follow one
path as it goes, as in the centered
case of [384](../384-rotate/). In a full
interval it takes at most ⌈log₂ N⌉ signs.
This is optimal there by the bound of
2^d possible sign sequences.

To prove the fixed lower bound choose a
seed giving certainty on every count,
which holds almost surely. For any two
counts some reading must have opposite
deterministic signs. Otherwise independent
signs would permit a common sequence.
If the counts separate at depth j their
difference has the form 2^j u with u odd.
Therefore 2^(j+1)u x is an odd integer.
The reduced denominator of x has exactly
j+1 factors of two. Also every two counts
giving deterministic signs here have
difference h with 2hx integral. Such h
is a multiple of 2^j. Thus the same
reading can serve only one depth and one
residue at that depth. Every split needs
its own reading.

### Certainty for any labels

The same tree gives both exact costs for
a more general task at v=1. Assign a known
label to each possible count and ask only
for its label. A **mixed split** is a group
with two nonempty children and more than
one label among its descendants. Stop below
any group with just one label. Predict

* the minimum fixed cap equals the total
  number of mixed splits,
* the minimum adaptive cap equals the
  largest number of mixed splits on one
  path from the root.

These claims include prime labels with or
without screening, and count recovery by
giving each count its own label. For the
promise {0,1,2,4} with distinct labels the
longest path passes three splits, although
two bits allow four different answers.

The tree settings already attain both
costs. Every mixed split has two counts
of different labels in opposite children.
Otherwise fixing a count on each side
shows every descendant has the same label.
The fixed lower bound therefore still holds.

For the adaptive lower bound consider at
each step the counts still possible, meaning
those giving positive probability to the
history. Some sign retains every count unless
both signs occur deterministically somewhere.
In that latter case, by the denominator
argument all deterministic counts lie at one
split, with each sign confined to one child.
We can therefore preserve **all** of either
child and every count outside the split by
choosing a possible sign. Additional counts
can only increase the path maximum.

Take a longest path down to its last mixed
split. If the queried split is earlier on
this path, preserve the child containing
that last split. All mixed splits on the
path except possibly the queried one stay
mixed and branching. If the query lies
off the path, either choice leaves a
nonempty branch there. This includes
queries strictly below the last mixed
split, where each child of that last
split already has a single label. Thus
the path survives. Finally, if the query
is at the last split itself, its children
have distinct single labels. If there is
a preceding split on the path, select a
count in the sibling branch there. Keep
a child at the queried split with a label
different from that count's label. The
preceding split then stays mixed, as do
all earlier ones. With no preceding split
either choice suffices.

Thus some possible answer decreases the
path maximum by at most one. Until that
maximum reaches zero the history still
permits different labels and certainty
is impossible. Fixing the seed as above
completes the lower bound.

## Information from one reading

At phase u=nx−t the expected log ratio
of the sign probability to 1/2 is

    g(u)=C(v cos(2πu)).

This is continuous and has maximum C(v),
since C is even and increasing for positive
arguments. Its circle mean is I(v). To see
this, average the two terms separately,
shifting one by half a turn. The result
is the mean of

    (1+v cos θ) log(1+v cos θ),       θ=2πu.

For v<1 put a=v/(1+w). Then 1+v cos θ
equals |1+a exp(iθ)|²/(1+a²). Expanding
the logarithm as a convergent series gives
constant term −log(1+a²) and first cosine
term 2a cos θ. The higher harmonics make
no contribution to the integral. This gives
−log(1+a²)+va=I(v). Continuity gives the
endpoint v=1. Thus 0<I(v)<C(v).

The second moment of the log ratio is
bounded uniformly even at v=1. Each term
has form p log²(2p), defined to be zero
at p=0 by continuity. We evaluate log
ratios only at signs with positive true
probability.

## How to recover n with fixed settings

Take R the least power of two at least N.
For each sign choose x and t independently
and uniformly among j/R, 0≤j<R, using
fresh choices on each reading. Return the
count with largest likelihood, using the
least count on ties. For candidate m put

    Z_m=∏ᵢ [1+s_i v cos(2π(m x_i−t_i))].

This is its likelihood divided by 2^(−d).
For every true n, the phase n x_i−t_i
modulo one is uniform on the grid and
independent of x_i. Hence the expected
log Z_n is d times the grid mean of g,
which is d(I(v)+o(1)) by continuity.
Independence gives variance O(d).

For any m≠n condition on all the true
phases and signs. The positions remain
independent uniform marks. The competing
phase differs at reading i by (m−n)x_i.
Since 0<|m−n|<R the geometric sum gives
zero mean cosine. Thus the conditional
mean of Z_m is exactly one. For any T,

    Pr(error | n) ≤ Pr(log Z_n ≤ T | n) + N exp(−T).       (1)

Indeed any competitor matching or beating
Z_n on the remaining event must exceed
exp(T), so use Markov's inequality and
sum over competitors. With d just above
(1+ε)L/I(v), rounded up, take
T=(1+ε/2)L. Both terms tend uniformly
to zero by the variance bound and the
choice of T. Extra signs may be ignored.

The schedule uses 2d log₂ R seed bits.
The direct decoder compares N products
of d factors, allowing exact arithmetic
on the probabilities. The estimate does
not assert that a fixed realization of
the schedule works for every count. For
a known prior at least one schedule does
as well on average as this randomized one.

## A probability bound for any decoder

Fix the seed. Pad to d readings with ignored
answers if necessary. Let P_n be the true
law on sign sequences at n. Allow a hint
j(n) from a set of size B and choose a
reference law Q_j with positive probability
on every sequence. Put

    Y=log(P_n(s)/Q_{j(n)}(s)).

For a prior of largest mass p_* and any T,

    Pr(success) ≤ Pr(Y>T) + B p_* exp(T).                   (2)

Indeed on Y≤T we can replace the probability
of a successful sequence by its reference
probability times exp(T). At each fixed hint
each sequence can give at most one correct
guess, even if the decoder has the hint.
Sum over sequences and hints. The probability
on the right uses the original law of n,
with no conditioning on the hint.

Take T=(1−ε/2)L. The second term tends
to zero if log B=o(L). All our bounds
are uniform in the seed, so we can average
over it at the end.

### Adaptive choices

Use no hint and independent fair signs as
reference. Given n and the past, the next
log ratio has mean g(nx−t)≤C(v). Subtract
these conditional means from the increments.
The remainders have bounded second moments
and their pairwise products have mean zero
by conditioning on the earlier history.
Their sum therefore has variance O(d).
If d≤(1−ε)L/C(v), then Y>T requires
a deviation exceeding εL/2. This costs
o(1) in probability and proves the
adaptive upper bound.

### Why fixed settings need a different argument

A setting can give nearly C(v) on many
counts. Repeating a parity reading, for
example, gives g=C(v) on **every** count.
Yet knowing parity predicts all those
sign probabilities. We will expose a small
hint for the predictable readings. The
remaining readings have average g close
to I(v) on most counts.

## Separate the fixed positions into blocks

Suppose d≤(1−ε)L/I(v). Fix a small
constant η>0. Choose a real trigonometric
polynomial f of circle mean zero and
degree H with

    |g(u)−I(v)−f(u)| ≤ η.

Indeed integrating the power series of
C′ gives

    C(b) = Σ_{m≥1} b^(2m) / [2m(2m−1)]                    (3)

uniformly on [−1,1] by summability and
continuity. Truncate after finitely many
terms at b=v cos(2πu) and subtract the
circle mean. The discarded sum and its
mean can both be made at most η/2.

Take an integer r>2A with r≥1. Put

    K=⌊√L⌋,       D=L^(A+2),       h=2rH.

For a real a let ‖a‖ mean its distance
to the nearest integer. Repeatedly build
a block of positions from the remaining
readings, requiring

    ‖Σ_i b_i x_i‖ > D/N                                    (4)

for all nonzero integer vectors on the
block with at most 2r nonzero entries and
each |b_i|≤h. Add any remaining index
preserving (4) until the block has K
members. Set each full block aside and
begin a new one. If at any point there is
no allowed addition, stop with a final
partial block of fewer than K members
and possibly some unused positions. The
partial block may be empty.

### A full block has limited information

For one full block U take

    Z(n)= K^(−1) Σ_{i∈U} f(n x_i−t_i).

With n uniform among the N counts, the
2r-th moment satisfies

    E |Z|^(2r) ≤ O(K^(−r)+1/D).                            (5)

To see this, expand the power. There are
O_r(K^r) index tuples with at most r
distinct indices. Bound each product by
a constant. Every other tuple has an
index occurring just once. Write each
factor as a finite sum of exponentials.
Since f has zero mean, that singleton
index receives a nonzero integer frequency.
After grouping by index the frequencies
therefore have the form in (4). By the
geometric sum, the mean over n of
exp(2πi n a) has magnitude at most
1/(2N‖a‖) for nonintegral a. Each such
term thus costs O(1/D). The number of
frequencies per product and coefficients
are bounded independently of N.

Under the actual prior, (5) grows by at
most a factor O(L^A) because the integrand
is nonnegative. Thus the moment is o(1)
uniformly in each block. By convexity the
same is true of the average of Z over
the full blocks. We use **no conditioning**
on the forthcoming hint. Consequently,
except on counts of total probability
o(1), the sum of g over the full blocks
is at most d_full [I(v)+2η], writing
d_full for their total number of readings.
This also holds with no full blocks.

### Predict the other readings with a small hint

Write V for the final partial block and
Q for the least common multiple of the
integers 1 through h. For each unused i
there are fixed integers b≠0 and b_j
with absolute values at most h such that

    b x_i + Σ_{j∈V} b_j x_j = m+δ,
    m integral,        |δ|≤D/N.                             (6)

Indeed adding i violated (4), whereas V
itself satisfied (4). At most 2r−1 of the
b_j are nonzero. Select one relation for
each i using only the settings.

Reveal the following hint for any fixed
0<τ<1/4.

* The residue of n modulo Q.
* For each j in V, the position of n x_j
  modulo Q, rounded down in bins of width
  at most τ.
* The value n/N in [1,2), rounded down
  in bins of width at most τ/D.

Use equal subdivisions with the least
sufficient number of bins. Thus
log B=O_{r,H,τ}(K+log D)=o(L). Equation
(6) gives n x_i modulo one to within
(1+2rh)τ. Divide the equation multiplied
by n by b, using the hint to approximate
δn and each n x_j. All omitted multiples
of Q disappear modulo one since b divides
Q. This also explains why simply revealing
the phases modulo one could lose information.
The phases in V itself are already given
to within τ.

For these partial and unused readings
take the plus probability evaluated at the
approximate phase and clip it to [τ,1−τ].
The resulting q differs from the true p
by O_{r,H}(τ) by the bounded derivative
of the cosine. The expected log ratio
for this sign satisfies

    p log(p/q)+(1−p)log((1−p)/(1−q))
      ≤ (p−q)²/[q(1−q)] = O_{r,H}(τ),

using log a≤a−1 and continuity at zero.
Choose τ once, after H,r, to make the
last bound at most η. Clipping keeps
the second moment O_τ(1) even at p=0
or p=1 by the same p log² p bound as
before. The actual sign probabilities
remain exact.

### Finish the fixed upper bound

For Q_j in (2) use independent signs with
the clipped probabilities just described
and fair signs on full blocks. Given n, the
terms of Y are independent with total
variance O_τ(d). Except on a set of counts
of probability o(1), their mean sum is
at most

    d_full [I(v)+2η]+(d−d_full)η ≤ d [I(v)+2η].

Take η≤ε I(v)/8. This mean is at most
(1−3ε/4)L. A deviation of εL/4 has
probability o(1) by the variance bound.
Now (2) proves the fixed prediction.

## Finite challenges before scoring

Use standard Python and exact arithmetic.
No pilots or input tables. Keep misses,
including equality on strict predictions.
Any failed required check leaves the
affected results unresolved. Check each
field, row count, order and header. These
tests cover specific cases and arithmetic.
The general claims require proof review.

### Comparing the rates

In `rates.csv` use eight rows v=1/8,…,8/8,
in that order. Save the reduced fraction v,
then I(v), C(v) and C(v)/I(v) multiplied
by 10⁸ and rounded down to integers, and
finally

    ⌈100 log 2 / I(v)⌉,     ⌈100 log 2 / C(v)⌉.

These are nominal scales for 100 unknown
bits. They do not guarantee any finite
error probability. For v<1 the second is
a lower threshold only. Require positive
strictly increasing I,C with I<C. Predict
the ratios strictly increase, lying between
2 and 2.05 at v=1/2 and between 2.25
and 2.27 at v=1.

The driver uses the formulas above with
rational enclosures. Bound w by adjacent
multiples of 2⁻¹²⁰ with an integer square
root. To compute log x at positive rational
x put a=(x−1)/(x+1) and use

    2 Σ_{j=0}^{199} a^(2j+1)/(2j+1)

with absolute error at most
2|a|^401/[401(1−a²)] by the geometric
tail. Use C(1)=log 2 directly.

The checker uses (3) through m=200 at
v<1. For I multiply each term by
binom(2m,m)/4^m, the constant coefficient
of cos^(2m). For both series bound the
tail by v^402/(1−v²). Use the endpoint
identities at v=1. Independently enclose
log 2 by Σ_{j=1}^{100} 2^(−j)/j with
positive tail at most 2⁻¹⁰⁰. Verify that
the required integers are forced by the
bounds. Use the exact second ceiling
of 100 at v=1.

### Exact small recovery scores

Use N=4,8 with n uniform on [N,2N),
v=1/2,1 and d=1,…,4 in that nested order.
Compare fixed and adaptive settings on
the N-mark menu x=j/N, t=k/N. To reduce
the menu use

    1 ≤ j ≤ N/2,     0 ≤ k < N/2.

Number settings from one in increasing
(j,k) order. A position zero gives only
independent randomness. Negating j and
k together leaves probabilities invariant.
Adding N/2 to k just exchanges signs.
Thus the optimum is unchanged. Keep any
remaining duplicates and count ties in
this reduced menu. Use repetition freely.
Order fixed schedules as nondecreasing
tuples of settings since permuting readings
cannot affect their best score.

For b=1/v each sign probability has form
(a+c√2)/(4b) with integers a,c. Store
the two optimal success probabilities with
common denominator N(4b)^d, including
that denominator in the row. Compare
signed pairs exactly by squaring after
checking signs, or by certified bounds on
√2. Ties among count guesses use the
smallest count.

In `counts.csv` give 16 rows containing
N, b, d, denominator, the pair a,c for
fixed success, the pair for adaptive success,
the number of winning fixed schedules and
the first one, then the number of winning
adaptive first settings and the first one.
Encode the lexicographically first fixed
schedule as one integer with the setting
numbers as digits in base 32, most
significant first.

For each sequence of signs take the maximum
over n of its conditional probability, sum
over sequences and divide by N. For adaptive
choices maximize at each prefix over the
setting there, adding the best contributions
from both child histories. Use unnormalized
weights throughout, including histories
with zero weight.

* The driver enumerates fixed schedules
  and signed sequences. For adaptive choices
  recurse on the vector of accumulated
  likelihoods. Cache repeated states.
* The checker builds a table on multisets
  of signed settings. Compute terminal
  values by multiplying from the original
  count laws. Evaluate the adaptive optimum
  backwards by adding one signed setting.
  For fixed schedules group identical
  settings, summing over numbers of plus
  signs with binomial multiplicities.
  Independently check the law for each
  setting and total mass for each schedule.

At N=8 there are 16 settings, at most
3,876 fixed schedules per row and at most
52,360 signed multisets at a given depth.
Aim for seconds to a minute per program.

Require both scores between 1/N and
min(1,2^d/N), nondecreasing in d, and
adaptive at least fixed with equality for
d=1. At v=1 require fixed certainty exactly
when d≥N−1 and adaptive certainty exactly
when d≥log₂ N. The tree settings belong
to the menu up to the stated symmetries.
At v=1/2 require both below one.
Predict at d=log₂ N a strict adaptive gain
for each N,v. At N=8 and d=4 predict the
gain persists for both visibilities, and
at v=1 predict fixed success exceeds 3/4.
