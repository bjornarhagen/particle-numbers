# 370 · Which false count comes closest?

The [one-angle test of 363](../363-oneangle/)
accepts exactly the intended counts at a perfect
tie. Its smallest possible nonzero integer gap
lost **17 of the 30** trials for the nearest
false acceptance. What actually repeats as
the range grows?

## Predictions

Take a positive integer h and put D=h²+4.
The intended counts are the positive even-index
terms of the recurrence starting at 0,1 and
adding the previous term to h times the current
term. For h=1 these are the even-index Fibonacci
numbers. At the settings of 363 the distance
from the target direction in turns is

    e(n)=|k−L(n)|,    L(n)=√(Dn²+4),

where k is the nearest integer. This integer
is unique since L(n) cannot be a half-integer.
The intended counts are exactly the zeros.
For a range 1 through M let E(M) be the smallest
**positive** distance when one exists. It sets
the first false acceptance threshold in 363.
The winner is unique. An equality between two
positive distances would imply that two distinct
irrational square roots of integers have integer
sum or difference. Subtracting their squares
would then make both rational.

Call n a record if it wins at M=n. Write

    c=k²−Dn²,       G=|c−4|,

and call G the gap. The gap of the winner at
M will be denoted G(M). Put g equal to the
smallest positive gap attainable with integers
k and n≥1, even allowing other choices of k.

* Predict that **the entire list of records**
  eventually repeats under a single integer
  recurrence applied to a finite list of pairs
  (k,n). We give a cutoff and a finite procedure
  valid for every h. It determines the upper
  and lower limits of M E(M).
* Predict a formula for the fraction of ranges
  on which each gap wins, weighting range M by
  1/M. The same limiting fractions and the same
  upper and lower limits hold along M=4^j with
  equal weight for each j.
* In 363 the winning gaps at h=8 were 23,9,5,
  then 23,9,5 again for j=3,…,8. Predict the
  first break at **j=9**. The winning counts
  61 and 4,025 at j=3 and 6 were close to the
  upper edges of their ranges. The recurrence
  below grows by a factor close to 66 while
  three steps of the range multiply it by 64.

These are statements about the one fixed angle
and its tolerance. The instrument in 363 with
two looks has a different acceptance rule.
All logarithms below are natural.

## A finite supply of competitors

Choose positive integers u,v with u²−Dv²=1
and put U=u+v√D. Such a choice is always
possible by the [unit construction in 363](../363-oneangle/PLAN.md#angular-tolerance-on-the-exact-tie).
Conjugation replaces √D by −√D. It sends U
to U⁻¹. Multiplication by U acts by

    (k,n) ↦ (uk+Dvn, vk+un).                               (1)

This preserves c. The inverse also has integer
coefficients. Powers of U have c=1, so g≤3.

For a positive pair use the coordinate

    X=k+n√D,        k=(X+c/X)/2,      n=(X−c/X)/(2√D).

With k nearest, X strictly increases with n.
For any nonnegative k and positive n we have

    |k−L(n)|=G/(X+δ(n)),      δ(n)=4/(L(n)+n√D).            (2)

The correction δ(n) is positive and decreasing.
Choose a seed with gap g, positive k,n and k
nearest. To get one from any pair attaining g,
take |k| and apply (1) repeatedly if needed.
The denominator k+L(n) grows without bound,
so the distance becomes strictly less than
1/2. It stays so on every later step. Call
the seed coordinate X₀. The seed beats every
earlier unintended count by (2) since its gap
is smallest and k+L(n) increases with n.

For a record with X≥X₀ choose the latest
seed successor Xₐ≤X, including the seed.
We have X<XₐU. A comparison in (2) gives

    G ≤ g (X+δ(n))/(Xₐ+δ(nₐ)) ≤ g X/Xₐ < g U.

Hence all such records have 1≤G≤Q=⌊gU⌋.
The number U is irrational since D is nonsquare.

### Reduce by the recurrence

Divide X by powers of U to get its unique
representative

    η=K+N√D,        1≤η<U.

Here K,N are **signed** integers and K²−DN²=c.
List each such representative with 1≤G≤Q.
This is a finite search since

    2|K|, 2|N|√D ≤ η+|c|/η < U+Q+4.                        (3)

Conversely each representative gives legitimate
competitors at X=η U^a for all sufficiently
large integers a. A convenient cutoff is

    B=8Q(Q+4)+2X₀.

For X>B the displayed formulas for k,n make
both positive integers with k>X/4 and
2n√D>X/2. Thus G/(k+L)<4Q/X<1/2. Also

    |X−2n√D|=|c|/X<√D,      0<δ(n)<8/X.

In particular for these competitors an **exact**
test of n≤M is

    X < (2M+1)√D.                                          (4)

### When can we drop the small correction?

Take competitors Y>X>B from this list with
gaps G_Y,G_X. We claim their distances are
ordered exactly like G_Y/Y and G_X/X, breaking
a tie in favor of the **earlier** X.

If G_Y/Y≥G_X/X, use (2) and the strict decrease
of δ(n)/X. Otherwise put W=G_X Y−G_Y X>0.
It has integer coordinates in 1,√D, so its
product with its conjugate W′ is a nonzero
integer. Since X′=c_X/X and likewise for Y,

    |W′|≤2Q(Q+4)/X,
    W≥X/[2Q(Q+4)]>8Q/X.

The last quantity exceeds G_Y δ(n_X), so
adding the corrections to the denominators
still gives G_X(Y+δ(n_Y))>G_Y(X+δ(n_X)).
This proves the claim including exact ties.

## The recurring records

Sort the representatives by increasing η. Set
d(η)=G/η. Begin with the bound U min d over
the whole list. Keep η whenever its d is
strictly below the current bound, then replace
the bound by that d. At least one entry survives
since U>1 and the minimum is positive.

These kept entries, in order, give **all records**
in every cycle U^a≤X<U^(a+1) with U^(a−1)>B.
Indeed the initial bound comes from the preceding
cycle after multiplying scores by U^a. Any earlier
record from the seed onward has the same gap as
its own representative in the preceding cycle
and loses to it by the larger denominator there.
Any count before the seed already loses to the
seed. Other counts cannot affect the running
minimum. The comparison proof therefore gives
the same strict updates every cycle.

One may find any finite initial portion by
ordinary comparison. This also works if g is
initially unknown. Start with the bound 3,
list the possible gaps up to 3 by (3), and
take the least positive one present. Every
representative produces a positive pair after
enough steps.

### Limits and frequencies

For a kept entry ηᵢ write Gᵢ for its gap and
ηᵢ* for the next kept entry. At the end use
U times the first one. Define

    rᵢ=ηᵢ*/ηᵢ,      wᵢ=log rᵢ/log U,      Hᵢ=Gᵢ rᵢ/(2√D).

At its record n the product n E(n) tends to
Gᵢ/(2√D) along that entry's successors, by
(2) and 2n√D=X−c/X. The distance E(M) stays
constant up to the next record. That next
count divided by n tends to rᵢ. Thus just
before the next record M E(M) tends to Hᵢ.
Every successor of the minimum-gap seed is
a record, using the same comparison as for
the seed. Consequently

    liminf M E(M)=g/(2√D),        limsup M E(M)=max Hᵢ.       (5)

For every gap G the logarithmic fraction is

    lim [Σ_{1≤M≤Y, G(M)=G} 1/M] / log Y
        = Σ_{i:Gᵢ=G} wᵢ,             Y→∞.                    (6)

Indeed by integral comparison the harmonic
sum from a record to just before the next
one tends to log rᵢ. A whole cycle gives a
sum tending to log U by telescoping. A final
partial cycle has bounded weight, proving (6)
by averaging. In particular the fraction at
gap g is strictly positive.

Now take M=4^j. The fractional parts of

    log(2√D·4^j)/log U

are uniformly distributed. The step log 4/log U
is irrational since an identity 4^q=U^p with
positive integers p,q would give 4^q=U^(−p)
by conjugation. Apply the [geometric sum and
approximation argument of 363](../363-oneangle/PLAN.md#a-sparse-answer-must-come-from-individual-angles).
Replacing 2M by 2M+1 changes the phase by a
quantity tending to zero. Thus by (4) the
fraction of indices j selecting ηᵢ is exactly
wᵢ in the limit. The intervals run from
log ηᵢ/log U to log ηᵢ*/log U around the circle.
The endpoint convention does not affect the
answer since arbitrarily small neighborhoods
have arbitrarily small limiting weight.
Both ends of each interval are approached
from inside, giving (5) on this sequence too.
Indeed at a phase distance t into the interval,
M E(M) differs from Gᵢ U^t/(2√D) by a quantity
tending to zero by (2) and (4).

The proof works for any fixed integer base
larger than one. In particular gap g must win
infinitely often for h=8 along the powers of
four. The apparent repetition in 363 must break.

## Checks and challenges before scoring

Use the five h below in order. These seeds
and minimum gaps come from 363. The last column
gives smaller recurrence steps where useful.
Minimality of a step is unnecessary.

| h | D | g | Seed (k,n) | Step (u,v) |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 5 | 1 | (5,2) | (9,4) |
| 2 | 8 | 3 | (3,1) | (3,1) |
| 3 | 13 | 1 | (4,1) | (649,180) |
| 4 | 20 | 1 | (5,1) | (9,2) |
| 8 | 68 | 3 | (33,4) | (33,4) |

Use standard Python integers and fractions only.
No pilots or input tables. Check the seed,
nearest integer and step identities and verify
the minimum g from the representative list.
Use exact arithmetic in pairs of integers or
fractions for expressions in √D. Compare by
signs and squaring with the signs taken into
account. Check the cutoff margins including

    U³ B < (2·4^64+1)√D.

This leaves two full cycles above B before
the cycle containing the first large cutoff
used below. Check that every kept entry has
positive weight, that the product of all rᵢ
is U and that g occurs. Check the order,
every field, both row counts and every
forecast independently. Keep missed forecasts.
Any disagreement or remaining uncertainty
leaves the affected comparison open.

### Records and long-run shares

The driver enumerates the signed box (3) and
uses the forward sweep in η. The checker loops
over c and signed N, testing whether DN²+c is
a square and using both signs of K. It sorts
by increasing d, breaking ties by smaller η.
Discard d≥U min d. In what remains, keep
precisely the entries earlier in η than all
preceding ones in this sorted order. This
rules out every entry beaten by an earlier
competitor of equal or smaller d. Sort the
survivors by η for comparison.

For j=64,…,4096 use (4) to find the exact
winning entry at M=4^j. The driver advances
through the recurring pairs for increasing
j. The checker proceeds backwards from the
largest j using actual integer counts and
the inverse of (1). Count how often each
entry wins. Require 4,033 wins in all per h.

In `cycles.csv` save one row per kept entry,
in order of h and then η. Save h, the entry
number starting at one, the number of all
representatives, the number kept, K,N,c,G,
the two integer coordinates of ηᵢ*, Hᵢ, wᵢ,
the total weight W of entries with gap g,
and the number of wins for this entry among
the 4,033 cutoffs. These rows encode all the
limiting constants via (5) and (6).

Store Hᵢ rounded down in billionths by exact
quadratic comparisons, including any equality.
Store wᵢ and W rounded to **nearest** billionths.
For the latter two use rational log enclosures
with at least 160 fractional bits, rounded
outwards. Tighten bounds at unclear comparisons.
Use the two series of [367](../367-extent/PLAN.md#challenges-before-scoring)
with the same respective tail bounds. The
driver uses integer square roots and the odd
series, combining ratios before taking the
log for W. The checker uses bisection on √D
and the series in 1−1/x, adding log lengths.

No half-billionth tie is possible for a log
weight. If log R/log U=p/q in lowest terms
for a positive R in the same quadratic field,
take integers a,b with ap+bq=1. Then
Z=R^a U^b>1 satisfies Z^q=U. Its product
with its conjugate is rational with q-th
power one and hence equals ±1. Its sum with
its conjugate is a rational number T. The sums
of the j-th powers of the two conjugates start
at 2,T and satisfy the recurrence with first
coefficient T and second coefficient minus
their product. At j=q the sum is 2u, so T
solves a monic integer polynomial. Thus T is
an integer by clearing its reduced denominator.
Since Z>1, either Z+1/Z≥3 or Z−1/Z≥1, giving
Z>3/2. But every U here is below 1,300 while
a half-billionth would require q divisible by
1,024. The argument includes products of the
ratios such as the one defining W.

Make these predictions using the unrounded
quantities.

* Every h has at least two different recurring
  gaps. Every upper limit in (5) is strictly
  between 1.5 and 3.
* W exceeds 1/2 at h=1,2,4 and is below 1/3
  at h=8. Predict equal W at h=1 and 4.
  For that equality compare the products of
  the corresponding rᵢ exactly, since √20=2√5
  and both U are the same.
* Each entry's observed share among the large
  powers of four differs from its weight by
  less than .01 in absolute value. Predict
  the same for the combined share at gap g.

### Does the pattern already work at small ranges?

For each h and j=3,…,9 in order take M=4^j.
The first six ranges per h are known from
363. Recompute them without using its tables.
Scan all positive counts through M, skipping
perfect ties. The driver compares direct
distances from the nearest integer. The
checker uses G/(k+L(n)). Either may discard
losing candidates first by rigorous rational
bounds. Use the same precision and refinement
rule as for logs.

Separately apply the recurring list and (4)
to these small cutoffs, even before the proof
guarantees the formula. Take the last recurring
coordinate strictly below the cutoff, extending
the cycles through all integer powers of U.
Compare the resulting pair with the direct
winner. Predict agreement on **all 35** pairs.

In `windows.csv` save h,j,M, the direct winning
n,k and gap, the predicted n,k and gap from
the cycle, and a 1 for agreement or 0 for a
miss. Require 35 rows.

At h=8 also report the first j≥9 breaking
the 23,9,5 pattern and the actual gap there.
If needed continue past j=9. For any additional
cutoffs before j=64 compare the latest eligible
pair in **every** representative's orbit by (2).
From a representative with positive coordinate
η, use integer powers U^a with a≥0. A positive
k,n requires X²>|c|. After both are positive,
n and k increase and the distance strictly
decreases, so it suffices to check the latest
such pair with n≤M and k nearest. Every record
after the seed is covered. For j≥64 use the
proved cycle rule. Compare the break index
and gap independently in both reports.
