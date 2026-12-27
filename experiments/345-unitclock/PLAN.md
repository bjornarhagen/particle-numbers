# 345 · Can an ordinary radius store any list of answers?

[327](../327-retune/) chose one special transcendental
radius. There an integer tick can bring any finite list
of arrows as close as we like to any prescribed directions.
Try **radius one**, with the same origin and tick marks.
Some arrows are now locked together. Does this stop us
from choosing every yes or no answer?

## Model and predictions

Launch a pure wave of positive integer count n with
known starting direction zero at position zero. At that
position, after t scaled cycles, its angle in turns is

    −t νₙ(R) mod 1,      νₙ(R) = 2R(√(R²+n²)−R).

Use R=1 and a common integer t≥0. A list gives each
possible count a bit in advance. Aim at b=0 for bit 0
or b=1/2 for bit 1. A hit means distance **strictly
less** than δ turn from every prescribed target. Use
0<δ≤1/4. Read the nearer target. The distance to a
decision boundary is then greater than 1/4−δ.

* On any block [N,2N), N≥2, predict that even arbitrary
  open arcs of positive length can be hit together.
* On **all** counts from 2 through M, predict a hit
  for every binary word at δ=1/8 as in 327. In fact
  predict the narrowest single half-width working for
  every finite M is

      δ* = 1/(8√2).

  Equality works with the open arcs. Equivalently the
  largest guaranteed margin from the decision boundary
  is 1/4−δ*. These are statements at the origin with
  the two specified targets.
* At δ=1/8 predict a limiting fraction of successful
  ticks of 4^(−M+1+o(M)) for every word on 2 through M,
  uniformly in the word as M grows. First take the
  long-time limit for each fixed list.

For the first short ranges predict these exact
conditions on δ for **all** words.

| Last count M | Required half-width |
| --- | --- |
| 2 through 37 | Any δ>0 |
| 38 through 238 | δ>1/36 |
| 239 through 1,392 | δ>13/198 |

The special clock and the two contiguous time searches
in 327 motivated these tests. The first collisions,
the thresholds and the finite comparisons derived
below come from working out the integer relations by
hand before scoring. No pilot searches or input tables.
We will separately score guesses about which words are
hardest and how long the finite searches take.

## Which arrows move together?

At an integer tick only −2t√(n²+1) matters modulo one.
Write n²+1=d r² with d squarefree. Here d>1 since n²+1
lies strictly between consecutive squares. Counts with
the same d use multiples r of just one angle.

For distinct such d the roots √d together with 1 are
linearly independent over the rationals. Here is a
proof allowing even multiplicative relations among the d.
Select a maximal sublist independent modulo rational
squares, meaning no nonempty subproduct is a rational
square. The products of subsets of the selected roots
form a rational basis of the field they generate, and
all independent sign changes act on it. Induct from
the empty list. If a new selected root belonged to
the preceding field, each old sign change would send
it to itself or its negative. In its basis expansion
only one product could appear, since different subsets
have different signs under some change. Squaring would
contradict independence. Thus adjoining the new root
doubles the basis and each old sign change extends
with either sign on this root. By maximality every
original root is a rational multiple of a basis
product. Distinct squarefree d>1 give distinct
nonempty subsets, proving the claim.

Consequently the angles −2t√d, even after multiplying
each by its own positive integer, become jointly uniform
on their circles in the long-time limit. Every nonzero
integer harmonic averages to zero by the geometric sum,
as its step is irrational. Use the [trigonometric
approximation in 327](../327-retune/PLAN.md#one-time-can-encode-an-entire-list)
for continuous functions and then boxes. Finite unions
of intervals per circle suffice for every target test
here. Any nonempty open set of simultaneous solutions
on the circles gives a positive limiting fraction.

### The spacing inside one class

For fixed d consider numbers v=x+y√d with integer x,y
and norm x²−dy² equal to 1 or −1. Products and inverses
still have this form since the inverse is ±(x−y√d).
For norm −1 and v>1,

    x=(v−v⁻¹)/2,      y=(v+v⁻¹)/(2√d).

Both are positive. Our counts in this class give exactly
these v, with x=n and y=r. For two such v the ratio w
of the larger to the smaller has norm 1 and is greater
than one. Its rational part (w+w⁻¹)/2 is an integer
at least two, so w≥2+√3. The formula for x at norm −1
shows that the ratio of counts is even larger. Thus
no two counts in [N,2N) share d, proving the open-arc
prediction.

Let u=n₀+r₀√d be the smallest norm −1 example above
one, allowing n₀=1. There is no norm 1 example w
strictly between 1 and u, since u/w would have norm
−1 in the same interval. Dividing any example by the
appropriate power of u to put it in [1,u) therefore
leaves 1. The norm −1 examples are the odd powers
u^(2i+1), i≥0.

Write n_i+r_i√d for these powers. Set

    T=u²+u⁻²=4n₀²+2,      k_i=r_i/r₀.

Successive powers have ratio u². The powers and their
conjugates satisfy the recurrence with roots u²,u⁻².
Taking their sum and difference and expanding the
first cube gives

    n₁=4n₀³+3n₀,         n_{i+1}=T n_i−n_{i−1},
    k₀=1,  k₁=T−1,       k_{i+1}=T k_i−k_{i−1}.

Thus the k_i are odd positive integers. Each count
in this class has angle k_i θ, with θ=−2t r₀√d.
For example, the class containing 1 gives

| Count | 1 | 7 | 41 | 239 | 1,393 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Multiplier | 1 | 5 | 29 | 169 | 985 |

The count 1 will be useful even though the test starts
at 2. For n₀≥2 the earliest second count is 38, from
n₀=2, and the earliest third is 682 by the recurrence.

## How to fit all binary words

Work in one class, from index 0 through a final index h.
For the class of 1, if it occurs in our test, include
index 0 as a free extra bit. We seek real errors e_i
such that b_i+e_i=k_i θ modulo one. This is equivalent
to the following conditions on the left sides for e.

    (T−1)e₀−e₁            = f₀,
    T e_i−e_{i−1}−e_{i+1} = f_i,       1≤i<h.

When h=0 no equation is needed. Each f must equal the
negative of the same left side on b, modulo one. Indeed
the adjusted targets then obey the multiplier recurrence
starting with θ=b₀+e₀. Choose 0 for integral right sides
and either 1/2 or −1/2 for the others. The first right
side is nonzero for different first bits. At interior
i it is nonzero exactly when the two neighboring bits
differ, since T is even.

Set f_i=0 for i≥h and extend to negative indices by
reflection f_{−i−1}=f_i. Let q be the smaller positive
root of q+q⁻¹=T and put D=1/√(T²−4). Then

    e_i = D Σ_{j∈ℤ} q^|i−j| f_j

solves the equations. Away from its center each geometric
sequence solves the homogeneous recurrence. At the center
D(T−2q)=1. Reflection gives e_{−1}=e₀, which supplies
the first equation. In particular

    |e_i| ≤ (D/2)(1+q)/(1−q) = 1/[2(T−2)].

For n₀≥2 this is at most 1/32.

### Why omitting count one helps

In the remaining class T=6, q=3−2√2 and D/2=δ*.
Choose the extra bit at 1 opposite the bit at 7, so
f₀ is nonzero. Alternate the signs of the nonzero
f_j as j increases from zero, **before** reflection.

At every required index i≥1 the sum of absolute
contributions away from the center is at most

    (D/2) · 2q/(1−q) < D/2.

This suffices if f_i=0. Otherwise the center has
magnitude D/2. On the right, the subsequent nonzero
terms alternate in sign, starting opposite the center
and decreasing in magnitude. On the left there is a
closest earlier nonzero term at some j≥0, also opposite
the center. It strictly dominates **all** terms farther
left, including the reflected ones. Their total size
relative to it is at most q/(1−q)<1. The off-center
sum thus strictly reduces the magnitude. We obtain
|e_i|<δ* even at the first required count. No bound on
the error of the extra bit is needed.

Each finite class now admits an open interval of θ.
Joint uniformity proves the simultaneous hit at δ*.
Any subset of the full list can be handled by filling
in the unrequested bits arbitrarily.

### A word that forces the limiting width

Take 2m+1 consecutive required counts in the class
of 1, m≥1. Reindex them from −m to m. Make all bits
zero through the middle, then alternate 1,0,1,0,…
to the right. The only interior index with different
neighboring bits is zero. If every error has magnitude
less than δ≤δ*, then

    6e_i−e_{i−1}−e_{i+1}

has magnitude less than 8δ*<1. It must be zero except
at the middle, where it must be ±1/2. Subtract the
corresponding solution ±δ* q^|i|. The remainder w
satisfies the homogeneous recurrence, hence is a sum
of multiples of q^i and q^(−i). Thus

    (q^m+q^(−m)) w₀ = w_m+w_{−m}.

Since |w₀|>δ*−δ and |w_{±m}|<δ+δ* q^m, a hit requires

    δ > δ* (1−q^m)/(1+q^m).

The right side tends to δ*. This proves sharpness
uniformly over finite lists. It gives no requirement
that any single finite word need the full limiting width.

## The first two obstructions, exactly

For two coprime odd multipliers r,s the phases y,z
are attainable on their circle exactly when sy−rz
is integral. Indeed choose integers a,b with ar+bs=1
and take θ=ay+bz. Equal targets need no error. For
opposite targets the least possible maximum error
is 1/[2(r+s)]. The relation forces that much and
opposite errors of that size suffice. An open target
requires a strictly larger radius. The class of 2
gives multipliers 1,17 at counts 2,38. The class of
1 first gives 5,29 at 7,41. All other pairs starting
at n₀≥3 have multipliers 1,T−1 with T≥38. Until 239
these are all the possible collisions. This proves
the first two rows of the prediction table.

At 239 the multipliers 5,29,169 first occur together.
Index their errors by 0,1,2 for this calculation only.
Put

    F=29e₀−5e₁,       G=6e₁−e₀−e₂.

The first two bits determine whether F is integral
or half-integral. For errors below 1/8, G must be
zero if the outside bits agree and ±1/2 otherwise.
These conditions suffice by the two-coordinate result
and the recurrence. With F,G fixed the least maximum
absolute error equals

    max( |F|/34, |6F+5G|/174, |F+29G|/198 ).

Indeed solutions differ by a multiple of (5,29,169).
Each error bound gives an interval for this multiple.
The three terms are the half-widths needed for the
three pairs of intervals to meet, by eliminating the
common parameter. Pairwise intersection of intervals
implies common intersection.

For G=0 choose |F|≤1/2. Otherwise negate the errors
if necessary to take G=1/2. For integral F the best
choice is −2, giving 25/396. For nonintegral F it is
−3/2, giving 13/198. Indeed moving to the right of
either choice increases the third term, already the
maximum there. Moving one or more integer steps left
makes the first term larger than that maximum. The
larger minimum 13/198 occurs for words 011 and 100.
All classes starting at n₀≥2 need at most 1/32 by
the geometric bound. This proves the third row until
the next required member at 1,393.

## Time to select and time to propagate

The clock stores answers already supplied. At most one
word can hit per tick, so covering all words on 2 through
M requires at least 2^(M−1) ticks. Trying them in order
eventually works at 1/8. The limiting fraction gives
no first-hit deadline.

At δ=1/8 each class with a single required count gives
factor 1/4 in that fraction. Each repeated class gives
at least 2(1/8−δ*)/M. Indeed varying θ from the solution
by less than (1/8−δ*)/M works since k_i≤r_i≤n_i≤M.
There are O(M^(1/3)) repeated classes by the formula
for n₁. Each has O(log M) counts by the ratio bound.
Multiplying the independent factors gives

    log(fraction) = −(M−1) log 4 + O(M^(1/3) log M)

uniformly over the words.

Allow radius error with actual R in [1/2,3/2].
One scaled cycle lasts 4πR² original time units as
in [338](../338-product/PLAN.md#combine-before-playing-the-movie).
Distinguish two ways to set the clock. Write τ for an
error in the chosen time coordinate.

* At t+τ scaled cycles use frequency νₙ(R).
* At elapsed original time 4π(t+τ) use νₙ(R)/R².

For n≥2 and s=√(R²+n²), both frequencies lie between
n/2 and 4n, since s≤5n/4, n≤s+R≤2n and νₙ=2Rn²/(s+R).
Their respective derivatives in R are

    2(s−R)²/s,       −2n²/(R²s).

Both absolute values lie between 2n/5 and 8n using
n/2≤s−R≤n. The signs differ because a change of
radius also changes the duration of a scaled cycle.

At a hit with δ=1/8, allow simultaneous errors

    |τ|≤1/(256M),     |R−1|≤1/[512 M (1+t)].

The phase error is at most 1/32 turn in either convention
by splitting off the time error at the actual R.
Even a further angular error of 1/16 turn leaves every
answer correct. Conversely, keeping the same target
within 1/8 at the largest count M over a connected
interval requires staying in one lift of that arc.
At fixed R the interval of clock settings has length
at most 1/(2M). At fixed positive t the radius interval
has length at most 5/(8Mt). These are costs for this
particular setting and target test.

## Finite challenges before scoring

Use standard Python with integers and exact fractions
in `unitclock.py` and independently in `check.py`.
No imported data. Keep binary words as strings in
increasing count order, including leading zeros. Verify
every field, row and count. Record each missed prediction
separately. Unresolved boundaries or disagreement leave
affected checks open.

### Which words require the most room?

In `patterns.csv` use the list called `first` with
counts 2,38 and the lists called `chain` starting
7,41,239,… with lengths 2 through 8. Generate the
chain by the recurrence in the driver and by odd
powers of 1+√2 in the checker using integer pairs.
Require n²+1=d k² for the multipliers used, d=5 or 2.
For all 512 words save list name, length, last count,
word, least closed half-width on the class circle
and exact limiting fraction of ticks at open width 1/8.

For multipliers r₀,r₁,… on these lists the driver
enumerates allowed values of F=r₁e₀−r₀e₁ with
|F|<(r₀+r₁)/8 and the required residue modulo one.
For the chain include the interior recurrence right
sides, each zero or either sign of 1/2 according to
the neighboring bits. All smaller widths are covered
by these choices, and every minimum is below 1/8.
Start a particular solution p at p₀=0, p₁=−F/r₀
and continue by the recurrence. For this choice take

    max_{i<j} |r_i p_j−r_j p_i|/(r_i+r_j)

by the interval argument above, then minimize over
choices. For the fraction, sum the lengths where
|p_i+r_i v|<1/8 for all i. Each such v interval maps
to θ by translation modulo one, since the first two
multipliers are coprime. Different choices have disjoint
images by uniqueness of errors inside the arcs.

The checker instead intersects closed intervals on
θ∈[0,1]. At each count keep all pieces satisfying
|r_i θ−b_i−j|≤δ for integer j. At the reported minimum
require at least one point but no interval of positive
length. This certifies the minimum since a strictly
smaller feasible error would give a neighborhood.
At 1/8 sum the lengths, as endpoints have zero mass.

Require minima below δ*, positive fractions at most
1/4, and equality under complementing every bit
since all multipliers are odd. Require both pair
formulas, the three-count minima above and the lower
bound from the central disagreement for each odd chain
length at least three. The lower bound for a **closed**
minimum is weak. Require the largest minimum never
decrease when the list grows.

For each chain length 3 through 8 separately predict

1. The largest minimum strictly increases from the
   preceding length.
2. Some maximizing word has exactly one interior
   index whose two neighboring bits differ.
3. The all-zero word attains the largest limiting
   fraction at 1/8, allowing ties.

These guesses test whether the isolated disagreement
and the common center also explain finite extremes.

### What can we actually reach by tick 131,071?

In `ticks.csv` test every integer tick 0≤t<2^17 at
δ=1/8. Use `range` for the two contiguous lists 2
through 7 and 2 through 9 as in 327, plus `first` and
`chain` through length 5 as above. For each of the
384 words save list name, length, last count, word,
first hit (blank if absent), total hits and exact
limiting fraction. Compute the fractions independently
of any saved files. For the contiguous lists require
the product 4^(−length).

The driver brackets each √(n²+1) on a binary mesh
of width at most 2^(−128) by integer square roots.
For t>0 certify the integer part of 16t√(n²+1).
Modulo eight, residues 7,0 select bit 0 and 3,4
select bit 1. Negating the angle has no effect.
At zero take bit 0. The checker instead finds the
nearest integer to 4t√(n²+1) and compares the distance
to 1/4 by squaring with integers. Below 1/4 its parity
gives the bit. Treat zero separately. No positive
tick can give a rational endpoint.

Require the all-zero word first at tick zero,
agreement of first hits and totals, and aggregation
consistent with extending a list. For each prefix
word the two child totals together cannot exceed its
total and neither child can hit earlier. For the two
contiguous ranges apply the same check over four
extensions by two bits.

Predict all 64 shorter contiguous words hit, at least
one longer contiguous word misses, and both alternating
eight-bit words hit. Score those alternating words
separately. For each shared-class list predict that
every word hits and, separately, that every hit count
differs from 2^17 times its limiting fraction by at
most 25% of that benchmark. Long-run fractions alone
give no such guarantee.

These finite checks test one search window, the first
collisions and the short chains. The uniform sharp
margin relies on the proof for arbitrarily long lists.
