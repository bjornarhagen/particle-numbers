# 397 · How many signs give a perfect prime label?

For a single pure count, [396](../396-capacity/PLAN.md#certainty-for-any-labels)
reduces the cost of certainty to counting
splits in a binary tree. How does the tree
change when we need only the prime label?
Does throwing out the most easily recognized
composites make the task cheaper?

## Instrument and predictions

Take an integer n in [N,2N). Compare the
full promise to the screened one of
[393](../393-gaps/), removing multiples
of primes through z=⌊√(10 log₂ N)⌋.
Both labels are known lists. The output
must be correct with probability one for
every allowed n. Keep the same n and at
each step choose real x,t in turns. Receive
one binary answer with plus probability

    [1+cos(2π(nx−t))]/2.

Every reading uses fresh randomness. Count
signs with a worst-case cap, allowing exact
settings, a private independent seed and
free computation. Write T for the least cap
with all settings fixed before the signs
and D for the least with settings allowed
to depend on previous signs.

Use natural logs unless marked. Put

    L=log N,     H=2^k ≤ N < 2^(k+1),
    A=number of primes in [N,2N).

Predict for **both** promises

    T ∼ A log₂ L.                                             (1)

For adaptive measurements predict, for any
fixed 0<ε<5/37 and sufficiently large N,

* Full promise. D is k or k+1. It equals k
  at N=H and k+1 if N−H≥N^(7/12+ε).
* Screened promise. D is k−1 or k. It
  equals k−1 throughout H≤N≤3H/2, and
  k if N−3H/2≥N^(32/37+ε).

Thus at powers of two the full promise
costs exactly k adaptive signs and screening
saves one. Increasing N past the power of
two raises the full cost by one outside a
short range. The corresponding rise after
screening waits until at least halfway to
the next power of two. The width estimates
leave open where the costs can fluctuate
near each transition. No real-zero gap (G)
is needed.

## Which splits count?

At depth j group the allowed counts by
residue modulo 2^j. A group splits on the
next binary digit. Call it a mixed split
if both children are nonempty and the
group contains both labels. By 396, T is
the total number of mixed splits and D
is the most such splits on one path. A
setting can force opposite signs only
across one split, and the observer can
read the next digit given the earlier ones.
The [proof in 396](../396-capacity/PLAN.md#certainty-for-any-labels)
handles settings giving random signs on
some or all remaining counts.

Only depths j=0,…,k can split, since
2^(k+1)>N. At depth k the only possible
pair in a group is n,n+H. Such a pair
requires n∈[N,2N−H), empty at N=H.
After screening, depth zero cannot split
since all counts are odd.

## A whole half interval lost to one small prime

On the full interval every ancestor of
a splitting node also branches. On the
path to any mixed node these ancestors
are mixed too. For a direct check, when
a pair has difference 2^j, the interval
contains every integer in between. The
lower endpoint has a sibling in every
earlier group, at distances 2^i for i<j.

For large N, [393](../393-gaps/PLAN.md#a-gap-near-the-width-of-the-interval)
supplies a prime and composite separated
by H/2. It also supplies such a pair at
distance H when N−H≥N^(7/12+ε). This
proves the full prediction. In fact, once
there is a mixed pair at H/2, D=k+1 if
and only if a mixed pair exists at H.

For the screened promise, having k mixed
splits requires all depths 1 through k.
Thus a pair n,n+H is forced at the last
split, together with some count in the
sibling class at depth k−1. Below we take
k≥2 and z≥3. Since 3 does not divide H,

    n,      n+H/2,      n+H

have all three residues modulo 3. If both
endpoints survive, the middle count is
excluded. The sibling must instead lie
at or beyond n−H/2 or n+3H/2. The three
counts then span at least 3H/2. Even at
N=3H/2 the largest possible distance is
only 3H/2−1. This proves D≤k−1 for
H≤N≤3H/2.

## How to populate a long screened path

Use B=2^b equal to H/2 or H. We claim

    N−3B/2 ≥ N^(32/37+ε)     implies     D≥b                (2)

for all sufficiently large N. This covers
H/2 throughout our range since N−3H/4
is at least N/4. At B=H it proves the
rise to k after the stated margin.

Let P be the product of **all** odd
primes through z. Choose

    J=z+⌈log₂ P⌉.

Then J≥z and 2^J≥P. The [elementary
estimates of 380](../380-grids/PLAN.md#how-many-counts-survive-a-longer-screen)
give log P=O(z), so J=O(√L) and J<b−1
eventually. We seek a prime n close to
the start of the interval, with n+B a
screened composite. The group containing
n at depth b then gives one mixed split.
To make the ancestors split too, we will
provide a survivor in each sibling class
at depths 1,…,b−1.

### Pick the offsets for the last J levels

For i=0,…,J take

    h_i = a_i B/2^i,       a_i odd and positive.

Use a₀=1 and a₁=3. This gives offsets B
and 3B/2. At i≥2 require a_i<3·2^(i−1).
Thus every h_i≤3B/2. The count n+h_i
will differ from n first at bit b−i,
numbering the low bit zero.

For each odd prime p≤z we need a nonzero
residue r_p different from every a_i/2^i
modulo p. We will set n≡−B r_p modulo p.
Construct these choices together. On first
reaching i=p−2, fix r_p avoiding 0 and
the previous i fractions. At most p−1
residues are excluded. At each step choose
a_i to avoid r_p·2^i for all primes with
r_p already fixed. This ensures the desired
condition on all fractions. Since J≥z every
required prime enters.

At i=0 there is no restriction. At i=1
take r₃=2. The required choice a₁=3 works.
For i≥2 there are t=3·2^(i−2) odd choices.
One forbidden residue modulo each p excludes
at most ⌈t/p⌉ of these. Here are upper bounds
on exclusions by adding these ceilings over
all odd primes through i+2, even if z is
smaller.

| i | t | At most excluded |
| ---: | ---: | ---: |
| 2 | 3 | 1 |
| 3 | 6 | 4 |
| 4 | 12 | 7 |
| 5 | 24 | 17 |
| 6 | 48 | 33 |
| 7 | 96 | 66 |

At i≥8 use inclusion and exclusion on the
odd choices. For any subset the Chinese
remainder theorem gives a single forbidden
intersection modulo the product d, in a
sequence of step two. Its count differs
from t/d by at most one. Thus the number
left is at least

    t/(i+2) − 2^⌊(i+1)/2⌋ > 0.

Indeed the independent proportion is at
least ∏_{u=2}^{i+2}(1−1/u)=1/(i+2).
There are at most ⌊(i+1)/2⌋ odd primes
through i+2. The displayed inequality
holds at 8 and 9 since 192/10>16 and
384/11>32, and the ratio of terms
increases on raising i by two.

### Require one prime in one progression

Choose an additional prime z<r≤L² by the
dyadic estimate of 380. Require n odd,

    n ≡ −B r_p   modulo each p dividing P,
    n ≡ −B       modulo r.

This is a reduced residue modulo 2Pr,
since B is a power of two. The log modulus
is O(√L). By the [first interval estimate
of 393](../393-gaps/PLAN.md#a-simpler-first-bound)
there is a prime n in this class with

    N ≤ n < 2N−3B/2.

Explicitly, use [Thorner and Zaman,
Theorem 1.1 and Remark 1.2](https://arxiv.org/pdf/2108.10878v2#page=1)
with x=2N−3B/2−1 and length N−3B/2.
By their [(1.2) and (1.7)](https://arxiv.org/pdf/2108.10878v2#page=2)
the multiplier is at least a constant
times (2Pr)^(−1/2). Their main term thus
exceeds x^(32/37+ε/2) for large N by
(2). Their exponential error is relatively
o(1) since the denominator in its exponent
is O(√L+L^(2/3)(log L)^(1/3))=o(L).

Now n+B is a multiple of r larger than r.
Every n+h_i is odd and avoids all primes
in P by construction. Thus the required
last splits exist. For earlier depths
1≤j<b−J the sibling class of n modulo
2^(j+1) contains at least
⌊N/2^(j+1)⌋≥2^J consecutive members of
that progression, all odd. Its step is
coprime to P, so at least one member
avoids all primes in P. Every one of
these groups already contains n and n+B
of opposite labels. All b desired splits
are mixed. This proves (2).

## Count the mixed splits at one depth

We next prove (1) by elementary estimates.
On either promise each mixed split contains
a prime. By 380, A is bounded above and
below by positive constants times N/L.
Consequently

    T ≤ Σ_{j=0}^k min(2^j,A)
      ≤ A[log₂(N/A)+O(1)] = A[log₂ L+O(1)].

For the lower bound fix any 0<δ<1/2 and
consider depths j with

    L^δ ≤ X=N/2^j ≤ L^(1−δ).                               (3)

We will prove that at each such depth
all but o(A) primes occur alone among
primes in their group, with at least one
screened count in the sibling class. The
errors will be uniform in j. This gives
A−o(A) **distinct** mixed splits also for
the full promise. Summing over
(1−2δ)log₂ L+O(1) depths and taking δ
down to zero will prove (1).

### An elementary bound for avoiding residues

For a sufficiently small absolute c>0
let y=U^c. In U consecutive integers
forbid ν_p residues modulo each odd prime
p≤y, with 0≤ν_p≤2. Uniformly the number
remaining is bounded above and below by
constant multiples of

    U ∏_{3≤p≤y prime} (1−ν_p/p).                            (4)

We give details since we use this both for
primes close in residue and for screening
inside one sibling class.

Repeat the [grouped inclusion and exclusion
of 393](../393-gaps/PLAN.md#keep-the-total-modulus-small),
grouping by

    y^(1/2^(l+1)) < p ≤ y^(1/2^l),       l≥0.

The sum of ν_p/p within each group is
bounded by a constant C by the reciprocal
estimate in 380. In each group use even
truncation degree 2(u+l), with u a large
fixed positive integer, and for a lower
bound use one degree less. The even sum
U_l majorizes the zero-hit indicator I_l
and the odd sum L_l minorizes it, using
the binomial identity in 393. Bound ∏ I_l
above by ∏ U_l and below by

    ∏ U_l − Σ_l (U_l−L_l) ∏_{i≠l} U_i.

This follows by telescoping, since U_l
and I_l are nonnegative. Use nonempty
groups only.

Under independent hits of chances ν_p/p,
each E I_l≥exp(−3C), since ν_p/p≤2/3.
Also E(U_l−L_l)≤C^a/a! for a=2(u+l),
by expanding the ath power of the sum
of probabilities. Pick u so the sum of
these bounds is below exp(−3C)/2.
Independence across groups then places
the lower product estimate in expectation
above half of ∏ E U_l. This also bounds
∏ E U_l above by twice ∏ E I_l, giving
both comparisons to (4).

In each product expansion an intersection
has modulus

    d ≤ y^(Σ_l 2(u+l)/2^l) = y^(4u+4).

Its actual count differs from U times the
independent probability by at most ∏_{p|d}ν_p
by counting residue classes. This is at most
d, and each d occurs at most once per
product. There are O(1+log y) products.
Take c<1/(16u+16) so the total error is
O((1+log y)√U). The product in (4) is
at least a constant times 1/log² y. Indeed
(1−2/p)/(1−1/p)²=1−1/(p−1)², whose
product over odd primes is positive by
summability, and 380 gives the estimate
for the remaining product. Thus the error
is negligible. This proves (4).

### Few prime companions

For a positive distance h bound the number
of primes n with n+h also prime, both in
[N,2N). On this interval avoid 0 and −h
modulo each odd prime p≤N^c. They are two
residues unless p divides h. Thus (4)
gives the upper bound

    O(N/L²) ∏_{p|h, p odd prime} (1+1/(p−2)).

For h=t·2^j the product depends only on
t. Its sum over positive integers t≤X
is O(X). Indeed expand over subsets of
odd prime divisors, with product d, and
bound the count divisible by d by X/d.
The result is at most
X ∏_{p odd prime} (1+1/(p(p−2))), finite
by summability. Thus at most O(NX/L²)=o(A)
primes have a prime companion in the same
group at depth j, counting both endpoints
of each pair.

### Most primes have a screened sibling

First transfer a simple probability bound.
Recall the odd screen product P. In any
one reduced residue modulo P there are
U∼N/P integers in the interval. Index
them consecutively in that progression.
Primes among them avoid one residue of
the index for every prime z<p≤U^c, since
the step is coprime to p. Use (4) with
no exclusions for p≤z. Together with
the product estimate in 380 this gives
at most O(N log z/(P L)) primes in that
class. There are φ(P) of order P/log z
reduced residues, and all these primes
are on reduced residues. Thus for **any**
event depending on n modulo P, a uniform
prime gives at most a constant times the
probability under a uniform reduced residue.

For each sign separately consider the
following R=⌊X/4⌋ offsets

    ±(2i+1)2^j,      0≤i<R.

All have magnitude less than N/2. For
n in the lower half use plus and in the
upper half use minus. The resulting counts
are in [N,2N) and in the sibling class.
For either sign we show separately, without
restricting the half, that a uniform reduced
residue n modulo P has at least one offset
avoiding the odd screen primes with probability
tending to one. Then the transfer just
proved and a union bound cover both signs
for all but o(A) primes n. Parity is already
correct since j≥1 for large N in (3).

Under the uniform reduced law, the residues
at distinct odd screen primes are independent
and uniform on nonzero residues. Reveal them
first for p≤y=R^c, where y<z by (3).
Each excludes one residue of i, so by (4)
at least a constant times R/log R indices
remain. Let Z count the survivors after
also exposing the remaining residues. Each
later p removes any one index with probability
at most 1/(p−1). Thus the conditional mean
of Z is bounded below by a constant times

    (R/log R) ∏_{y<p≤z prime}(1−1/(p−1))
        ≫ R/log z.

Here the product has order log y/log z
by the same convergent correction to the
usual prime product as in 393.

Reveal the primes y<p≤z in order and follow
the changing conditional mean of Z. Just
after exposing a residue at p, this mean
is the sum of future survival probabilities
over currently surviving indices. Given the
past, it is a constant minus the weight W
of indices newly removed at p, weighting
each by its future survival probability.
We have

    0≤W≤R/p+1,       E(W | past) ≤ R/(p−1).

The first bound counts one residue among
the consecutive indices and the second uses
uniform nonzero residues for n. Thus the
conditional second moment of the change
is at most E(W² | past)≤(R/p+1)R/(p−1).
Changes have zero conditional mean, hence
their cross products have mean zero as
well. Adding the bounds gives variance
after the initial exposures at most

    O(R²/y + R log log z) = o((R/log z)²)

uniformly by (3), since R grows at least
as a positive power of L. Chebyshev's
inequality gives probability o(1) for
Z=0. This proves the sibling assertion.
Together with the estimate on prime
companions it proves (1).

## Finite checks and challenges before scoring

Use standard Python and exact arithmetic.
No pilots or input tables. Check all
fields, row counts, order and headers.
Keep misses including equality on strict
forecasts. A disagreement or failed required
check leaves the affected claim open. The
limiting results require proof review.

Take k=7,…,15 and H=2^k. In this order
take the following eleven values of N.

* H, H+1, 5H/4.
* 3H/2 plus each of −1,0,1,2,4,8,16.
* 7H/4.

For each N take the full promise followed
by the screened one. Use exact comparisons
of powers of two to N¹⁰ for the cutoff.

### What to record

In `trees.csv` save 198 rows with k, N,
cutoff (zero on the full list), numbers
of primes and composites, T and D, and a
witness p,c. Take the smallest prime p
whose path has D mixed splits. Let c be
the smallest composite in its last mixed
split. That split must have two children
each of just one label, with opposite
labels between children. Otherwise a
later mixed split on some path would
exceed D.

In `depths.csv` use the same order and
then j=0,…,k, giving 2,376 rows. Give
k,N,cutoff,j, then

* the number of groups with a prime,
  the number with exactly one prime,
  and the number with exactly one prime
  and a nonempty sibling for that prime,
* the number of mixed splits,
* a 0 or 1 for whether the group of p
  is a mixed split, and the least allowed
  count in p's sibling class, or zero for
  an empty sibling.

The sibling class consists of counts
congruent to p+2^j modulo 2^(j+1). Give
its minimum even on levels where only
one label occurs in the group of p.

### Controls

The driver crosses out multiples, builds
the tree recursively by low binary digits,
and maximizes the number of mixed splits
on a path by working back up the tree.
It can obtain sibling minima in a separate
pass. The checker tests each classroom
label individually, groups by residues
separately at each depth and adds the
number of mixed splits for each prime.
Independently rebuild T,D and the witness.
Aim for seconds to a minute on one CPU.

Require nonempty lists and the same prime
list under the two promises. Require
1≤D≤T≤one less than the total list size,
T bounded above by Σ_{j=0}^k min(2^j,A)
and D≤k+1. Require screening to increase
neither cost. Enforce D≤k on the full
list at N=H and on every screened list.
Enforce D≤k−1 when screened and N≤3H/2.
Require each mixed split counted at a
prime-bearing group and every single-prime
group with a nonempty sibling counted as
mixed. Require the mixed counts to sum to
T and the witness flags to D. At each
flagged depth check the indicated sibling
exists. The last flagged depth must equal
the first binary digit where p and c differ.

### Forecasts

* At N=H predict D=k on the full list
  and k−1 after screening, for each k.
  At both N=5H/4 and N=3H/2 predict
  k+1 on the full list and k−1 after
  screening. At N=7H/4 predict k+1
  on the full list and k after screening.
* In the screened cases at N=3H/2+1
  predict at least one k reaches D=k
  and at least one falls short. At
  N=3H/2+16 predict at least five of
  nine reach D=k.
* For every k at N=H predict T>A on the
  full list and a strict drop in T after
  screening. At H=32,768 predict the
  screened T also exceeds A but is less
  than three quarters of the full T.
