# 333 · Can the same coin tosses reveal and hide the count?

[329](../329-radius/) constructed a special random radius
where one noisy arrow at a prepared time can show any
table of answers. The radius takes values in a set of
length zero, yet no individual value has positive
probability. Does the simple coin rule of [321](../321-noise/)
have the same property?

## Predictions

Use the angle in turns

    n x − t νₙ(R) + error   modulo one,
    νₙ(R) = 2R(√(R²+n²)−R).

Use this fixed random radius in [1,4/3] throughout all
the readings of the same count

    R = 1 + Σ_{j≥1} eⱼ 4^(−j),

where eⱼ are independent fair zero or one digits.
Draw it independently of n. Keep the observer and
screen of 329. With equal priors take either a uniform
prime or a uniform composite in [N,2N) passing the
screen. The screen excludes multiples of every prime
through ⌊√(10 log₂ N)⌋. Keep all primes, as N exceeds
the cutoff. The observer knows the lists, N and the
radius law, with an independent private seed. Use
independent uniform errors on [−ε,ε], with 0<ε≤1/2
fixed, independent of the count, radius and seed.

1. With just the noisy angles predict balanced accuracy
   tends to **1/2**, even for unlimited waiting and
   settings chosen anew for every range and earlier
   report. Use measurable rules. Keep a common finite
   bound on the expected number of looks under either
   group. No reference signal carrying R is available.
2. Given the exact frequency instead, predict **the
   whole count is recoverable almost surely** for every
   integer n≥2. Give an explicit sufficient precision
   for a prescribed error chance on a finite list.

The first prediction concerns information available from
the angles. The second gives a separate and much stronger
type of measurement. We challenge both by testing how
the same digits affect long waits and how often frequency
intervals overlap.

## Why curvature matters at a long wait

Write e(v)=exp(2πiv). The average arrow for position
zero has length |E e(tνₙ(R))|, with expectation over
the radius. We claim this tends to zero as |t| grows,
**uniformly in n≥4**. With νₙ replaced by 2Rn this
claim would be false.

Put s=√(R²+n²), v=R/s. Differentiating with respect
to R gives

    νₙ′ = 2(s−R)²/s,
    νₙ″ = −2(1−v)²(2+v).

Hence 1≤|νₙ″|≤4 for n≥4, since 0<v<1/2. By reflection
take t positive. For large t choose L with
4^(3L)≤t<4^(3L+3). Write R=X+4^(−2L)Z, where X
retains just the first 2L digits and Z independently
has the original digit law for R−1. Taylor expansion
gives

    tνₙ(R) = tνₙ(X)+u Z + O(4^(−L)),     u=t4^(−2L)νₙ′(X).

The error follows from the curvature bound and |Z|≤1/3.
A phase error of size h changes an arrow by at most
2π|h|. Conditional on X the magnitude of the average
for the linearized phase is

    |E e(uZ)| = ∏_{j≥1} |cos(πu/4^j)|.

Use independence on every finite prefix and uniform
convergence of the digit sum. The derivative of u in X
has absolute value between 4^L and 256·4^L. Thus the
integers floor(u) range over an interval of length at
most 100·4^L. Each integer has probability at most
2·2^(−L) because its preimage has length at most 4^(−L)
and meets at most two half-open grid cells of that length,
each of mass at most 2^(−L).

Write the lowest L base-four digits of floor(u) including
leading zeros. For j=2,…,L consider the pair at positions
j and j−1 from the low end. If different from 00 and
33, the fractional part of u/4^j lies between 1/16 and
15/16. The cosine costs a factor at most cos(π/16)<1.

How often can fewer than L/100 pairs cost this factor?
For precisely r exceptional pairs, specify the first
digit, the r locations that are neither 00 nor 33, and
at most four choices at each such location. The other
digits are forced if possible. The count of words with
at most L/100 exceptions is at most

    4 Σ_{r≤L/100} binom(L−1,r) 4^r
      ≤ 4 · 100^(L/100) (1+4/100)^(L−1)
      ≤ 4 · 2^(L/2).

Each word occurs at most 101 times in the whole integer
range because it specifies a residue modulo 4^L. Thus
their combined probability is O(2^(−L/2)). On all other
words the cosine product is at most cos(π/16)^(L/100).
Together with the Taylor error this proves the claim.
All constants are independent of n and the time.

## What if a later reading cancels the first?

Use TV and the [smoothing argument of 327](../327-retune/PLAN.md#how-the-observation-budget-enters).
Cap the path at m≥1 reports, padding early stops. For
0<η≤1 smooth each angular error by two additional uniform
errors of half-width ηε. The change in L¹ on paths is at
most mη per group by integrating later reports first.
Fixing the seed and report vector fixes all the settings.
The product density for this path has an absolutely
convergent Fourier expansion with sum of absolute
coefficients at most (C log(e/η)/ε)^m, for a constant C.
Each term at angular harmonics h_j is proportional to

    e(αn + τνₙ(R)),

where α and τ are real numbers from combining the settings
and the h_j. The **same R** enters every factor. Large
chosen times could still yield τ=0 or a small τ.

For |τ| above a large fixed T the radius average is
uniformly small by the preceding argument. For |τ|≤T
use the [linear prefix bound D₁ of 327](../327-retune/PLAN.md#a-bound-for-all-polynomial-phases-at-once).
At fixed R write

    νₙ(R) = 2Rn−2R² + 2R³/(√(R²+n²)+n).

The last term is decreasing, at most R³/n. Thus by
summation by parts the two population averages differ
by at most D₁(1+2π T(4/3)³/N), uniformly in α and
the radius. This goes to zero for each T. Taking T
large then N large proves convergence uniformly in
both α and τ.

Average each path density termwise over R and the two
populations. The absolute coefficient bound now gives
a uniformly vanishing difference on the smoothed paths
at fixed m,η. Integrating over the seed and reports costs
volume one. Let η decrease and then m increase, using
the expected cost bound to make the omitted probability
small. Thus the original history TV tends to zero.
This compares all measurable decisions, including those
using the entire history.

## What the frequency itself tells us

At depth b≥0 keep the first b digits of R. Call the
result X. Every such prefix has mass 2^(−b) and its
interval is

    [X, X+4^(−b)/3].

The 2^b intervals all have length l_b=4^(−b)/3 and any
gap between consecutive intervals is at least 2l_b.
The radius law gives zero mass to any point and the
total length of these covers goes to zero.

For each count take the images of all depth-b intervals
under its increasing frequency function. Suppose the
frequency is given in a bin of width

    w = 4^(−b)/100.

Return the **smallest** candidate count whose image
interval meets this bin. The true count always fits.
A mistake at count n needs a smaller m≥2 with some
image interval within distance w of the true interval.
Call a depth-b prefix of n with this property ambiguous
for m.

### Matching a larger count to a smaller one stretches the radius

Suppose r,s in [1,4/3] satisfy

    |νₙ(r)−νₘ(s)|≤w,      n>m≥2.

Set V=νₙ(r). The matching radius g(r) giving νₘ(g)=V
exists in (r,27/20). Indeed νₘ(r)<V and
νₘ(27/20)−νₘ(4/3)>1/100 since on [1,3/2] its
derivative is at least 4/5. This follows by decreasing
in radius and increasing in count, with equality at
3/2 and m=2. Hence |g(r)−s|≤5w/4. For two such
matches, g exists throughout the intervening interval
by monotonicity in r.

By the inversion in [329](../329-radius/),

    g/r = √((n²−V)/(m²−V)) > n/m,
    g′  = (g/r)(V+2g²)/(V+2r²).

The derivative identity also follows by writing
νₙ′(r)=V²/[r(V+2r²)]. Thus n/m<g′<19/10 using
V≥2(√5−1)>12/5 and 1≤r<g≤27/20.

### Discard at least one descendant

Take h the least integer with 4^h≥4n/(n−m).
At any depth j≤b−h, fix one prefix interval of length
l_j. We claim its leftmost and rightmost depth-(j+h)
descendants cannot both contain ambiguous depth-b
prefixes for m.

Otherwise take a match r,s from one and r′,s′ from
the other, with r<r′ in the respective extreme
descendants. Take s,s′ in the matching depth-b
intervals for m. The distance between s and s′ is at
most

    (19/10)l_j + 5w/2 < 2l_j.

Indeed w/l_j=(3/100)4^(j−b). Thus s and s′ are in
the same depth-j interval. But

    s′−s > (n/m)(1−2·4^(−h))l_j − 5w/2 > l_j.

To check the last step, the coefficient of l_j before
subtracting the tolerance exceeds one by at least
(n−m)/(2m)≥2(n/m)4^(−h), while 5w/(2l_j)≤.075·4^(−h).
This contradiction proves the claim.

Among every 2^h children after h more digits at least
one branch is therefore excluded. Iterating from depth
zero bounds the ambiguous fraction above by

    (1−2^(−h))^floor(b/h).                                  (1)

For all n≤M sum over smaller m and take the least
h with 4^h≥4M in (1), using that the bound increases
weakly with h. The error probability is at most

    (M−2)(1−2^(−h))^floor(b/h).

This gives a finite choice of b at any positive target
error. The bin width decreases exponentially in b.
The estimate is sufficient and may be very conservative.

With the exact frequency, take the smallest count whose
image of the infinite digit set contains it. This uses
compact sets so the decision is measurable. At each
actual count n any smaller exact match requires ambiguity
at every depth. Its probability is zero by (1) and the
finite sum over m. This proves recovery almost surely,
with no prior range needed. We make no claim of success
for every infinite digit sequence.

## Tests before scoring

Use standard Python with integers and fractions in
`coins.py` and independently in `check.py`. No pilots
or external input tables.

### Long waits designed to preserve the average

Use n=4^s with s=1,2,4,8,16 and t=4^j/2 with
j=4,8,12,16,20,24. In the linear approximation 2Rn
the mean arrow has length

    ∏_{k≥1} cos(π/4^k) > .68.

Indeed 2nt is a power of four, so the first s+j
digits contribute whole turns. Keep the factor √2/2
and bound the product of the rest below by
1−Σ_{k≥2} π²/(2·16^k) = 1−π²/480.

For the true frequency we want upper bounds valid
without approximating the entire phase or summing
until all the arrows stop moving. Use prefixes X of
length b=j/2+3. After linearizing only the remaining
digits the error in average arrow length is at most

    E = (4/9)(22/7) t 4^(−2b)

by |ν″|≤4 and π<22/7. Take absolute values on each
prefix and keep only the first K=j−b+4 cosine factors.
For each prefix form D=floor(2^32 νₙ′(X)) and for
k=1,…,K use dₖ equal to the distance to the nearest
integer of

    t D / (2^32 4^(b+k)).

Use dₖ′=max(0,floor(2^16 dₖ)−1)/2^16. This bounds
the true distance below. Indeed the error from the
derivative rounding is at most
t/(2^32 4^(b+1))≤2^(−17) on the grid. For distance d
in [0,1/2] use

    cos(πd) = 1−2 sin²(πd/2) ≤ 1−4d²

by concavity of sine between zero and π/4. Hence each
prefix costs at most

    ∏_{k=1}^K (1−4(dₖ′)²)

for its linearized magnitude. Average this product
over all 2^b prefixes. In `resonance.csv` record s,j,b,K,
the product average, E and the smaller of one and their
sum. The driver uses ν′=2√(X²+n²)−4X+2X²/√(X²+n²)
with outward decimal root bounds of width 10^(−48).
Independently use the squared-difference form of ν′,
dyadic root brackets of width 2^(−160) and folded
distances using integer residues. Require every derivative
floor certified and the linear lower bound verified.

Predict the true-frequency upper bound beats .68
at every j≥12, falls below .10 at j=24 for each s,
and decreases strictly on the tested j≥12 for each
fixed s. These are guesses about this particular
bound. A poor bound leaves the actual length open.

### Try to keep overlapping ranges of frequencies

For m=4,16,64,256,1024 take n=m+1. For each
b=2,4,6,8,10,12,14,16 count the depth-b prefixes of
n with some frequency interval for m within w of
their frequency interval. Use closed intervals and
include distance exactly w. Write `overlap.csv` with
n,m,b,h, the number of ambiguous prefixes, their
fraction and the upper bound (1). Require the bound
to hold at each pair and depth and the fractions
never to increase with b for a fixed pair.

As a control, replace the competing frequency functions
by r+1/4 for the larger label and r for the smaller.
Their slopes agree. Require exactly half the prefixes
ambiguous. Those starting with zero move to their
partner with first digit one, and the other half move
beyond the allowed range. Record the ambiguous count
in the last column of the same table.

Use sorted intervals. The driver compares endpoints
by algebra. For a,b positive integer counts, r,s
rational radii, decide whether νₐ(r)≤ν_b(s)+w by
testing

    ν_b(s)+w + (ν_b(s)+w)²/(4r²) ≥ a².

Use ν_b(s)²=4s²(b²−ν_b(s)) to reduce this to a linear
comparison with one square root. Check its sign before
squaring. Independently bound each frequency at the
rational endpoints by dyadic integer square roots using
2^(−128) units or finer and compare both inner and
outer bounds. All ambiguous counts must agree.

Predict all prefixes still ambiguous at b=4 for
m=1024 and fewer than a quarter ambiguous at b=16
for **each** adjacent pair. Predict a positive ambiguous
fraction in at least one pair at b=16. Ambiguity is
a necessary condition for a possible mistake toward
the smaller count. The test gives an upper bound on
the risk of that error.

Report each failed prediction separately. Unresolved
intervals or different results between implementations
leave the affected tests open. None of the finite
comparisons establishes the limits for noisy angles
or exact frequencies.
