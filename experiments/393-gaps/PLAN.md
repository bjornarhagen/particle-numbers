# 393 · How many sites does one perfect prime answer cost?

[311](../311-sorter/) allows a sorter wired
with the labels to send all true cases to
one port and all false cases to the other.
How many positions around the ring must
it collect, even when the input is promised
to be **one pure wave**?

## Instrument and predictions

On [N,2N) use two versions of the promise.
In the full version every integer is allowed.
In the screened version remove multiples of
primes through z=⌊√(10 log₂ N)⌋ as in
[380](../380-grids/). In both versions call
the two labels prime and composite, and
assume both lists are nonempty. Take N large
enough that all primes in the interval pass
the screen.

Choose s sites at positions y_j in laps with
positive weights a_j summing to one. With
e(t)=exp(2πit) the collected state is the
unit vector in ℂ^s with entries

    ψ_n(j)=√a_j e(n y_j).

An unknown common phase is harmless. Allow
any fixed orthogonal projection Π, including
one designed using both lists. The two ports
receive powers ‖Πψ_n‖² and 1−‖Πψ_n‖².
Demand exactly one and zero in the right
order at **every** promised n. Equivalently
one random port outcome with those probabilities
must always give the correct label.

This is a fixed, lossless idealization. It
does not cover reading the exact value of
a fractional power and comparing it to a
threshold, collecting a different state
after a first answer, or testing arbitrary
mixtures of inputs. We count sampled sites,
allowing arbitrary setting precision and
free routing with all labels supplied.

For any fixed ε>0 predict the minimum
number s satisfies

    0 ≤ ⌈N/g⌉−s ≤ O_ε(N^(7/12+ε)),                          (1)

where g=1 in the full version and g=2
after screening. More precisely, for all
sufficiently large N the first missing gap
defined below gives the **exact** minimum.
Every optimizer must have equal weights
and a particular regular spacing after
scaling positions by g. The arithmetic
input here needs no real-zero gap (G).

## An elementary test on any two finite lists

Allow disjoint nonempty lists with all
differences divisible by g. For the two
versions above use the stated g, since the
screen removes every even count. Form the
positive integer gaps across the two labels

    D={ |p−c|/g : p prime, c composite },
    m=min{ k≥1 : k∉D }.

The port condition is equivalent to

    Σ_j a_j e(k g y_j)=0        for every k∈D.               (2)

Indeed the port subspaces are orthogonal,
and the cross inner products are precisely
these sums or their complex conjugates.
Conversely (2) makes the spans of the two
lists orthogonal. Project onto the prime
span. No independence within a label is
required.

### Every missing gap gives a candidate

Since 1,…,m−1 all belong to D, the m vectors

    (√a_j e(r g y_j))_j,      r=0,…,m−1,

are orthonormal by (2). This is an
auxiliary family, whether or not the
corresponding counts are promised inputs.
Hence **s≥m** even with unequal weights
and arbitrary sites.

At equality the square matrix of these
columns is unitary. Each row has squared
length m a_j=1, so the weights are 1/m.
The inner product of two different rows
is a geometric sum. It vanishes exactly
when the two values e(g y_j) have ratio
a nontrivial mth root of unity. Thus the
m scaled sites must be the m equal marks
around the circle, up to rotation. At
g=2 either lift of each mark is allowed.

For any q≥1 use q sites at j/(gq),
j=0,…,q−1 with equal weights. The resulting
sum at a gap k is one if q divides k and
zero otherwise. In fact the device can
route the orthogonal modes indexed by the
count differences divided by g modulo q.
Choose any promised count as the reference.
A residue receiving both labels would
cause a collision.

It follows that equality s=m is possible
**exactly** when no multiple of m belongs
to D. Otherwise s≥m+1. In particular when
2m>max D we know the exact minimum and
every optimal design of sites and weights.
In [N,2N) the largest scaled gap is at most
⌊(N−1)/g⌋. Thus q=⌈N/g⌉ always works.

### Two small promises

* Use 11,12,15, giving gaps 1 and 4.
  The first missing gap is 2 but two
  sites would force equally weighted
  opposite positions and fail at 4.
  Three equal marks work.
* Use 7,9,10, with gaps 2 and 3. Two
  sites would need equal weights to cancel
  even one moment, and their phase ratio
  would satisfy r²=r³=−1, impossible.
  The first equal grid that works has four
  marks. Yet **three sites suffice**.
  Put them at 0 and ±1/5 with weights
  proportional to φ,1,1 where φ=(1+√5)/2.
  For ζ=e(1/5) put x=ζ+ζ⁻¹. The geometric
  sum gives x²+x=1 and x>0, so x=φ−1.
  Then ζ²+ζ⁻²=ζ³+ζ⁻³=−φ. Both moments
  vanish after adding the central weight.

In the second example even arbitrary positive
weights on three regular marks fail at gap 3.
It illustrates why testing only regular grids
needs a separate lower bound.

## A gap near the width of the interval

We show that for every integer h with

    1≤h≤N−N^(7/12+ε),                                      (3)

there is a prime p and a composite p+h in
the full interval. For even h the composite
also passes the screen. Take 0<ε<5/12,
which suffices for (1). Put L=log N with
natural logarithms unless marked.

This gives all scaled gaps through
⌊(N−N^(7/12+ε))/g⌋. Thus m differs from
⌈N/g⌉ by O_ε(N^(7/12+ε)) and 2m>max D
eventually. The finite argument then gives
both (1) and the exact conclusion.

### A simpler first bound

First replace 7/12 by 32/37 in (3), with
0<ε<5/37. For odd h we need only an odd
prime in [N,2N−h), since p+h is even and
greater than two. For even h choose a
residue for p modulo each prime ℓ≤z,
avoiding 0 and −h. At ℓ=2 these coincide,
and at larger primes at least one choice
remains. Choose also a prime z<r≤L²
not dividing h. Such r exists for large N.
The log of the product of primes in
(L²/2,L²] is at least a constant times
L² by the [elementary bounds of 380](../380-grids/PLAN.md#how-many-counts-survive-a-longer-screen),
whereas log h≤L. Require p≡−h modulo r.
Then p+h is a multiple of r larger than r
and passes the screen.

These conditions specify one reduced residue
modulo q=r∏_{ℓ≤z}ℓ by the Chinese remainder
theorem. We have log q=O(√L) by 380. For
odd h just use q=2. Apply [Thorner and
Zaman, Theorem 1.1](https://arxiv.org/pdf/2108.10878v2#page=1)
with x=2N−h−1 and H=N−h for their interval
length. Even in the presence of an exceptional
zero, their multiplier is at least a constant
times q^(−1/2) by [Remark 1.2 and (1.7)](https://arxiv.org/pdf/2108.10878v2#page=2).
Thus their main term is at least H N^(−o(1)).
Use exponent margin ε/2. Their relative
error tends uniformly to zero since the
denominator in their exponential is
O(√L+L^(2/3)(log L)^(1/3))=o(L).
This already proves the limiting ratio
and the eventual exact formula.

### Improve the interval length with smaller moduli

For (3) use the same [theorem and Remark
1.2](https://arxiv.org/pdf/2108.10878v2#page=2)
on moduli q≤L^A for fixed A. For these
moduli the exponent becomes 7/12. In
particular, uniformly in the allowed h
and each reduced residue v modulo q≥2,

    Σ_{N≤p<2N−h, p≡v mod q} log p
       = H/φ(q) [1+o(L^(−J))]                               (4)

for each fixed J>0. Indeed (1.6) there
permits replacing the multiplier by one,
and H/φ(q)≥x^(7/12+ε/2) for large N.
Their exponential error is smaller than
any fixed inverse power of L. The constants
need not be effective. For odd h use q=2.

For even h keep the condition p≡−h mod r.
Among primes in this progression we must
avoid the events p≡−h mod ℓ at primes ℓ≤z
not dividing h. The other small primes
are automatically avoided since p is prime
and p>z. In particular ℓ=2 is absent.
In any intersection with product d of
the indicated ℓ, the progression modulo rd
is reduced. Provided rd≤L^A, (4) shows
that its log-weighted count divided by
H/(r−1) equals

    ∏_{ℓ|d} 1/(ℓ−1)   times   1+o(L^(−J)).

We use only a short inclusion and exclusion
sum, so this estimate will suffice.

### Keep the total modulus small

Group the indicated ℓ by j≥0 with

    z^(1/2^(j+1)) < ℓ ≤ z^(1/2^j).

Use just the nonempty groups. In each the
sum of 1/(ℓ−1) is bounded by an absolute
constant C by the [reciprocal-prime estimate
in 380](../380-grids/PLAN.md#how-many-counts-survive-a-longer-screen).
Indeed the log of the upper endpoint is
twice that of the lower, and replacing
1/ℓ by 1/(ℓ−1) costs a convergent sum.

Take a fixed large positive integer b.
Let I_j indicate zero hits in group j.
Use U_j for inclusion and exclusion through
degree k_j=2(b+j) and L_j through one degree
less. With t hits the degree-k sum is
one if t=0, otherwise (−1)^k times the
binomial coefficient choosing k from t−1.
Thus U_j≥I_j≥L_j. Since U_j,I_j are
nonnegative, telescoping gives

    ∏ I_j ≥ ∏ U_j − Σ_j (U_j−L_j) ∏_{i≠j} U_i.             (5)

In the independent model with hit chances
1/(ℓ−1) each E I_j≥exp(−2C), since these
chances are at most 1/2. Also

    E(U_j−L_j) ≤ C^k_j / k_j!

by expanding the kth power of the sum of
hit chances. Take b large enough that
the sum over j≥0 of these bounds is less
than exp(−2C)/2. By independence across
groups the right side of (5) has mean
at least half of ∏ E U_j, hence at least
half of

    ∏ E I_j ≥ ∏_{3≤ℓ≤z prime} (1−1/(ℓ−1)) ≫ 1/log z.

For the last estimate the ratio of each
factor to 1−1/ℓ is 1−1/(ℓ−1)². These
ratios have a positive product by convergence
of the sum of squared reciprocals. Apply
the product estimate of 380.

Every intersection in the right side of
(5) uses

    d ≤ z^(Σ_j 2(b+j)/2^j) ≤ z^(4b+4).

Consequently rd≤L^A for some fixed A.
In each product expansion every resulting
d occurs at most once, since it determines
the subset, and the number of products is
at most one plus the number of groups.
Apply (4) with J>A+3. Even adding errors
in absolute value costs o(1/log z) on the
scale H/(r−1). This proves a positive
weighted count and completes (3). This
proof gives a sufficient exponent for the
site estimate. We make no optimality claim
for the remainder.

## Finite checks and challenges before scoring

Use standard Python only. No input tables
or numerical pilots. Check every field,
row count and ordering independently. Keep
misses including equality on strict forecasts.
A disagreement or failed required check
leaves the affected result unresolved.
The universal lower bound, equality case
and estimates on primes require proof review.

### Full and screened lists

In `sites.csv` use N=2^i+j for i=7,…,16
and j=−1,0,1 in that order. At each N
take g=1 then g=2. Save 60 rows giving

* N, g, cutoff (zero on the full list),
  prime and composite counts,
* number of distinct scaled gaps, largest
  scaled gap, first missing m,
* least multiple of m in D, or zero if
  absent, then the lower bound m+1 or m
  respectively,
* smallest q giving a working grid j/(gq),
  and the number of distinct occupied
  residues for each label on this grid,
  primes before composites.

Require nonempty lists, the same primes
under screening and fewer composites, and
at least m−1 distinct gaps. Verify

    m ≤ lower bound ≤ q ≤ ⌈N/g⌉.

Require m=q whenever 2m exceeds the largest
gap. Count occupied residues relative to
one allowed count, dividing differences
by g before reducing modulo q. Require
disjoint label sets there and total occupancy
at most q. The two occupancy numbers give
the dimensions of the two spans for this
grid since distinct residues are orthogonal
and equal residues give identical vectors.

Predict on every row with i≥11 that
2m>max D. At i=16 predict on every row
that the site lower bound exceeds 99% of
⌈N/g⌉. At N=128 predict on the screened
promise that the smallest working grid
uses fewer than 50 sites, and on the full
promise that it uses more than 110. Treat
any gap between proved lower and upper
bounds as an open minimum, keeping both
bounds in the results.

The driver crosses out multiples and forms
the gap set with integer bit sets, shifting
the composite bits and their reflection for
each prime. For q use the first candidate
with no multiple in D. The checker tests
classroom labels individually and forms an
integer convolution of one label with the
reflected other. Use a radix larger than N
so no coefficient can carry. Require the sum
of coefficients to equal the number of
cross-label pairs. Read D by absolute
distances from the center. The checker can
reject all grid sizes dividing any gap by
testing multiples, then check collisions
directly on the selected grid. Compute z
exactly by comparing powers of two to N¹⁰.
The checks involve at most 65,537 counts
per interval. Aim for seconds to a minute
per pass.

### Two small promises as controls

Use the examples above in order, first
11,12,15 and then 7,9,10. In `cases.csv`
give twelve rows by example, then equal
grids of sizes one through five and finally
the weighted three-site design at 0 and
±1/5. Give example number, site count, flag
0 for the equal grid or 1 for the weighted
design, the two signed real moments at
increasing gaps and a 0 or 1 for whether
both vanish. Express each moment as two
rational coefficients in the basis 1,x
where x=φ−1 as above.

The driver uses the recurrence for
ζ^k+ζ^(−k), starting at 2,x and replacing
each pair a,b by b,xb−a with x²=1−x.
The checker uses the values by residue
modulo five from the geometric sum and
clears the positive normalizing denominator
before comparing. For equal grids test
divisibility in the driver and collisions
of label residues in the checker. Require
the two least grid sizes three and four,
and that the weighted design works exactly
for the second promise. For both the true
minimum is three by the elementary arguments.
