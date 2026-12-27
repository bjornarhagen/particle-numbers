# 400 · What can one imperfect sorter learn?

[393](../393-gaps/) and [398](../398-sorter/)
ask what it costs to make a sorting error
impossible. Does allowing some probability
of error make the site cost much smaller?
What if the positions have no common grid?

## Instrument and predictions

Choose a uniform prime or a uniform screened
composite in [N,2N), giving the two lists
equal probability. The screen removes
multiples of primes through
z=⌊√(10 log₂ N)⌋. Write L=log N with
natural logs unless marked.

Use one pure wave of count n. Collect a
single normalized state with entries

    ψ_n(i) = √a_i e(n y_i),       e(t)=exp(2πit),

at up to s sites y_i in laps, with positive
weights a_i adding to one. Choose a fixed
orthogonal projection Π. Make **one** port
reading, returning prime with probability
ψ_n* Π ψ_n. Score the probability of the
right answer, averaged over both classes.
Allow the observer both lists, a private
independent seed, arbitrary precision,
free preparation and unrestricted computation.
We count sites. No further sample, exact
power measurement or feedback is available.
The upper bounds also allow a Hermitian
matrix E with 0≤E≤I in place of Π.

Write

    Y=max(z,log s),       ρ=∏_{z<p≤Y prime} (1−1/p).

We make two predictions, specifying the
recent external input (G) below.

* **Common grid.** Let log s=o(L). On
  each instrument suppose all positions
  are multiples of 1/b up to one common
  shift, with log b=o(L) uniformly.
  With (G), accuracy is at most
  1−ρ/2+o(1), attainable by a sequence
  of such grids. Without (G) we prove
  the same lower bound and an upper bound
  of 1−ρ/4+o(1).
* **Arbitrary sites.** If log s=o(√L),
  with (G) the best score tends to 50%.
  Without (G) our upper bound is 75%+o(1).
  For s bounded by any fixed power of L
  we get the 50% conclusion without (G).

All asymptotic upper bounds apply to
every sequence obeying the indicated
budgets. In particular with
s=⌊exp(L^α)⌋, 0<α<1, the [prime product
estimate of 380](../380-grids/PLAN.md#how-many-counts-survive-a-longer-screen)
gives the sharp common-grid score with
(G) as

    1/2 for α≤1/2,       1−1/(4α) for α>1/2.                (1)

This matches [390](../390-projections/)
with ⌊L^α⌋ signs. For unrestricted positions
we leave the upper bound open at and above
the square root scale. An equal grid always
gives the same lower bound there.

### What could depend on zeros

Use the following qualitative statement
for primitive nonprincipal real Dirichlet
characters of conductor f. Every real
zero 0<β<1 satisfies

    (1−β) log f ≥ c                                         (G)

for an absolute c>0. This is stated in
[Banks, Theorem 1.1 and its consequence
for all conductors](https://arxiv.org/pdf/2610.15483v1#page=2)
and [Kerr, Theorem 1](https://arxiv.org/pdf/2610.21099#page=1).
These October 2026 preprints build on the
same proof. We have not independently
verified their arguments. This input
concerns Dirichlet L-functions. The
Riemann hypothesis for the zeta function
alone would not supply it here.

### Comparing one state to many signs

Any **fixed** strategy using d signs as
in [396](../396-capacity/) at visibility
one has a realization with at most 2^d
sites. For settings x_j,t_j take equal
weights at the subset sums of the x_j,
counting repetitions. Indexed by the
binary subset indicators, the state is
the tensor product of the d vectors

    (1,e(n x_j))/√2.

At coordinate j use the orthonormal basis
(1,±e(t_j))/√2. The squared overlaps equal
the two sign probabilities. Project onto
the span of the product basis vectors
for which the strategy guesses prime.
By orthogonality the acceptance probability
equals the sum over exactly those sign
histories. Lower visibility can be simulated
by private independent sign flips.

If repeated positions are merged, replace
the corresponding weights by their sum
and split the resulting amplitude back in
the original proportions by an isometry.
Compressing the projection to this smaller
input space gives a test E. For any fixed
lists some projection does at least as
well, since in an eigenbasis of E the
score is affine in each eigenvalue in
[0,1], and we can take endpoints. Thus
the comparison of optimal scores still
holds. This construction uses all settings
chosen before the first answer.

## What can the large primes change?

Here is a bound that has **no size
restriction on the common denominator**.
It compares two artificial laws on a full
period b. Later we justify when those laws
represent the original lists.

Use phases e(r u_i) for u_i rational of
denominator dividing b. Allow any additional
fixed phase at each site. Compare

* U, uniform on residues r coprime to b,
* V, uniform on residues avoiding divisibility
  by primes p≤Y dividing b.

For any test E as above we claim the
absolute difference between the mean
acceptance probabilities is bounded by

    4 √[ (log s) Σ_{p|b, p>Y} 1/(p−1)² ].                  (2)

This is o(1) for our choice of Y. Indeed
380 bounds the number of primes through
t by O(t/log t). Adding over intervals
(2^j Y,2^(j+1)Y] bounds the sum of squares
by O(1/(Y log Y)). Also log s≤Y.

### Expose the last digit at each prime

For a state ψ use the matrix ψψ*, so
acceptance is the trace of E times this
matrix. Averaging a random diagonal phase
amounts to averaging its conjugations
of the matrix. These operations commute
with each other. Applied to both laws
they cannot increase the largest difference
over tests, since moving any such averaging
to the test gives another test. Suppressing
entries between different blocks of indices
also has this property. It is realized by
averaging independent signs on the blocks.

By the Chinese remainder theorem the residue
has independent components r_p modulo the
exact prime powers p^a dividing b. Write

    e(r u_i)=∏_{p|b} e(r_p h_{ip}/p^a)

with integers 0≤h_{ip}<p^a, by expanding
r using the standard residue representatives
that are one on one component and zero on
the others. The averages at p≤Y are common
to both laws. Move them to the test.

At p>Y write r_p=v+p w. In both laws w
is uniform modulo p^(a−1), independently
of v. Averaging over w suppresses entries
unless the two sites have equal h_{ip}
modulo p^(a−1). On such entries the
remaining phase difference uses only
the digit

    J_p(i)=⌊h_{ip}/p^(a−1)⌋.

Thus we can use these digits alone to
average over v, commuting all the common
suppression operations to the test. Under
V the digit v is uniform modulo p. This
suppresses entries between different
values of J_p. Write Δ_p for this operation.
Under U the digit v is uniform among
nonzero residues, giving the operation

    A_p = (p Δ_p − Id)/(p−1)

by removing the zero term of the average.

### Use only the site's available information

Pick a random site i with probabilities
a_i and consider the resulting digits
J_p. For a finite law t write its entropy
as H(t)=−Σ t_i log t_i with zero terms
omitted. Conditional entropy averages
this quantity over the conditioning values.

Start from V. In any order change one Δ_p
at a time to A_p. The difference operator
is (Δ_p−Id)/(p−1). Move earlier operations
to the test. The still unchanged operations
at **later** primes partition sites into
blocks with equal later digits, suppressing
all entries between distinct blocks.
Within one block of site mass w the
matrix is still ψψ* restricted to that
block, with vector norm √w.

If t is the conditional law of J_p in
the block, keep only the coordinates at
its most likely value. The discarded
vector has norm √[w(1−max t)]. For any
0≤E≤I, the change in the quadratic form
is bounded by the norm of this difference
times the sum of the two vector norms.
Thus the cost is at most 2w√(1−max t).
This holds also after Δ_p by moving it
to the test. Since the trimmed vector
gives no difference under Δ_p, the
change before division by p−1 is at most

    4w√(1−max t) ≤ 4w√H(t).

Indeed H(t)≥−log(max t)≥1−max t.
Sum over blocks using Cauchy–Schwarz
with weights w. The total at this prime
is bounded by

    4√H(J_p | later digits)/(p−1).

By the entropy chain rule the sum of the
conditional entropies over the primes is
the joint entropy of the digits. This
follows by factoring each joint probability
into conditional probabilities in reverse
order and taking the expected negative log.
There are at most s possible digit tuples,
so the joint entropy is at most log s by
concavity of log applied to reciprocal
probabilities. A final Cauchy–Schwarz
over primes proves (2).

This argument also works at any larger
common period and with site masses totaling
less than one, scaling the bound by that
total after normalization.

## Common-grid result

For actual probabilities write a for
acceptance on primes, c on screened
composites. Accuracy is (1+a−c)/2. We
may instead evaluate c on **all** screen
survivors at cost o(1), since primes have
vanishing proportion among them by 380.
This cost is paid once on the whole test.

For the upper bound enlarge b to include
every prime through Y, by taking the least
common multiple with their product. The
new log b remains o(L) by 380. A common
site shift has no effect. Over [N,2N)
the incomplete period costs o(1) in
probability under the screen, since b is
N^o(1) and the density is at least 1/z
by telescoping over all integers through
z. Conditioning further on avoiding all
primes through Y gives V, up to o(1),
with probability ρ+o(1) by independence
of the prime components on a full period.
For U and V write u,v for the respective
mean acceptance probabilities. Then

    c ≥ ρ v−o(1) = ρ u−o(1)                                 (3)

by (2). The [residue estimate in 362](../362-arcs/PLAN.md#two-versions-of-the-prime-estimate)
gives a≤2u+o(1), and a=u+o(1) under (G).
Indeed the prime mass on each reduced
residue is at most (2+o(1))/φ(b), or
(1+o(1))/φ(b) under (G), uniformly, by
[Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/2108.10878v2#page=1).
Here φ(b) is the number of residues coprime
to b and primes in the range have no
nonreduced residues. Substitute in (3)
and use a≤1 to obtain the upper bounds.

### Achieving the common-grid score

Take W=(log s)/C with a fixed constant
C>1 such that Σ_{p≤t}log p≤C t for
t≥2 by 380. Let q be the product of
primes z<p≤W, or one for an empty range.
Then q≤s and log q=o(L). Use equal
weights on positions j/q for 0≤j<q.
The q states for distinct residues are an
orthonormal basis by the geometric sum.
Route those with residue coprime to q to
the prime port. This uses all labels only
through a rule on the residues.

Every prime is accepted. The fraction of
screened composites accepted differs from
ρ by o(1). Indeed the periodic calculation
above now uses W instead of Y, with the
additional screen omitted if W≤z. The two
products differ by o(1) because the sum
of reciprocal primes between Y/C and Y
is O(1/log Y) by 380. This proves the
lower bound, including the trivial q=1
case. No assumption about zeros is used
for this construction.

## Positions without a common grid

Assume log s=o(√L). Then Y=z eventually.
Set

    d=max(log(2s),log L),       Q=exp(40d).

We compare a,c with tests using artificial
periods. We need great precision on
individual pair correlations, since their
errors can add over many sites. For any
bounded test and any law of n the mean
acceptance is a sum over ordered pairs
i,j using terms

    E_{ij} √(a_i a_j) times the mean of e(n(y_j−y_i)).

The absolute coefficients sum to at most
s, by |E_{ij}|≤1 and Cauchy–Schwarz.
Thus errors o(exp(−d)) per correlation
cost o(1). Larger errors below are paid
only on entire tests.

Use unnormalized prime weights (log n)/N
on the primes in [N,2N). Replacing the
prime law by these weights costs o(1)
on the entire test by the prime number
estimate of 362. For composites retain
the replacement by the uniform law on
all screen survivors. Fix the seed.

### Separate the sites

Call a difference ξ close if, modulo one,

    ξ = a/q + δ,      q≤Q,      |δ|≤Q/N,                    (4)

with a/q reduced. Include q=1. This
fraction is unique modulo one by spacing
at least Q⁻². Join sites with close
differences by edges in a graph. We can
discard total weight o(1) to leave groups
of small graph radius with no edge
between groups.

Indeed put R=⌊L/(10 log Q)⌋. In the
remaining graph pick a heaviest site and
write W_j for the total weight within j
edges of it. Since W_R/W₀≤s, for some
0≤j<R we have W_{j+1}≤s^(1/R) W_j.
Keep the ball through j as a group,
discard the next layer and repeat on
the remaining graph. The total discarded
weight is at most s^(1/R)−1=o(1) since
d²=o(L). Setting the discarded amplitudes
to zero, without renormalizing, changes
any acceptance probability by at most
twice the square root of that weight.

Inside each group, add (4) along a path
of at most R edges from its center to
each site. Relative to the center this
gives

    y_i = u_i + δ_i    modulo one,
    denominator(u_i) ≤ Q^R,      |δ_i|≤RQ/N.

On any edge in the group, u_j−u_i must
equal the fraction in (4) modulo one.
Otherwise the separation would be at
least Q^(−2R−1) while the drifts give at
most (2R+1)Q/N, impossible for large N.
Thus δ_j−δ_i also equals the specified
drift. We need no small common denominator
across all these paths.

### Handle a possible real zero

Consider primitive nonprincipal real
characters of conductor f≤Q with a real
zero satisfying

    1−β ≤ 1/[13 log(3Q²)].                                  (5)

There is at most one such character and
one such zero. Indeed two would induce
exceptions for the same modulus, the
least common multiple of their conductors,
at most Q². This contradicts the [uniqueness
statement before Thorner and Zaman,
Theorem 1.1](https://arxiv.org/pdf/2108.10878v2#page=1).
Missing Euler factors 1−χ(p)p^(−β) never
vanish at β>0. Distinct primitive characters
have distinct lifts to this common modulus.
To see this, decompose into prime powers.
In each component the least exponent through
which the character factors is intrinsic,
and these exponents determine the primitive
conductor and the original character.

If (5) occurs, denote the character by χ.
For each modulus q≤Q divisible by f, the
induced character has this same exceptional
zero in the region of their theorem. For
q not divisible by f no exceptional zero
can satisfy (5), by the same uniqueness
argument with primitive conductors.
For any other possible exception, throughout
N−1≤t≤2N−1 we have

    t^(β−1) ≤ exp(−log(N−1)/[13 log(3Q²)])
             = o(exp(−d))

since d²=o(L). We retain only the one
possible term from (5).

### Two artificial experiments in one group

In each group separately choose a common
period b of all u_i in it, including f as
a divisor if (5) occurs. There is no size
bound on b here. Suppress entries between
groups. Inside the group replace the
phases by

    e(r u_i+t δ_i)

with t uniform on [N−1,2N−1] and r
independent of t. For the screen law use
V with Y=z. For the prime law start with U,
then, if (5) occurs, multiply the probability
density by

    1−χ(r)t^(β−1).                                          (6)

This factor is nonnegative and at most
two. It preserves total mass since χ
averages to zero on the units. Where f
does not divide a divisor q of b, the
average of χ on every unit class modulo q
also vanishes. Indeed the character is
nontrivial on the kernel of reduction from
units modulo b to those modulo q. Otherwise
its primitive conductor would divide q by
the prime power description. Multiplication
by a kernel element with nontrivial value
forces each such sum to be zero.

Under (G) even for (5), t^(β−1) is bounded
by exp(−c log(N−1)/log Q)=o(1), uniformly.
The same follows without (G) for s≤L^C
with C fixed, by [Thorner and Zaman,
Remark 1.2 and (1.2)](https://arxiv.org/pdf/2108.10878v2#page=2)
since Q is then a fixed power of L at
most. Indeed take their exponent in (1.2)
small enough to give 1−β≫L^(−1/2).
We may drop (6) at cost o(1) on the
entire test in these two cases.

Once we show both artificial experiments
give the respective actual scores up to
o(1), the result follows. Without the tilt,
(2) applies for each t with fixed additional
phases, with error proportional to the group
mass. Add over groups to get a≤c+o(1) if
the tilt is negligible, and a≤2c+o(1)
always. Since a≤1 this gives the stated
50% and 75% upper bounds.

### Correlations on close differences

Take (4), including ξ=0 for the diagonal.
For primes split [N,2N) into ⌈Q²⌉ integer
blocks as evenly as possible. For a block
of length H ending at integer x we have
H∼N/Q². Apply [Thorner and Zaman,
Theorem 1.1](https://arxiv.org/pdf/2108.10878v2#page=1)
to each unit class v modulo q. For q=1
use q=2 with the single odd class. As in
397, the main multiplier is ≫q^(−1/2)
by [(1.2) and (1.7)](https://arxiv.org/pdf/2108.10878v2#page=2).
Their main term is N^(1−o(1)), so use
fixed exponent margin 1/20. Their relative
error is bounded by

    O(exp(−c₁ L/[d+L^(2/5)(log L)^(1/5)]))
       = o(exp(−d)),

since log q and log(x/H) are O(d) and
d²=o(L). Here c₁ is a positive constant.
Accordingly the block mass of this class
with our prime weights equals

    1/[N φ(q)] ∫_{x−H}^x [1−χ(v)t^(β−1)] dt
       + o(exp(−d)) H/[N φ(q)],

omitting the χ term unless (5) occurs
with f dividing q. The integral is exactly
the corresponding mass after (6) when
divided by N φ(q). This uses uniformity
of projected units and the cancellation
on unit classes just shown.

The rational phase is constant on each
such class. Replace both drift phases by
their value at x. This costs O(Q⁻¹) in
total by H|δ|=O(Q⁻¹). Summing the class
errors and block errors therefore gives
o(exp(−d)) on the correlation.

For screen survivors use the same blocking,
with the common period of q and the screen.
It is bounded by qP with P=∏_{p≤z}p,
log P=O(√L) by 380. Over each complete
period the residue law on q is exactly
the projection of V by the Chinese remainder
theorem. Each incomplete period costs at
most qP counts, and the screen density is
at least 1/z. Thus the total normalized
error from incomplete periods, including
the normalizer, is O(zQ³P/N)=o(exp(−d)).
The drift estimate is the same.

### Other differences under the actual laws

Suppose ξ fails (4). For primes take
D=⌈N/Q⌉ and approximate ξ by a reduced
fraction a/q with q≤D and distance at
most 1/(qD), by taking two of the first
D+1 multiples at distance ≤1/D. Thus
q>Q. Use [Vinogradov's estimate in Ruzsa
and Sanders, Theorem 6.1](https://arxiv.org/pdf/0710.0644#page=10)
at both endpoints as in [362](../362-arcs/PLAN.md#when-every-q-exceeds-k).
The shift by one in their von Mangoldt
weight costs only a constant phase. Powers
of primes of exponent at least two cost
O(L²/√N) after division by N by counting
all bases and exponents. The prime
correlation therefore has magnitude

    O(L⁴[Q^(−1/2)+N^(−1/5)]) = o(exp(−d)).

For the screen expand its indicator divided
by its density on one period P. The
coefficient at each reduced frequency
a/q with q dividing P has magnitude
1/φ(q), since each local factor has mean
one and coefficient −1/(p−1) at every
nontrivial pth frequency by geometric
summation. These products give distinct
frequencies by the Chinese remainder
theorem. Keep a nearest frequency to −ξ.
The other P−1 are at distance ≥1/(2P)
from −ξ, costing O(P²/N) altogether
by the geometric sum. For the nearest
frequency, q≤Q gives distance >Q/N and
cost O(1/Q). For q>Q use

    φ(q) ≫ q^(3/4),

since p−1≥p^(3/4) for sufficiently large
primes, the finitely many smaller primes
cost a constant factor, and higher powers
contribute full powers of p beyond the
first. The correlation is o(exp(−d)),
also after dividing by the actual mean
normalized screen weight, which tends
to one.

### Other differences in the artificial experiments

Between groups the matrix entries are
zero by construction. Inside a group let
a/q be the reduced difference of the
rational coordinates and δ the difference
of their drifts. At a nonedge either
|δ|>Q/N or q>Q.

If |δ|>Q/N the uniform t integral of
e(tδ) is O(1/Q) by direct integration.
The term with t^(β−1) has the same bound
by integration by parts since the weight
is positive, decreasing and bounded by
one. The residue factors are bounded by
one in each term.

For q>Q under V the reduced additive
frequency has mean zero if any prime
factor lies above z or occurs to exponent
at least two. This follows from a full
sum in the unrestricted component or the
higher digits. Otherwise the mean has
magnitude 1/φ(q). Under U, with or
without a character in the residue
average, use

    B(j)=Σ_{r mod q, (r,q)=1} χ(r)e(jr/q),

using χ=1 in the ordinary term. The
tilted term vanishes unless f divides q,
as proved above. Orthogonality gives
Σ_{j mod q}|B(j)|²=qφ(q). Every j
coprime to q gives the same magnitude by
permuting units. Thus

    |B(a)|/φ(q) ≤ √q/φ(q) ≪ Q^(−1/4).

All these bounds are o(exp(−d)), including
when the group's full period is huge.
This completes the correlation comparison
and the arbitrary-site proof.

## Finite challenges before scoring

Use the screened lists of 393 with
N=127,128,129,256,512,1024,2048,4096,8192
in that order. Both lists are known when
choosing the settings and routing. The
perfect regular grid sizes are known.
No input tables or pilots. Use standard
Python. Compare all fields, headers,
orders and row counts independently. Keep
misses including equality on strict tests.
Failed controls, undecided rounding or a
disagreement leave affected results open.
The general proofs require separate review.

### How much does accepting an error save?

Use equal weights at y_j=j/(2q) for
0≤j<q. Since all counts are odd the
states for distinct residues of (n−1)/2
modulo q are orthogonal by geometric
summation. Counts giving the same residue
have identical states. Thus the best rule
is to send each such mode to the port of
greater conditional probability, breaking
ties toward prime, including empty modes.
With P primes and C composites in total
and p,c in the mode, use prime when

    C p ≥ P c.

This is optimal even over arbitrary weights
on those sites, since changing weights
cannot distinguish identical states.

In `grids.csv` give seven rows per N.
First use q=2, then q=22. Then for each
target 75%,90%,95%,99%,100% take the
least q meeting or exceeding that target,
searching every positive q up to the first
perfect grid. Scores need not increase
with q. Record 63 rows with N,P,C, target
in whole percent (zero for either fixed
control), q, the numbers of missed primes
and missed composites, and exact balanced
accuracy as a reduced fraction.

The driver crosses out multiples to label
the counts, then counts each residue class
and adds the two errors. The checker tests
each classroom label individually, groups
actual n by residue modulo 2q and computes
the score by summing maximum scaled masses
before auditing errors and ties directly.
Compute z by comparing powers of two to
N¹⁰. Require both lists nonempty, correct
scores between 1/2 and 1, nondecreasing
site counts with target and perfect grid
sizes matching the results of 393 in order,

    22,22,38,76,226,484,983,2026,4070.

Predict the following.

* At N=129 the 22-site rule misses only
  prime 257, giving 47/48. Predict the
  99% target there still requires 38.
* At each N≥256 predict 75% can be
  reached with fewer than N/8 sites and
  95% with fewer than N/3 sites.
* At N=8192 predict 99% still needs
  more than N/4 sites but fewer than
  90% of the perfect grid's sites.

### Where to put just two sites

With sites at zero and x use

    Δ(x) = mean_prime e(nx) − mean_composite e(nx).

For first weight a the difference of the
two mean matrices has zero diagonal and
off-diagonal entries √[a(1−a)] Δ(x) and
its conjugate. The eigenvalues are
±√[a(1−a)] |Δ(x)|. The largest difference
in port probabilities equals the positive
eigenvalue, by projecting onto that
direction. In this eigenbasis no test can
do better since each diagonal entry lies
in [0,1]. Thus equal weights are optimal
and the score is

    1/2 + |Δ(x)|/4.

On the 128-mark circle take x=j/128
with j=1,…,32. This covers all distinct
possibilities up to symmetries. Negation
conjugates Δ and adding 1/2 negates it
since all counts are odd. Any omitted
case equivalent to zero gives 1/2.

In `pairs.csv` use 288 rows by N then
j. Give N,j, the score times 10⁸ rounded
down to an integer, then a flag for a
winning setting and another for the first
winner at that N (0 or 1). Include all
exact ties. Require scores in [1/2,1],
at least one winner at each N, and exact
agreement at j=32 with the regular q=2
control. For every N predict the best
pair strictly beats the regular two sites
and stays below 75%. For N≥1024 also
predict its score stays below 60%.

Write Z=(P C)² |Δ(x)|². For exact ties
use integer polynomials in the 128th root
ζ=e(1/128), reducing powers by ζ⁶⁴=−1.
Indeed assign weight C to each prime and
−P to each composite. Multiply the sum
of weighted powers ζ^(jn) by its conjugate.
Identical reduced coefficient lists prove
equality. At j=32 the result must be
constant. Use exact squares for rational
comparisons when Z reduces to a constant.
Use disjoint rational enclosures to prove
strict comparisons otherwise, also checking
the adjacent integers for every score
floor. Resolve ordering before rounding.

* The driver forms weighted counts by n
  modulo 128, then counts ordered differences
  of those residues once with their product
  weights. Multiply the differences by j
  in the exponents. Evaluate the real part
  of the reduced polynomial by enclosing
  cos(πm/64). Use reflection, periodicity
  and the positive square root of
  (1+cos(2θ))/2 on 0≤θ≤π/2, starting
  with exact values at 0 and π/2. Integer
  square roots give outward rounding on
  a grid of width 2⁻²⁵⁶. Double the
  number of fractional bits if necessary.
* The checker groups by jn modulo 128 at
  each setting, reducing the complex sum
  and its conjugate separately before
  multiplying. Independently enclose its
  real and imaginary parts and add the
  squared intervals. Use bisection for
  u=cos(π/64), the unique zero of the
  polynomial T₃₂ on [1−1/512,1] with
  T_m(cos θ)=cos(mθ). Indeed
  cos(π/64)≥1−π²/(2·64²)>1−1/512,
  while the next root cos(3π/64) is at
  most 1−2(3/64)² by the straight lower
  bound on sine from 0 to π/2. Evaluate
  T₃₂ by five exact doublings
  T_{2m}=2T_m²−1. From the enclosure
  of u use T₀=1,T₁=u and
  T_{m+1}=2uT_m−T_{m−1} with outward
  rounding. Use sin(πm/64)=cos(π(32−m)/64).
  Start with 256 fractional bits and
  refine if necessary. Check the constant
  value falls in the enclosure whenever
  the polynomial gives one.

Use at most 2,048 fractional bits, retaining
any unresolved comparisons if necessary.
At the largest N even scanning every q
through N/2 takes fewer than 17 million
class updates for the lists and fewer than
9 million doubled-grid modes. The 32 pair
tests per N use at most 128 residues for
each weighted sum. Aim for seconds to a
minute per program on one CPU.
