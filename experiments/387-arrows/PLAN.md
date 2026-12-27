# 387 · Can a few binary answers replace a precise angle?

[385](../385-counts/) gives the camera one
bit per photon in its most flexible setting.
Each photon samples a hidden site on a whole
grid. Here the observer chooses **one known
position** at a time. Can the next position
and reference direction make use of all
previous answers?

## Observation and predictions

Use the [two lists of 380](../380-grids/PLAN.md#device-and-prediction).
Toss a fair coin between the primes and the
screened composites in [N,2N). The screen
removes multiples of primes through
z=⌊√(10 log₂ N)⌋. Draw n uniformly on the
chosen list and keep it for the whole test.
Put L=log N with natural logs unless marked.

Each look chooses a position x in laps and
a reference phase t in turns. Report one
sign with

    Pr(±1)=[1±v cos(2π(nx−t))]/2.

Use fresh randomness and fixed visibility
0<v≤1. Allow measurable choices from N,
both lists, an independent seed and every
earlier answer. No blur, timing choices or
other data. We count signs and allow arbitrary
precision, preparation and computation.
Score the mean of the two probabilities
of correct classification.

Allow at most d=⌊L^α⌋ looks for fixed
0<α<1. Write

    F(α)=1/2 for α≤1/2,     F(α)=1−1/(4α) otherwise.

We make two predictions, separating one
recent number theory input below.

* With unrestricted positions, for **α<1/2**
  the best score tends to 1/2 under (G).
  For **α>1/2** we can attain at least F(α)
  in the limit, with no feedback and no (G).
  Thus the two sides of 1/2 differ. We leave
  the endpoint and the exact upper bound
  above it open for arbitrary positions.
* Suppose on each path all positions are
  multiples of 1/b for some common positive
  integer b, which may differ between paths.
  Require log b=o(L) uniformly. Then under
  (G) the sharp limiting score is F(α),
  including α=1/2. More precisely this is
  an upper bound on the limit superior for
  any such sequence of procedures, attained
  by a sequence using one common grid.

The large-grid description concerns the
positions available. The device reads one
site at a time, returning one bit from each.
It never reports an exact angle or a sum of
projections across a grid.

### External input

Use (G) as stated in [362](../362-arcs/PLAN.md#two-versions-of-the-prime-estimate).
For primitive nonprincipal real Dirichlet
characters of conductor f, every real zero
0<β<1 satisfies (1−β) log f≥c for an
absolute c>0. The October 2026 preprints
of [Banks, Theorem 1.1](https://arxiv.org/pdf/2610.15483v1#page=2)
and [Kerr, Theorem 1](https://arxiv.org/pdf/2610.21099#page=1)
state this gap. Both develop the same original
argument. We have not independently checked
those proofs. We give bounds using only older
inputs and locate what size of exception
could affect the prediction.

## Read a mark with many binary answers

For any b choose each x independently and
uniformly among j/b with j=0,…,b−1. Choose
t independently and uniformly from 0,1/4.
Given the settings and signs, take a residue
modulo b with greatest likelihood, breaking
ties toward the smallest nonnegative one.

For two different residues let p,q be the
probabilities of a plus sign. At fixed x the
mean of (p−q)² over t equals
v²[1−cos(2πkx)]/4, where k is the residue
difference. Averaging also over x gives v²/4
by the geometric sum. The two sign laws P,Q
have affinity

    A=Σ_s √(P(s)Q(s)) ≤ √(1−(p−q)²) ≤ 1−(p−q)²/2.

Indeed write twice the total variation as
the sum of |√P−√Q|(√P+√Q) and apply Cauchy's
inequality. Given all settings, the chance
that a particular false candidate matches
or beats the true likelihood is at most the
product of the d affinities. On that event
the true mass is at most the geometric mean
of the two masses. Sum over signs and use
independence. Thus for every n the total
error, averaging also over settings, is at
most

    (b−1) exp(−v²d/8).

For 1/2<a<α take the product b of the primes
z<p≤L^a. By the [estimates in 380](../380-grids/PLAN.md#how-many-counts-survive-a-longer-screen)
we have log b=O(L^a)=o(d). Call a reduced
residue prime, meaning a residue coprime to
b. All primes pass and the fraction of
screened composites passing is 1/(2a)+o(1).
The reading error tends to zero. Take a up
to α to get the prediction. A single sequence
can approach this bound by using successively
larger fixed a once the errors are small.
For α≤1/2 guessing suffices for the lower
bound.

The settings take O(d log(2b)) bits to
specify given b. A direct likelihood table
uses bd factors. This argument allows exact
comparisons of likelihoods and charges only
for the d signs.

## What a path through the decisions measures

Fix the seed. Pad short paths to length d
by ignoring later answers at x=0. For any
one sequence of signs s the settings x,t
along its path are fixed vectors. Write
e(u)=exp(2πiu). The probability of this
leaf given n is

    Z(n)=∏ᵢ ((1+sᵢv cos(2π(nxᵢ−tᵢ)))/2)
        = |Σ_{a∈{0,1}^d} c_a e(n a·x)|²,
    Σ_a |c_a| ≤ 1.

Indeed use a factor u+sᵢw e(nxᵢ−tᵢ) inside
the absolute value with

    u=(√(1+v)+√(1−v))/(2√2),
    w=(√(1+v)−√(1−v))/(2√2).

Then u²+w²=1/2, 2uw=v/2 and u+w≤1. In the
expanded square each term has frequency h·x
with h=a−a′ in {−1,0,1}^d. The sum of the
absolute coefficients is at most one.

Use the probability law Π on primes with
weights log p, and S uniform over all screen
survivors including primes. By [362](../362-arcs/PLAN.md#compare-the-two-lists)
the changes in total variation from the two
original lists are o(1). Pay for this once
on the final decision. On one leaf we can
afford additive errors o(2^(−d)), uniformly
in every choice of settings. There are only
2^d sign sequences.

## Reduce to periodic squares

For the common-grid prediction use the given
b, take V=ℚ^d, put R(h)=h·x and use the
whole interval [N,2N) as one block. There
is no approximation in that case. The next
steps are needed only for unrestricted
positions with α<1/2.

### Discard small means while keeping positivity

Put K=⌈exp(100(d+log L))⌉. Call h major
if h·x lies within 2K/N of a rational with
denominator at most K. Take V to be the
rational span of the major rows. Outside V
both laws give e(n h·x) a mean o(2^(−d)).
Here are the estimates from [362](../362-arcs/PLAN.md#when-every-q-exceeds-k)
with this cutoff.

* Take a reduced approximation a/q with
  q≤D=⌊N/K⌋ and error at most 1/(qD), by
  the pigeonhole principle. Then q>K.
  [Vinogradov's bound in Ruzsa and Sanders, Theorem 6.1](https://arxiv.org/pdf/0710.0644#page=10)
  at both ends gives a mean of magnitude
  O(L⁴(K^(−1/2)+N^(−1/5))) for von Mangoldt
  weights. Removing powers of primes of
  degree at least two costs O(L²/√N).
* For S expand the normalized screen with
  period M=∏_{p≤z}p≤z!=N^o(1). At each
  reduced frequency r/m with m dividing M
  the coefficient has magnitude 1/φ(m).
  This follows by multiplying the local
  geometric sums. Keep a frequency nearest
  to −h·x modulo one. The others contribute
  O(M²/N) in total by geometric summation.
  If m≥√K, its coefficient is at most
  √2 K^(−1/4) since p−1≥√p at p≥3.
  Otherwise the nearest distance is greater
  than 2K/N by the major test, costing
  O(1/K). The screen normalized by its
  periodic mean has sum asymptotic to N.

Discard every term outside V. This costs
o(2^(−d)) in each mean by the coefficient
bound. The remaining sum is nonnegative.
It is a sum of squares, one per equivalence
class of a under a−a′∈V.

### Freeze the slow changes

Select r independent major rows spanning V.
For each use one of its rational approximations
with denominator qᵢ≤K. Extend the assigned
values by linearity to R on V. Let Δ be the
determinant of a nonsingular r-column minor
of the rows. Cramer's rule gives, for every
retained h,

    b=|Δ|∏ᵢ qᵢ,        b R(h) an integer,
    |h·x−R(h)| ≤ 2d d! K/N.

Indeed both the determinant and the Cramer
numerators are bounded in magnitude by d!.
Use b=1 at rank zero. Thus

    log b=O(d²+d log L+d log(2d))=o(L).

This last step uses α<1/2. The argument
does not give the same cutoff for larger d.

Split [N,2N) into J=⌈(d+1)d! K²⌉ integer
blocks differing in length by at most one.
Each has length H=N^(1−o(1)). In each square
cancel the common phase of a representative
a₀. For h=a−a₀ replace e(n h·x) in that
amplitude by

    e(n R(h)) e(n₀(h·x−R(h))),

with n₀ the first count of the block. This
costs O(1/K) uniformly in n by the drift
bound. Since the original amplitude
coefficients have total absolute value at
most one across all classes, the sum of
squares changes by O(1/K)=o(2^(−d)).

We now have for each block I a nonnegative
function Z_I on residues modulo b. It is a
sum of squares with total absolute expanded
coefficients at most one. In every square,
all frequency differences are R(h) for
ternary h in V. These properties hold also
in the direct common-grid case.

## Compare the two laws on a block

Write U for uniform reduced residues modulo
b. Use prime-power coordinates p^e∥b by
the Chinese remainder theorem. Under U every
coordinate is independently uniform on units,
the residues coprime to its prime. Write W
for the law keeping these restrictions only
at p≤z, using all residues uniformly on the
other coordinates, still independently.

For S, on each residue the mass in I is

    (H/N) W(residue) (1+o(1)).

Indeed in one common period of b and the
screen every allowed residue occurs with
the same fraction of survivors. Every
allowed residue occurs at least once, so
even for each residue separately the error
from incomplete periods is relatively
O(b z!/H)=o(1).

For Π use [Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/2108.10878v2#page=1)
as in [362](../362-arcs/PLAN.md#two-versions-of-the-prime-estimate).
Here log b and log(N/H) are o(L). The
multiplier in their main term is at least
a constant times b^(−1/2) by Remark 1.2,
so the main term has size N^(1−o(1)).
As in 362 use exponent margin 1/20. The
relative error tends uniformly to zero.
After normalization, on each residue r
the mass in I is

    (H/N) U(r) [1−χ(r)λ+o(1)].

Here λ=N^(β−1) if there is an exceptional
real character χ modulo b with real zero
β≥1−1/(13 log(3b)), and χλ=0 otherwise.
The replacement of t^(β−1) by λ in the
interval average costs O(1/L), as in 362.
All primes in the list are units for large
N. Use modulus two for the trivial b=1 case.
With (G), λ=o(1) uniformly since the primitive
conductor f divides b. Removing Euler factors
does not change zeros in this real interval.

Both pointwise estimates can now be used
against the nonnegative functions Z_I. The
task is to compare their means under U and W.

## How many large primes matter to a square?

Fix δ>0 with α+3δ<1 and put

    P=max(z,L^(α+3δ)),        ρ=min(1,1/[2(α+3δ)]).

Under W require units also at all primes
through P dividing b. This costs a factor at
least ∏_{z<p≤P}(1−1/p)=ρ+o(1) in probability
by [380](../380-grids/PLAN.md#how-many-counts-survive-a-longer-screen).
We can use this event for a lower bound on
the W mean because the squares are nonnegative.
We will require units on a few more coordinates,
then show that requiring them everywhere else
can increase the mean only by a vanishing
relative amount.

For every h in V∩{−1,0,1}^d use the frequency

    m_h=b R(h) modulo b.

Its character on the residues splits into
local characters. At p^e its local frequency
is m_h times a fixed unit modulo p^e, by
the Chinese remainder theorem. The support
on any set of coordinates consists of those
where the local frequency is nonzero.
The map h↦m_h is additive on integer sums
of the retained rows by linearity of R.

### A few extra restrictions

Start with the coordinates p>P. If there
is any nonempty group of k coordinates such
that at least L^(δk) distinct projected
frequencies are supported inside that group,
delete the whole group and repeat. Here
project onto **all** currently remaining
coordinates, require zero outside the group
there, and count zero among the choices.
Previously deleted coordinates can take
any values.

Suppose r groups with a total of m primes
are removed. In each group choose one row
witnessing each distinct projection at its
deletion. Sums formed by taking one witness
from each group are all distinct integer
vectors. Indeed on the last group with
different choices, earlier witnesses vanish
and later witnesses cancel. The frequency
sum differs, so the vector sum differs.
Consequently

    L^(δm) ≤ (2r+1)^d.

Since r≤log₂ b≤L eventually, m=O_δ(d).
Requiring units on the deleted coordinates
costs a further probability factor at least
1−m/P=1−o(1).

### Few differences with small support

On the remaining coordinates, consider all
rows whose projected frequency has support
size at most k. Select rows until their
supports cover the union, each time adding
a previously uncovered prime. For r selected
rows the 2^r subset sums are distinct by the
same last-difference argument. Thus

    2^r ≤ (2r+1)^d,      r=O(d log(2d)).

The second bound follows since r/log(2r+1)
increases and exceeds d/log 2 at a large
constant times d log(2d). The union therefore
has at most Ckd log(2d) primes. For k≥1 the
number of possible supports of size k is at
most

    binomial(⌊Ckd log(2d)⌋,k) ≤ (C′d log(2d))^k.

At termination each such support has fewer
than L^(δk) distinct projected frequencies.

### Bound the effect of the remaining unit conditions

Fix the coordinates on which we already
require units. In each square combine terms
with the same remaining frequency. Averaging
over **all** remaining residues now gives
the sum of squared magnitudes of the combined
coefficients by orthogonality.

On **units** the matrix of inner products of
the remaining characters still has diagonal
one. For a difference in one coordinate p^e
the local factor is

* one if the difference is zero,
* −1/(p−1) if it is nonzero but divisible
  by p^(e−1),
* zero otherwise.

This follows by subtracting the geometric
sum over multiples of p from that over all
residues, then dividing by the unit count.
The full entry is the product of these
factors. In any row different columns give
different projected differences, all from
the frequencies m_h. Hence the sum of
absolute off-diagonal entries in each row
is bounded by

    Σ_{k≥1} (C′d log(2d) L^δ/(P−1))^k = o(1).

Apply 2|uv|≤|u|²+|v|² to each cross term.
The mean on units is at most 1+o(1) times
the mean on all remaining residues. This
bound holds also if the combined coefficients
all vanish. Sum the squares, average over
the already restricted coordinates and use
the two probability costs. We obtain

    E_W Z_I ≥ (ρ−o(1)) E_U Z_I.

All estimates are uniform across blocks
and leaves. Under (G), summing the block
estimates gives for each leaf

    S(leaf) ≥ (ρ−o(1)) Π(leaf) − o(2^(−d)).

The additive error covers the discarded
terms and the drift. We never sum a separate
absolute error o(1) over the leaves.
Summing the lesser probability at every
leaf gives an overlap at least ρ−o(1). With
equal priors the score is therefore at most
1−ρ/2+o(1), also after restoring the original
lists and averaging over the seed. Let δ
decrease to zero for the predicted bounds.

## What follows using only older estimates?

With λ≤1 the prime upper bound costs at most
a factor of two. Thus in either upper-bound
regime we get at least half the previous
overlap, giving the weaker score bound

    1−min(1,1/(2α))/4 + o(1).

In fact a loss in the limiting bound can
only come from a restricted range of
conductors. We give the details because the
possible modulus b for arbitrary positions
can be much larger than exp(d).

### A large conductor is invisible to the signs

For a real character χ induced from a
primitive nonprincipal character χ₀ of
conductor f, every additive character has

    |E_U χ(r) e(jr/b)| ≤ √f/φ(f).

First take b=f. The unnormalized sum vanishes
at nonunit j. Indeed the additive character
then factors through a proper divisor of f.
Some unit fixing that projection must have
χ₀ different from one, since otherwise χ₀
would be induced from the smaller modulus.
The reduction map on units is onto by the
Chinese remainder theorem. Multiplication
by this unit forces the sum to vanish.
At all unit j the sums have the same
magnitude by substitution. Summing their
squared magnitudes over all j gives f φ(f)
by orthogonality. This proves the claim.

For general b separate the prime powers over
primes dividing f from the rest. The rest
contribute at most one in absolute value.
On the first part the units project uniformly
to units modulo f. Every lift of a given
unit is a unit. Averaging over its lifts
annihilates the additive character unless
it factors through f. This reduces to the
previous bound.

Since the total absolute expanded coefficient
in Z_I is at most one, the exceptional term
in its U mean is bounded by

    λ √f/φ(f) = O(log f/√f)

using the product estimate of 380. For
f≥exp(4d), even summing over 2^d leaves
costs o(1) when d→∞. Block lengths enter
as H/N and sum to one. For a general d
including bounded d take the cutoff
exp(4 max(d,log L)).

For f≤L^C with any fixed C>0, use the
classical bound in [Thorner and Zaman, Remark 1.2](https://arxiv.org/pdf/2108.10878v2#page=2)
at exponent 1/(2C). It gives (1−β)L at
least a positive constant times √L.
Thus λ=o(1), handled as a relative error
against E_U Z_I, including on very unlikely
leaves. These estimates give a limiting
score of **1/2 without (G)** for d=O(log L)
at unrestricted positions. Use the same
proof with any fixed 0<α<1/2 bounding d
by L^α, and α+3δ<1/2.

For the stated powers d, an excess over
F(α) bounded away from zero along any
subsequence in the upper-bound regimes
would require a further subsequence of
primitive real characters with

    log f ≤ 4d,     (1−β)L bounded.

Otherwise all the smaller-conductor λ
would tend uniformly to zero.

### Could a hypothetical bias be read?

For α<1/2 suppose, along some sequence,
there were primitive real nonprincipal
characters with real zeros satisfying

    log f ≤ v²d/16,     (1−β)L bounded.

This would place the zero in the exceptional
range at b=f. Read the residue with the
random settings above. The error tends to
zero. All but o(1) of S are on units, since
at primes p>z dividing f the combined loss
is O(log f/z)+o(1). Half the units have
χ=−1 by multiplication by a unit with that
sign. Calling these marks prime therefore
gives a score 1/2+λ/4+o(1), since their
prime probability is (1+λ)/2+o(1).
This is a conditional observation about
what the camera could detect. It supplies
no evidence for such zeros.

## Finite checks and challenges before scoring

No input tables or pilots. Use standard
Python integers and reduced fractions.
Require both programs to agree on all fields,
order and row counts. Retain misses including
equality on strict forecasts. Report unresolved
comparisons separately. The finite checks
need no assumptions on zeros. They illustrate
parts of the proof, leaving its uniform
estimates to mathematical review.

### Which frequencies contribute?

Take b=11²·13·17·19·23, with all five
coordinates initially remaining, in order.
Take V=ℚ^d. Use these five position menus
in order with i=0,…,d−1 for d=1,…,8. In
the cyclic menus repeat the sequence of
denominators Q=(11²,13,17,19,23).

1. xᵢ=1/11².
2. xᵢ=2^i/11².
3. xᵢ=1/Qᵢ.
4. xᵢ=1/(Qᵢ Q_{i+1}).
5. xᵢ=2^i/b.

Use the deletion rule with threshold 4^k.
At each step prefer the smallest k and then
the smallest group mask with bit zero for
11, bit one for 13 and so on. Use the full
set of ternary differences before combining
any coefficients. Combine identical remaining
frequencies among the binary words for the
unit inner product matrix.

In `support.csv` save 40 rows by menu then d.
Give menu number, d, initial distinct difference
count, number of deletion steps, mask of all
deleted primes, remaining distinct difference
count, remaining distinct binary frequency
count, number of ordered zero off-diagonal
entries, maximum absolute off-diagonal row
sum and a bound obtained by summing the
absolute unit means over **all distinct
nonzero remaining differences**. Here the
row sum adds the absolute entries individually.

Require the maximum at most this bound,
valid masks and step counts, and

    1 ≤ binary count ≤ remaining difference count ≤ initial difference count.

Difference counts include zero. Require at
least one zero entry on menu 1 at d=1,
from the higher prime power. Require no
deletion there and deletion of exactly the
11 coordinate at d=2 on menu 2. Predict at
least one deletion on menu 4 by d=8, none
on menu 5 up to d=8 and all maximum row
sums below one.

The driver builds differences from the 3^d
rows and uses the local factors above. The
checker takes differences of pairs of binary
words. For the remaining modulus B evaluate
each character mean by inclusion and exclusion.
For every squarefree divisor j of B include
the multiples of j with sign (−1) to the
number of its prime factors. The character
sum there is B/j if the frequency index is
divisible by B/j and zero otherwise. Divide
the signed total by the unit count. One can
use the positions scaled by b throughout
and reduce the indices modulo B, since the
dropped coordinates only change local
frequency conventions by units.

### Feedback on small lists

At N=128,256,1024,8192 take the first three
primes p above z. Allow x=1/p or 2/p at
each, with t=0 or 1/4 and v=1. Use d=1,2,3
signs. Compare the best repeated setting,
best predetermined schedule and best fully
adaptive rule. Repetitions are allowed in
all three. Both lists are known and used
in optimization. Give also the upper bound
from observing the entire residue modulo the
product of the three primes at no extra cost.
Every sign probability depends only on this
residue, including at adaptively chosen
settings.

To avoid relying on floating-point ties,
round each **plus probability** down to a
multiple of 2^(−60). Use its complement for
the minus probability. Prove each rounding
by enclosing the trigonometric function.
At zero nx modulo one use exactly 1 for t=0
and 1/2 for t=1/4. Else the probability is
irrational. Indeed twice the cosine is the
sum of a root of unity and its inverse.
If rational it must be an integer, as this
sum satisfies the monic polynomial obtained
from the recurrence T₀=2, T₁=X,
T_{k+1}=X T_k−T_{k−1} at the order k by
setting T_k=2. The possible integers −2,…,2
occur only at phases with denominators
1,2,3,4,6. The phase here retains the prime
denominator p>3.

For every fixed strategy the change in score
is at most d·2^(−60). Use a common uniform
draw at each step while the histories agree.
The chance of a first disagreement is at
most 2^(−60) per step. This also bounds the
change of each optimized score by d·2^(−60),
since it holds uniformly for all strategies.

At a leaf let P,C be the probabilities of
its history, averaged over the prime and
composite lists respectively. Average the
**products** of action probabilities for
each n, as n stays fixed across looks.
The best score is the sum of max(P,C)/2
over the leaves. Ties may be resolved in
either direction. Only scores are needed.
For adaptive choices, maximize the sum of
the two child values separately at every
node. Permutations of the same history of
settings paired with answers can share
values because the products coincide.

The driver crosses out multiples and uses
the equivalent score 1/2+Σ|P−C|/4. Use
cosines on the reduced angle and sorted
fixed schedules. The checker tests labels
individually, uses sines after a quarter
turn and computes one minus the sum of
min(P,C)/2. Use ordered fixed schedules.
Both may use the identity

    π=16 arctan(1/5)−4 arctan(1/239)

from the tangent addition formula, with
alternating series bounds. Use rational
enclosures, for example Taylor series on
the first quadrant with the next-term
remainder after the terms are decreasing.
Refine as necessary. Check that signs and
probabilities remain in range.

Save 12 rows in `scores.csv` by N then d.
Give N,z, prime and composite list sizes,
d, the exact optimized scores with rounded
probabilities in the stated order, the error
bound d·2^(−60) and the exact whole-residue
score. Require positive list sizes and

    1/2 ≤ repeated ≤ fixed ≤ adaptive ≤ whole residue ≤ 1.

Require equality of the first three scores
at d=1 and nondecreasing scores with d for
each rule. These controls apply to rounded
and true probabilities by the available
decisions, including ignoring later signs.
For the following strict predictions compare
the **true** scores using the proved error
bounds. Leave comparisons unresolved if
the enclosures overlap.

* At each N predict a gain of more than
  one percentage point from one sign to
  three adaptive signs, with the last score
  still below the whole-residue score.
* At three signs predict a gain of more
  than 0.1 percentage point for fixed
  schedules over repetition on at least
  one list, and separately for feedback
  over fixed schedules on at least one list.
* At N=128 predict three adaptive signs
  score above 60%. At N=8192 predict below
  60%.

There are 12 actions, 24 signed actions
and at most 2,600 unordered histories of
length three. Reusing these products keeps
the number of terminal count contributions
below 30 million in each pass even before
the screen, by summing lengths one through
three over the four ranges. Aim for seconds
to tens of seconds per pass on one CPU.
