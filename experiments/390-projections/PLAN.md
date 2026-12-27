# 390 · How many signs at arbitrary positions?

[387](../387-arrows/) leaves a gap. Above a
square root of the log of the list scale,
the observer can learn a useful mark with
binary answers. Can choosing any real
position after each answer do still better?
The earlier upper bound needs a common grid
that can grow too large in this regime.

We predict the **same score for arbitrary
positions**. We give an argument using
older prime estimates with a possible bias,
and isolate a recent external input for
the sharp score. Our numerical checks test
the comparison of observation laws on
small, exactly periodic examples.

## Instrument and predictions

Use integers n in [N,2N), natural logarithms
unless marked, and

    L=log N,    l=log L,    z=⌊√(10 log₂ N)⌋.

Toss a fair coin between primes and screened
composites. The screen removes multiples of
every prime through z. Draw n uniformly in
the chosen list and keep it fixed. At
each look choose a position x in laps and
reference t in turns. Report a sign s with

    Pr(s | n,x,t)=(1+s v cos(2π(nx−t)))/2,     s=±1.

Use fixed visibility 0<v≤1 and fresh random
draws. Allow arbitrary measurable choices
using N, the two lists, an independent seed
and preceding answers. Assume exact settings,
no blur, no additional measurements and no
cap on preparation or computation. The score
is the mean of the two probabilities of a
correct answer.

Use an integer cap d on looks with

    l ≤ d = o(L/l²),       log d/l → α ∈ [0,1].             (1)

For smaller budgets we may give the observer
⌈l⌉ looks in proving an upper bound. Put

    ρ=1 for α≤1/2,      ρ=1/(2α) for α>1/2.

* With the real-zero gap (G) below, predict
  the best limiting score **1−ρ/2**. This
  includes 1/2 for d=⌊√L⌋, 2/3 for
  d=⌊L^(3/4)⌋ and 3/4 for d=⌊L/l³⌋.
  We leave d of order L open.
* Using older estimates alone we get a
  lower bound 1−ρ/2 in the limit and an
  upper bound

      1−[ρ+min(ρ,1−λ)]/4 + o(1),                            (2)

  with λ∈[0,1] defined below. Thus the
  upper bound is at most 1−ρ/4+o(1).
  It matches the lower bound whenever
  λ≤1−ρ+o(1).
* More precisely the **entire transcript**
  under a prime will have total variation
  distance o(1) from that under a longer
  screen with a possible real-character
  weight. This prediction needs only the
  older inputs. It is uniform over procedures
  at a given budget.

### What assumptions concern zeros?

We separate (G) as in [362](../362-arcs/PLAN.md#two-versions-of-the-prime-estimate).
For each primitive nonprincipal real
Dirichlet character with conductor f≥3 and
each real zero β in (0,1) assume

    (1−β) log f ≥ c                                         (G)

for some absolute c>0. The October 2026
preprints by [Banks, Theorem 1.1 and consequence](https://arxiv.org/pdf/2610.15483v1#page=2)
and [Kerr, Theorem 1](https://arxiv.org/pdf/2610.21099v1#page=1)
state such a gap, developing the same
original argument. We have not independently
verified their proofs. The Riemann hypothesis
for the zeta function alone would not supply
this input.

## Why the lower bound is available

The [random mark reading of 387](../387-arrows/PLAN.md#read-a-mark-with-many-binary-answers)
uses no assumptions about zeros. For
1/2<a<α take b the product of primes z<p≤L^a.
Take each x independently uniform on the
b marks j/b, with t independently 0 or 1/4
with equal chances. Maximum likelihood on
all b residues errs with probability at
most (b−1) exp(−v²d/8)=o(1) since
log b=O(L^a)=o(d). Calling a residue
coprime to b prime attains 1−1/(4a)+o(1)
by [380](../380-grids/PLAN.md#how-many-counts-survive-a-longer-screen).
Take a up to α. Guessing achieves the
other case. This charges d signs. Direct
comparison uses bd likelihood factors.

## The idea of the upper bound

Set

    P=max(z,d l²),         M=∏_{p≤P} p,
    K=⌈exp(100d)⌉,         H=K¹⁰.

Products indexed by p run over primes.
We have log M=O(P)=o(L) by 380, and
K,H=N^o(1). Write

    W_B(n)=(B/φ(B)) 1_{gcd(n,B)=1},
    ⟨g⟩=N⁻¹ Σ_{N≤n<2N} g(n),        e(t)=exp(2πit).

Here φ(B) counts units, the residues
coprime to B. The periodic weight W_B
has mean one over its period.

1. Expand the prime mean at any one
   frequency into a main term and terms
   indexed by primitive characters and
   zeros. Their total size apart from a
   possible real zero tends to zero. This
   alone would be too weak to sum over
   all the answer sequences.
2. Fix **one** answer sequence. We construct
   a multiple B of M for the main term
   and possible real zero together. Other
   terms can use their own B. Each B adds
   so few primes that W_B≤(1+o(1))W_M
   pointwise.
3. Each term on this sequence can be
   represented up to a tiny absolute error
   by the same weight W_B times a bounded
   complex function. The extra frequencies
   outside B have total coefficient size
   o(1). Nonnegative likelihoods then give
   relative bounds that we can safely sum.

This avoids placing all rational approximations
on one grid. We will only combine enough
of them at a time to count their possible
values.

## One frequency under prime weights

Use the von Mangoldt weight Λ, equal to
log p on powers p^k for k≥1, zero elsewhere.
For real y call y major if

    y=a/q+η modulo one,     q≤K,    |η|≤2K/N,

where a/q is reduced and q≥1. This
approximation is unique modulo one for
large N since different such fractions
are at least K^(−2) apart on the circle.
Otherwise

    |⟨Λ(n)e(ny)⟩| ≪ L⁴(K^(−1/2)+N^(−1/5)).

Indeed the pigeonhole approximation with
denominator q≤⌊N/K⌋ and error at most
1/(q⌊N/K⌋) then has q>K. Use the estimate
of [Ruzsa and Sanders, Theorem 6.1](https://arxiv.org/pdf/0710.0644#page=10)
at both endpoints as in [362](../362-arcs/PLAN.md#when-every-q-exceeds-k).

### Character coefficients

For a primitive Dirichlet character χ of
conductor f set C_χ(a/q)=0 if f does not
divide q. Otherwise put

    C_χ(a/q)=φ(q)⁻¹ Σ_{u mod q, gcd(u,q)=1} χ̄(u)e(au/q).

Include the constant character with f=1.
We will need the following facts.

* The same mean can be taken on units of
  **any** multiple of f and q, even when
  C_χ(a/q)=0. Reduction on units is onto by
  the Chinese remainder theorem. Averaging
  over the lifts to a common multiple gives
  zero unless χ factors through the units
  modulo q. This requires f|q. Indeed at
  each prime power, factoring through both
  projections implies factoring through the
  smaller power, so otherwise χ comes from
  a proper divisor of f.
* For a nonzero coefficient we need q=f r
  with r squarefree and coprime to f. Its
  magnitude then equals √f/φ(q). To see
  this, on primes over f any extra power
  in q makes the average of e(au/q) over
  lifts vanish by a geometric sum. For
  the part modulo f, all unit frequencies
  give sums of equal magnitude by substitution.
  Nonunit frequencies give zero by the
  previous point. Orthogonality gives f φ(f)
  for the sum of squared magnitudes before
  normalization, hence magnitude √f on
  each unit frequency.
* On remaining prime powers p^j in q the
  local unit mean is zero for j>1, and
  −1/(p−1) for j=1, by subtracting the sum
  over multiples of p. More generally if
  f|B, gcd(B,r)=1 and w is a reduced
  fraction modulo one of denominator r,
  the Chinese remainder theorem gives

      C_χ(j/B+w)=C_χ(j/B) μ(r)/φ(r),                        (3)

  where μ(r) is zero for a repeated prime
  and otherwise (−1) to the number of
  prime factors. Use reduced fractions in
  both C terms.

In particular |C_χ(a/q)|≪log(2q)/√q by
q/φ(q)≪log(2q) from the product estimate
of 380.

### The explicit formula

For a complex parameter u=β+iγ write

    I_u(η)=N⁻¹ ∫_N^(2N) t^(u−1)e(ηt) dt.

Define T_{χ,u}(y)=C_χ(a/q) I_u(η) on the
major frequencies and zero off them. Write
T_{1,1} for the constant character and u=1.
Then uniformly in y

    ⟨Λ(n)e(ny)⟩
       = T_{1,1}(y) − Σ_{χ,u} T_{χ,u}(y) + o(2^(−d)).        (4)

Sum over **primitive** characters with
f≤K including f=1, and their zeros u
with β≥1/2 and |γ|≤H, with multiplicity.
In particular this includes zeta zeros.

For major y, expand e(an/q) on units into
Dirichlet characters modulo q with coefficients
C_χ(a/q). Each character is induced from
one primitive character of conductor dividing
q, with one such lift for each. This follows
also by taking the smallest power at each
prime through which the local character
factors. The nonunit prime powers omitted
from the original mean cost O(L²/N), by
counting the primes dividing q and their
logarithmic weight. Extra Euler factors of
induced characters have no zeros for β≥1/2.

Use [Wang, Proposition 3.3, v2](https://arxiv.org/pdf/1906.03477#page=4)
with height H≤N^(1/4) for large N. On
N≤t≤2N it gives the Λ sum twisted by a
character through t as the principal term
t when present, minus Σ t^u/u over these
zeros of that character, up to O(NL²/H).
Partial summation against e(ηt) gives the
integrals above. The total normalized
error is O(K²L²/H+L²/N), allowing the
factor 1+N|η| for variation, at most K
characters and the endpoint changes between
the two half-open conventions. Together with
the estimate off the major frequencies this
gives (4), since d≥l.

### Total weight of the zeros

Use [Thorner and Zaman, Theorem 2.6, v4](https://arxiv.org/pdf/2208.11123v4#page=4)
at Q=H. Throughout (4) there is at most
one zero with β>1−c₀/log H for a sufficiently
small absolute c₀>0. The logarithm in their
gap is at most 2 log H at these heights.
Any such zero is simple and real with
primitive quadratic character. Denote it
by β₀ with character χ₀, conductor f₀ and
set

    λ=N^(β₀−1).

If no such term occurs in (4) put λ=0,
use f₀=1 for its absent conductor, and
omit all terms multiplied by λ.

By [Corollary 6.1](https://arxiv.org/pdf/2208.11123v4#page=21)
the number of zeros in this sum with
β≥1−w is at most C exp(C w log H) for
0≤w≤1/2, with absolute constants. Their
count covers all primitive conductors
through H, larger than K. Thus

    Σ_{χ,u other than the exception} N^(β−1) = o(1).           (5)

Indeed in bands j≤(1−β)L<j+1 the sum is
at most C exp(−j+C(j+1) log H/L), starting
at j≥c₀L/log H−1→∞. Use the count at
w=1/2 in the last incomplete band. This
argument uses only the older inputs. Under
(G) the possible λ also tends to zero since
log f₀≤log K=o(L).

## The fixed list for one answer sequence

Fix the seed, padding early stops to length
d with ignored answers at zero. At any one
leaf the settings x,t and signs s are
fixed vectors. Its likelihood Z(n) is

    ∏ᵢ ((1+sᵢ v cos(2π(nxᵢ−tᵢ)))/2)
      = Σ_{h∈{−1,0,1}^d} c_h e(n h·x).

It is nonnegative. We have Σ|c_h|≤1
since each factor costs (1+v)/2≤1.
For any T in (4) write T[Z]=Σ c_h T(h·x).
The error in using (4) against Z is still
o(2^(−d)). The following construction is
needed to avoid multiplying (5) by 2^d.

Take **all** major h·x and record their
unique fractions a/q and corresponding
ternary rows h. This list stays fixed.

* For the main term and the exceptional
  term together start at B₀=lcm(M,f₀).
* For any other term start a separate
  construction at B₀=lcm(M,f), where f
  is its conductor. Uniform bounds matter,
  even if there are very many terms.

In either case keep from the fixed list
those fractions whose denominators divide
B₀r for some squarefree r coprime to B₀.
This includes every nonzero coefficient
for the relevant term by (3) and its
preceding conditions. Start B=B₀. Write
each kept fraction uniquely as

    j/B + w modulo one,

where w is reduced of denominator r_w
coprime to B. Here j is taken modulo B
and w modulo one. The split follows from
the Chinese remainder theorem applied to
the prime powers in the denominator.
The part on primes dividing B has denominator
dividing B. Call w the projection, including
w=0 with denominator one. Write V for
the set of distinct current projections.
Only the projections will change as B grows.

### Absorb sets of primes with many projections

Take a nonempty group of primes still
occurring in the denominators r_w, with
product D. If at least D^(1/l) distinct
projections in V have denominators dividing
D, multiply B by D and project again.
Repeat until no group qualifies. The list
is finite. Every step removes at least one
prime from the external denominators,
which are squarefree. Every entry kept at
the start still splits as required. We
never add new fractions to the original list.

We claim the product of all D used has
logarithm below 10d l² for large N. Otherwise
stop at the first step reaching this amount.
Each log D≤d l log 3 since |V|≤3^d. Hence
even here log B=o(L) by (1), and the number
m of steps is O(d l) since the new primes
all exceed P≥z with log z∼l/2.

At each step select one witness row h for
each distinct projection counted at that
step. Form sums of one such witness from
each step. The corresponding rational sums
modulo one are distinct across the choices.
Indeed look at the last step with different
choices. On its new primes all earlier
fractions have zero components. Later
choices agree, and the two projections
differ on this group. Each selected
fraction has denominator dividing the
provisional B.

If two integer row sums were equal, the
two rational sums would be within 4mK/N
of each other modulo one. This is less
than 1/B for large N, so they would be
identical. Thus the integer row sums are
also distinct. Their number satisfies

    exp(10d l) ≤ ∏ D^(1/l) ≤ (2m+1)^d,

impossible since log(2m+1)≤(1+o(1))l.
This proves the claim. In particular at
termination

    log B=o(L),      W_B(n) ≤ (1+o(1)) W_M(n)                (6)

pointwise and uniformly. Indeed including
the conductor adds O(d) to the logarithm
before the deletions. The total number
of extra primes above P is O(d l), so
the sum of their reciprocals is O(1/l).
Additional powers of earlier primes do
not change the unit condition.

## Count projections without forming their common period

We need the following consequence at
termination, uniformly across all lists
and all starting conductors.

    Σ_{w∈V, w≠0} 1/φ(r_w) = o(1).                           (7)

Group w≠0 by positive integers s,k where

    2^(s−1)<r_w≤2^s,       r_w has k prime factors.

Then k log P≤s log 2 and s=O(d). Use A
for the number of projections in this group.
We may suppose A>0. For each projection fix
one ternary row witnessing it. Take ordered
t-tuples of these rows allowing repetitions,
where

    t=⌈d l²/s⌉,      ts=O(d l²),      tk=O(d l).

We will associate one integer row sum to
each tuple, keeping enough information to
bound the number of tuples with the same sum.

### Retain the primes when adding

Let U be the union of the primes in the
tuple's t external denominators. Then
|U|≤tk. Choose integer multipliers between
1 and |U|+1 so that the weighted sum of
the t projections still has **all** the
primes in U in its denominator. This is
possible. Pick the multipliers independently
and uniformly. For each p∈U, fix all but
one multiplier whose projection has a
nonzero component at p. At most one choice
for this multiplier cancels that component
in the sum, since |U|+1<p for large N by
P≥d l². The union bound gives failure
probability at most |U|/(|U|+1).

Choose any successful multipliers for each
tuple. The resulting integer vector sum of
the rows determines U. Indeed its scalar
product with x approximates the corresponding
weighted sum of **full** fractions, with
error ≤2t(tk+1)K/N=N^(−1+o(1)). The latter
sum has denominator at most B·2^(ts)=N^o(1)
by (1) and (6). The spacing of distinct
fractions of at most that denominator is
at least (B·2^(ts))^(−2), so the rational
sum is unique modulo one. Its denominator
outside B has exactly the prime set U.
The vector alone need not determine the
individual rows or multipliers.

### Recover the weight bound

The number of possible vectors is at most

    (2t(tk+1)+1)^d = exp(O(d l)).

For a given U each tuple entry has at most
(C d l)^k possible supports. At a support
with product r≤2^s, termination gives fewer
than r^(1/l)≤2^(s/l) possible projections.
Counting the tuples both ways now gives

    A^t ≤ exp(O(d l)) [(C d l)^k 2^(s/l)]^t,
    A ≤ (C d l)^k exp(O(s/l)).

Here taking the t-th root uses t≥d l²/s.
We have 1/φ(r_w)≪2^(−s) since k/P=o(1).
For fixed k the total weight over
s≥k log P/log 2 is at most

    C(C d l)^k P^(−k) exp(O(k log P/l))
        ≤ C(C′d l/P)^k

by a geometric sum and log P≤l for large N.
Sum over k≥1, using d l/P≤1/l, to prove
(7). We did not assume the product of
**all** external denominators is small.

## Put the projections back into an average

For one term in (4) use the corresponding
final B and V. We claim, for every y=h·x
from the leaf, that

    T_{χ,u}(y) =
      Σ_{w∈V} μ(r_w)/φ(r_w) ·
        ⟨ W_B(n) χ̄(n) n^(u−1) e(n(y−w)) ⟩
      + N^(β−1) o(2^(−d)).                                  (8)

The claim includes the pole u=1, χ=1.
The error is uniform in all zeros in (4).
We verify why projecting the fixed list
does not introduce spurious large terms.

### Resolve the frequencies modulo B

Expand W_B χ̄ in its finite Fourier series
on residues modulo B. The term multiplying
e(−nj/B) is C_χ(j/B) since f|B. Every
coefficient has magnitude at most one.
For fixed w, take a nearest j/B to y−w
modulo one. All other terms are at least
1/(2B) away. Partial summation of a
geometric sum gives for nonintegral ξ

    |⟨n^(u−1) e(nξ)⟩| ≪ N^(β−1) H/(N‖ξ‖),

where ‖ξ‖ is distance to the nearest integer.
Indeed the weight has total variation
O(N^(β−1)(1+|γ|)) on this interval. Thus
the other terms together cost O(B²H/N)
after removing the factor N^(β−1).
For the nearest term, if the distance
exceeds H²/N it costs O(1/H). These errors
remain of the same orders after summing over
w by (7) and counting the zero projection.
They are o(2^(−d)).

There can be at most one pair w,j with
distance at most H²/N. All w+j/B are
distinct by reduction to denominator
coprime to B, and their separation is at
least 1/(BK²) since all r_w≤K. If a
near pair exists write

    y=w+j/B+η modulo one,       |η|≤H²/N.

Replacing the normalized sum of n^(u−1)e(nη)
by I_u(η) costs O(N^(β−1) H²/N) by the
derivative bound on unit intervals. Formula
(3) gives exactly the coefficient C_χ(w+j/B).

### Check the cutoff and the drift

If T_{χ,u}(y) has a nonzero major coefficient,
its approximation was on the original list
and was kept for this term. It must give the
near pair above. Conversely if the near pair
has denominator ≤K after reduction and
|η|≤2K/N, it gives precisely the unique major
approximation, regardless of whether its
coefficient is zero.

If the near denominator exceeds K, the
coefficient is O(log K/√K) as proved above.
If N|η|>2K the normalized integral satisfies

    |I_u(η)| ≪ N^(β−1) K^(−1/2).

For this estimate put t=Nx and use phase
g(x)=γ log x+2πηNx on 1≤x≤2 with weight
x^(β−1). If |γ|≤πN|η|, the derivative
is monotone of magnitude at least πN|η|.
Integration by parts gives O(1/K) after
removing N^(β−1), since the weight and
the reciprocal derivative have bounded
variation of orders one and 1/K. Otherwise
|g″|≥|γ|/4≫K. The set where |g′|<√K
has length O(1/√K). On each remaining
piece the same integration by parts costs
O(1/√K). Both estimates allow the largest
heights in (4). This proves (8) including
the errors at both cutoffs.

## Sum the probabilities, allowing feedback

Multiply (8) by c_h and sum over h. The
absolute error keeps the stated size.
In the average on the right, e(ny) is
replaced by Z(n)≥0. The w=0 coefficient
is one and the total absolute coefficient
for other w is o(1) by (7). Therefore

    T_{χ,u}[Z] = ⟨W_B χ̄ n^(u−1) Z⟩
            + N^(β−1) [o(1) ⟨W_M Z⟩ + o(2^(−d))],           (9)

where (6) lets us use the same W_M for all
error bounds. Each nonexceptional zero has
its leading average bounded in magnitude by
(1+o(1)) N^(β−1)⟨W_M Z⟩. Use (5) to sum
these terms and their errors. For the one
possible exceptional zero we can replace
n^(β₀−1) by λ with absolute error O(1/L)
in the weight, since a exp(−aL)≪1/L for
a=1−β₀≥0. This also costs o(1)⟨W_M Z⟩.

Combine (4) and (9). For the **same** B
used for the pole and possible exception,

    ⟨Λ Z⟩ = ⟨W_B (1−λχ₀) Z⟩
             + o(1) ⟨W_M Z⟩ + o(2^(−d))
          ≤ ⟨W_M (1−λχ₀) Z⟩
             + o(1) ⟨W_M Z⟩ + o(2^(−d)).                    (10)

The last step uses (6) and 0≤1−λχ₀≤2.
It does not require this factor to be
bounded away from zero. The particular B
is allowed to depend on the leaf.

For fixed seed, summing Z over the leaves
gives one for every n. Summing the error in
(10) over all leaves costs o(1). The
periodic weights W_M and W_M(1−λχ₀) have
mean 1+o(1) in [N,2N). For the latter take
a period lcm(M,f₀)=N^o(1). Its χ₀ term
has mean zero in a full period by summing
over units modulo f₀, since the character
vanishes off these units and all additional
restrictions involve other primes. The
partial period costs O(lcm(M,f₀)/N) since
the full weight is nonnegative.

The Λ weight also has mean 1+o(1), for
example by (4) at zero frequency. There the
exceptional coefficient vanishes. Removing
powers of degree at least two costs O(L²/√N)
and using uniform primes changes total
variation by O(1/L) since log p=L+O(1).
Thus after normalizing, (10) bounds the
positive part of the difference of two
probability laws in sum by o(1). This
proves the asserted total variation result,
also after integration over the seed. In
particular **one-sided** domination suffices.
The reverse of (6) would fail on the newly
excluded multiples.

## Translate to the score

For the other label replace the screened
composites by all survivors through z.
This costs o(1) in total variation by
[380](../380-grids/PLAN.md#how-many-counts-survive-a-longer-screen).
Use W_m with m=∏_{p≤z}p and put

    ρ_N=∏_{z<p≤P}(1−1/p).

Then W_m=ρ_N W_M on the support of W_M.
By the product estimate in 380,
ρ_N∼log z/log P→ρ since log d/l→α.

We can now give away n itself under the
**two replacement laws**. This can only
increase the score on their transcripts.
Their overlap is, up to o(1),

    ⟨W_M min(ρ_N,1−λχ₀)⟩
       = [ρ+min(ρ,1−λ)]/2 + o(1).

If the exception occurs, the W_M mass
outside units modulo f₀ is o(1), by summing
1/p at primes dividing f₀ above P as in
(6) and using complete periods. On units
the two character signs have equal mass
up to o(1) by the same period argument.
With λ=0 the formula is immediate. The
best score for equal priors is one minus
half the overlap, proving (2).

### How much of the gap is needed?

For any budgets in (1) it suffices to have
(1−β₀)L→∞ whenever the possible exception
occurs. For example, a bound

    1−β ≥ c/(log f)^A

with fixed A≥1 suffices whenever d^A=o(L)
because f₀≤K. This includes the entire range
in (1) for A=1, and α<1/A for larger A.
Even without such a bound the classical
estimate in [Thorner and Zaman, Remark 1.2](https://arxiv.org/pdf/2108.10878v2#page=2)
suffices for d=O(l), as in 387. For an
excess bounded away from zero over 1−ρ/2,
(2) would require λ above 1−ρ by a fixed
amount along a subsequence.

For an **expected** cap d under each label
we get the same sharp score under (G).
Choose a multiplier A_N→∞ with
log A_N=o(l) and A_N d=o(L/l²), for
example min(l,√(L/(d l²))). Stop at
⌈A_N d⌉ looks and give any answer on
timeout. Markov's inequality costs o(1)
under each original label and the exponent
α is unchanged. The older upper bound
applies with λ for the enlarged cap,
and the hard-budget lower bound still works.

## Finite checks and challenges before scoring

We will test the projection and probability
steps on exactly periodic signals. Use no
input tables or pilots. The number theory
inputs, cutoff errors and uniform bounds
need proof review. These examples test
identities and inequalities within the
argument. They cannot test a gap for zeros.

### A finite set of frequencies

Use B₀=60, the cyclic list p=(7,11,13,17,19)
and Q=60·7·11·13·17·19. For d=1,…,6 use
i=0,…,d−1 with the following menus.

1. xᵢ=1/pᵢ.
2. xᵢ=1/(4pᵢ).
3. xᵢ=1/(pᵢ p_{i+1}).
4. xᵢ=2^i/Q.

Take all ternary differences h·x exactly
modulo one, with zero drift and no cutoff.
Every denominator divides Q. Use the
projection rule above with finite threshold
√D for absorbing a group of product D.
Prefer the fewest primes, then the least D.
At termination put

    R=Σ_{w∈V, w≠0} 1/φ(r_w).

For **every ordered pair** of final
projections w,w′, allow repetitions and
zero. Take the least positive integer j
such that w+j w′ has denominator exactly
lcm(r_w,r_{w′}). Require j at most one
plus the number of primes in that union,
by avoiding one forbidden residue at each
overlap. There are at most five primes
and all are at least seven.

In `weights.csv` save 24 rows by menu then d.
Save menu, d, distinct full frequency count,
initial projection count, number of absorption
steps, final B, final projection count, R,
number of pairs with j>1 and largest j.
Require positive nonincreasing counts of
frequencies from full to initial to final,
with zero retained. Require B₀|B|Q, valid
step counts, nonnegative R and R=0 exactly
when only zero remains.

At d=6 require menus 1 and 2 to give the
same B with V₁=4V₂ modulo one. Multiplication
by four takes the second menu to the first
and permutes the external coordinates, so
it preserves every group test. The two sets
need not agree before that permutation.
Predict B=420 there, and that menu 4 absorbs
no primes. Predict
at least one menu needs a multiplier
strictly larger than two at d=6.

### Compare the probabilities of all histories

Use n uniform modulo Q before weighting.
Compare weights

    W_Q(n)(1−aχ₄(n)),       W_B(n)(1−aχ₄(n))

where a=0 or 1 and χ₄ is one at 1 modulo
four, minus one at 3 and zero elsewhere.
This artificial weight tests the sign and
normalization of the bias term. At a=1
only 3 modulo four survives. Both weights
have mean one. Use v=1 with tᵢ=1/4 at
even i and zero at odd i. Keep all d signs.
Positions and phases are predetermined in
these checks.

For each sign sequence let Z(n) be its
likelihood and write A,C for its probabilities
under the first and second weights. Require
the **exact** identity

    A = E_n W_B(n)(1−aχ₄(n)) Z(n)
                  · [Σ_{w∈V} μ(r_w)/φ(r_w) e(−nw)].         (11)

Here the average applies to the whole
product. Indeed the missing unit conditions
have a finite Fourier expansion on Q/B.
On any frequency h·x only the projection
matching its component outside B can
contribute by orthogonality. That projection
belongs to V. Its coefficient is exactly
the local unit mean in (3).

Require |A−C|≤R C for every leaf. We will
compare two ways of summing this estimate.
Replacing C by one at each leaf gives
2^(d−1)R for total variation. Summing C
as a probability gives R/2.

In `signals.csv` save 48 rows by menu, d,
then a. Give menu, d, a, number of leaves
with A≠C, largest |A−C|, largest |A−C|/C
over C>0, total variation Σ|A−C|/2, then
2^(d−1)R and R/2. Require real probabilities
in [0,1], both sums one, the identity (11),
the leaf bounds and both total variation
bounds on every row. Require that the full
law at each depth agrees with summing its
two extensions at the next depth. The
restricted law may use a different B there.

* For menu 1 at d=6 with either a, predict
  the coarse bound exceeds one, R/2 is below
  one and the actual total variation lies
  strictly between zero and R/2.
* At d=6 predict that changing a leaves
  both laws unchanged for menus 1 and 3,
  and changes at least one leaf probability
  in each law for menus 2 and 4.
* At d=6 for each a predict less total
  variation on menu 4 than on menu 1.

### Independent checks and cost

Use standard Python only. Save integers and
reduced fractions. Compare every field,
order and row count. Keep misses including
equality on strict predictions. A disagreement
or failed required check leaves the affected
result unresolved.

The driver uses frequency indices scaled
by Q, enumerating the 3^d ternary rows.
It can represent projections by their local
indices modulo Q/B since the dropped part
is determined separately modulo B. At each
step count current projections whose outside
indices vanish beyond the proposed group.
Use greatest common divisors for denominators
and cancellation tests. Expand each sign
factor directly into three Fourier terms.
Evaluate averages by multiplying unit means
on the local coordinates. In particular the
local mean at 4 is a weighted sum at residues
1 and 3 with fourth roots of unity, keeping
real and imaginary parts exactly. Check (11)
using the matching projection of each term
and the coefficient from its denominator.

The checker starts with binary subset sums
of the positions and takes pair differences.
It can remove the B part of a fraction y
by finding the unique w of denominator
dividing Q/B with B w=B y modulo one.
Use distinct rational projections and test
prime cancellations by reductions at each
prime. For the signs, expand the squared
amplitude from 387 in pairs of binary words.
At v=1 the two coefficients of each factor
inside the absolute value are 1/2 and
sᵢ e(−tᵢ)/2. Precompute the frequency means
for each law and the right side of (11).
For the latter the checker can sum over all
w∈V. Require contributions with a frequency
outside the B grid after subtraction to
vanish. Get the unit means independently by
inclusion and exclusion on the odd primes.
For each odd divisor j of B or Q as relevant,
sum over multiples of j in each of the two
odd classes modulo four. At frequency h/Q
this geometric sum vanishes unless Q/(4j)
divides h. Otherwise all terms have the same
phase, a fourth root of unity. Include the
sign from the number of primes of j, the
chosen class weight and normalization.

The largest projection set has at most 729
elements. There are at most 64 histories
per menu, depth and weight. The largest
squared-amplitude expansion uses 4,096
word pairs per history. Shared denominators,
precomputed frequency means and integer
arithmetic should keep each pass within
seconds to a few minutes on one CPU.
