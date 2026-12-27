# 403 · Can irregular sites beat an equal grid?

[400](../400-ports/) gives a limiting
score for sorting a pure wave with one
port reading. It allows any weights and
any subset of a common grid. The separate
result with unrestricted sites covers
only smaller budgets. Here remove the
common-grid restriction at every budget
with log s=o(log N).

## Instrument and prediction

Keep the [experiment of 400](../400-ports/PLAN.md#instrument-and-predictions).
Choose a uniform prime or a uniform screened
composite in [N,2N), giving the two lists
equal probability. The screen excludes
multiples of primes through
z=⌊√(10 log₂ N)⌋. Put L=log N, with
natural logs unless marked.

Choose up to s real positions x_i in laps,
positive weights a_i summing to one and
a fixed orthogonal projection E. At count n
make one binary reading with probability
of reporting prime

    Z(n)=ψ(n)* E ψ(n),       ψ_i(n)=√a_i e(n x_i),
    e(t)=exp(2πit).

Both lists are supplied. Allow an independent
seed, exact settings and free computation.
Maximize the balanced probability of a
correct answer. We count sites, with no
other sample, power measurement or feedback.
Upper bounds also hold for every Hermitian
test 0≤E≤I.

Let log s=o(L). Put

    d=max(log(2s), log L),       Y=max(z,d),
    ρ=∏_{z<p≤Y prime} (1−1/p).

With the real-zero gap (G) below we predict
the **best** score is

    1−ρ/2+o(1).                                              (1)

This is the common-grid result of 400.
The harmless shift from log s to d
changes the product by o(1), since z
eventually exceeds log L. In particular
for s=⌊exp(L^α)⌋, 0<α<1, the limit is

    1/2 for α≤1/2,       1−1/(4α) for α>1/2.

Without (G) we obtain the lower bound
in (1) and an upper bound 1−ρ/4+o(1).
We also locate the only possible extra
term, prove when it would be attainable,
and test the converse implication from
(1) for all such budgets to (G). This
does not settle (G) independently.

All comparisons concern any sequence
N→∞ and positive integer budgets s=s(N)
with log s=o(L), including subsequences
and varying growth rates. The o(1) in
(1) is an additive difference tending
to zero along each sequence, even when
the right side has no limit. Optimize for
each N separately.

### External input

Use the precise [gap in 400](../400-ports/PLAN.md#what-could-depend-on-zeros).
For an absolute c>0 and every primitive
nonprincipal real Dirichlet character of
conductor f, every real zero 0<β<1
satisfies

    (1−β) log f ≥ c.                                        (G)

This is the qualitative statement of
[Banks, Theorem 1.1 with its all-conductor
consequence](https://arxiv.org/pdf/2610.15483v1#page=2)
and [Kerr, Theorem 1](https://arxiv.org/pdf/2610.21099#page=1).
These October 2026 preprints develop the
same argument. We have not independently
verified their proofs. The results below
that retain a possible real zero use
only older estimates.

### How we will handle many sites

Each ordered pair contributes a frequency
x_j−x_i. There can be too many unrelated
denominators to collect on one grid.
Instead we keep an ordinary screen through
Y. Extra terms are indexed by rational
shifts with denominators using larger
primes. We group sites into short arcs
after reducing positions modulo the
period of that screen and a character.
Each extra shift links a group to only
a few other groups.

The main step is to direct these links
so the **squared** weights leaving every
group have small sum. If this failed, we
could build walks with substantial total
weight. Adding the shifts along a walk
would retain many primes in its denominator.
There is too little weight available to
reach any one endpoint in this way. We
will then use the orthogonality of vectors
on different groups to control the total
effect of all links on a port probability.

## Prime averages at one frequency

For an arithmetic function g write

    ⟨g⟩=N⁻¹ Σ_{N≤n<2N} g(n),
    W_B(n)=(B/φ(B)) 1_{gcd(n,B)=1},
    M=∏_{p≤Y prime}p,      K=⌈exp(100d)⌉,       H=K¹⁰.

Here φ counts reduced residues. We have
log M=O(Y)=o(L) by [380](../380-grids/PLAN.md#how-many-counts-survive-a-longer-screen).
Also log H=o(L). Use Λ for the von
Mangoldt weight, equal to log p at powers
of a prime p and zero elsewhere.

We recall the [one-frequency argument
of 390](../390-projections/PLAN.md#one-frequency-under-prime-weights),
making the precision and growth conditions
explicit. For a primitive character χ of
conductor f and a reduced fraction a/q put

    C_χ(a/q) = φ(q)⁻¹ Σ_{r mod q, gcd(r,q)=1} χ̄(r) e(ar/q)

if f divides q, and zero otherwise. Include
the constant character 1 with f=1.
For u=β+iγ put

    I_u(η)=N⁻¹ ∫_N^(2N) t^(u−1) e(ηt) dt.

Call a frequency y major if, modulo one,

    y=a/q+η,      q≤K,       |η|≤2K/N.

This reduced fraction is unique since
distinct fractions are at least K⁻²
apart. Set T_{χ,u}(y)=C_χ(a/q) I_u(η)
there, and zero at other frequencies.
Uniformly in y we use

    ⟨Λ(n)e(ny)⟩
        = T_{1,1}(y) − Σ_{χ,u} T_{χ,u}(y) + o(exp(−2d)).    (2)

Sum over primitive characters of conductor
at most K, including 1, and their zeros
u with β≥1/2 and |γ|≤H with multiplicity.

### Precision in (2)

* Off the major frequencies use [Ruzsa
  and Sanders, Theorem 6.1](https://arxiv.org/pdf/0710.0644#page=10)
  with a pigeonhole approximation of
  denominator at most ⌊N/K⌋ and therefore
  above K. As in 390 this bounds the
  normalized sum by O(L⁴[K^(−1/2)+N^(−1/5)]).
* At a major frequency expand e(an/q)
  on reduced residues by characters modulo
  q. Each comes from one primitive character
  with f dividing q. Extra Euler factors
  have no zeros for β≥1/2. Nonunit prime
  powers cost O(L²/N). For 1≤H≤N^(1/4)
  use [Wang, Proposition 3.3, v2](https://arxiv.org/pdf/1906.03477#page=4)
  for the character sums through t in
  [N,2N]. The main term is t for the
  principal character only, then subtract
  Σ t^u/u for the indicated zeros of that
  character. The error is O(NL²/H).
  Partial summation against e(ηt) gives
  the integrals above. Summing over at
  most K characters with |C_χ|≤1 and
  paying O(K) for the variation gives
  normalized error O(K²L²/H+L²/N),
  including endpoint corrections.

These bounds are o(exp(−2d)) since
log L≤d=o(L). There is no extra restriction
on d in this part of 390.

### Total size of the zero terms

For sufficiently small absolute c₀>0,
there is at most one term in (2) with
β>1−c₀/log H by [Thorner and Zaman,
Theorem 2.6, v4](https://arxiv.org/pdf/2208.11123v4#page=4)
with their Q=H. The log in their region
is at most 2 log H. Such a term must
come from a simple real zero β₀ with
primitive quadratic character χ₀. Write
f₀ for its conductor and λ=N^(β₀−1).
Otherwise use f₀=1, λ=0 and omit this
exceptional term throughout.

By their [Corollary 6.1](https://arxiv.org/pdf/2208.11123v4#page=21)
the number of terms in (2) with β≥1−w
is at most C exp(C w log H) for
0≤w≤1/2. As in 390 this gives

    Σ_{other zeros} N^(β−1) = o(1).                          (3)

Indeed group by j≤(1−β)L<j+1. The first
possible j is at least c₀L/log H−1→∞,
and the sum over each band is at most
C exp(−j+C(j+1)log H/L), using w=1/2
if the band crosses that cutoff. Under
(G) we also have λ=o(1).

## Which pairs of sites can interact?

Take one T_{χ,u} from (2), including
the pole T_{1,1}. For the pole and
exception together use B=lcm(M,f₀).
For each other term use B=lcm(M,f).
Always log B=o(L). Consider the shifts w
modulo one of reduced squarefree denominator
r≤K coprime to B. Include w=0 with r=1.
Define

    c(w)=μ(r)/φ(r),

where μ(r) here is (−1) to the number
of primes dividing r.

The [character calculations of 390](../390-projections/PLAN.md#character-coefficients)
give

    C_χ(j/B+w)=C_χ(j/B)c(w),          |C_χ(a/q)|≤√q/φ(q).   (4)

The second bound uses a reduced fraction.
Indeed the average defining C_χ can be
taken on units of any common multiple of
q,f, by the character cancellation on
lifts proved in 400. Over primes outside
B each nonzero local frequency contributes
−1/(p−1) from a uniform nonzero residue.
This proves the product. At a higher power
outside B the average is zero since the
higher digits are unrestricted. More
generally at p dividing B with a larger
exponent in q than in B there is also
an unrestricted digit, so the mean is
zero. Thus every major fraction of nonzero
coefficient has such a representation.
The second inequality follows by summing
the squared character sums over all
frequencies modulo q as in 400. In
particular this is O(q^(−1/4)) by the
elementary φ estimate there.

### Make a finite graph

Set h=H²/N. Reduce each real site modulo
1/B onto a circle of circumference 1/B.
Partition into ⌊1/(Bh)⌋ equal half-open
cells of width l, so h≤l≤2h eventually.
Keep only occupied cells as vertices,
at most s. Denote cell centers by t_i,
using cell indices here. Distances on this
circle use the nearest lift modulo 1/B.

Join i to j if t_j−t_i is within 4h
of a nonzero shift w from the list.
Reversing direction negates w. Distinct
shifts, including zero, have distance
at least 1/(BK²) on this circle. Indeed
their difference cannot be a nonintegral
multiple of 1/B since both denominators
are coprime to B, and clearing denominators
gives the spacing. Since BK²h=o(1), there
are no loops or ambiguous labels for large
N. For a given vertex and oriented shift,
there are at most **nine** possible next
vertices, by spacing l≥h in a closed
arc of length 8h. This includes wraparound.

### Check a pair, including sites next to cell edges

For actual sites x_i,x_j put y=x_j−x_i,
and let w denote their ordered cell edge
label if there is one. Set

    F(v)=⟨W_B(n) χ̄(n) n^(u−1) e(nv)⟩.

Uniformly we have

    T_{χ,u}(y) = F(y) + c(w) F(y−w)
                  + N^(β−1) o(exp(−2d)),                    (5)

omitting the term with w if no edge is
present. This includes pairs in one cell.
In fact, if a major approximation contributes,
its rational part equals j₀/B+w₀ as in
(4). When w₀≠0 the center difference is
within 2K/N+l≤4h of w₀. It therefore
gives exactly the edge in (5). When w₀=0
the first term is available on every pair.

For the converse estimate expand W_B χ̄
on the residues modulo B. The coefficient
of e(−n j₀/B) is C_χ(j₀/B). In each
F(y−v) used in (5), with v=0 or v=w,
keep a nearest j₀/B to y−v. Partial
summation against n^(u−1) bounds the
normalized exponential sum at distance
t>0 from an integer by

    O(N^(β−1) H/(Nt)),

since the variation on [N,2N] is at
most O(N^(β−1)H). Other terms are at
least 1/(2B) away, so together cost
O(B²H/N) after removing N^(β−1).
If even the nearest distance exceeds h,
it costs O(1/H) on the same scale.

There is at most one near term across
both F expressions by the spacing above.
Write y=j₀/B+v+η modulo one with |η|≤h.
Replacing the sum by I_u(η) costs
O(H²/N) on this scale by a derivative
bound over each unit interval. By (4)
the coefficient now exactly matches that
of the indicated fraction.

If its reduced denominator exceeds K,
use (4) to get O(K^(−1/4)). If N|η|>2K
the integral itself costs O(K^(−1/2))
by [390's drift estimate](../390-projections/PLAN.md#check-the-cutoff-and-the-drift).
Indeed after scaling to [1,2] the phase
is γ log t+2πNηt. For |γ|≤πN|η| its
derivative is monotone of magnitude ≫K.
Otherwise its second derivative has
magnitude ≫K. In the latter case discard
a set of length O(1/√K) on which the
first derivative has magnitude below √K.
On the remaining intervals integration
by parts costs O(1/√K), since the
amplitude has bounded variation and
the reciprocal derivative is monotone.
Every error above is o(exp(−2d)) after
removing N^(β−1). This proves (5) even
when the center test admits a pair whose
actual difference is outside the cutoff.

## Why the graph has an inexpensive orientation

Give an edge labelled by w, with denominator
r, the nonnegative weight

    g(w) = 1/φ(r)².

We prove every nonempty induced subgraph
has a vertex of weighted degree less than

    τ=1/√(log Y).

This holds for all sufficiently large N
uniformly in the choices of sites and B.
Delete such a vertex repeatedly and orient
each remaining incident edge away from
the vertex being deleted. Then the sum of
weights on edges directed out of any one
vertex is at most τ.

### Build walks if every degree is high

Suppose instead every vertex in some
nonempty induced subgraph has weighted
degree at least τ there. Start at any
one vertex. Grow walks in this subgraph,
recording each shift in the direction
actually traversed. Stop each walk the
first time

    Σ log r ≥ 8d.                                            (6)

Before stopping, let U be the set of
primes occurring in denominators already
used. For a proposed next r write

    r = D F,

where D contains just the primes in U.
Reject the edge if log D≥(log r)/4.
Thus a rejected edge has D>Y and F≤D³.
This rule accounts for any number of
repetitions, including backtracking.

We claim all rejected edges together
cost O(1/log Y) at this vertex. Indeed
with D fixed, sum over the possible
squarefree F≤D³. For a given r there
are φ(r) reduced shifts and at most
nine next vertices per shift. Thus we
lose at most

    9/φ(D) ∏_{Y<p≤D³ prime} (1+1/(p−1))
       ≪ log D/[φ(D) log Y]

by the prime product estimate of 380.
Every D is a squarefree product on U.
The logarithmic sum satisfies

    Σ_D (log D)/φ(D)
       = [∏_{p∈U}(1+1/(p−1))] Σ_{p∈U} (log p)/p
       = O(1).                                               (7)

Indeed Σ_{p∈U} log p<8d before (6).
Every p exceeds Y≥d, so the last sum
is at most 8d/Y and the product is at
most exp(O(d/(Y log Y))). This proves
the claim.

At every unfinished walk the retained
next edges therefore have total weight
at least τ/2. Every step has log r>log Y,
so the number of steps is at most

    m=⌈8d/log Y⌉.

Give each completed walk the product
of its edge weights. Their sum is at
least (τ/2)^m=exp(−o(d)). This follows
by backward induction, treating an
already stopped walk as having just one
continuation of weight one. We used
m log log Y=o(d), valid also when
d=log L and Y=z.

### What the endpoint determines

Let w_* be the sum modulo one of the
shifts along a completed walk. Its
reduced denominator r_* obeys

    exp(4d) ≤ r_* ≤ K exp(8d).                               (8)

Indeed the upper bound allows the last
step to add log K. For the lower bound
consider a prime p appearing in t of
the traversed denominators. If t=1 it
must survive in the sum, by reduction
modulo p after clearing the squarefree
common denominator. If t≥2, even losing
p entirely costs at most t log p from
the accumulated logarithm. This is at
most 2(t−1) log p, twice its contribution
to the sum of log D. That sum is below a
quarter of the total over the traversed
log r, so more than half that total
survives.

The displacement between the endpoint and
start centers modulo 1/B differs from
w_* by at most 4mh by summing the edge
bounds. Two different sums satisfying
(8), with denominators coprime to B,
have distance at least

    1/[B(K exp(8d))²] = N^(−o(1))

on this circle. This exceeds 8mh since
mh=N^(−1+o(1)). Thus **at a given
endpoint the sum is unique**, even for
walks of different lengths. The argument
uses the centers themselves, without
choosing an actual site at any transition.
An ordered list of j shifts and a start
vertex determine at most 9^j possible
walks, by the per-step neighbor count.
We need not determine the intermediate
vertices uniquely.

### Bound the total weight of lists with one sum

Use the finite set of primes Y<p≤K
outside B. Express each shift uniquely
as a sum of a_p/p modulo one over these
primes, allowing zero digits a_p. This
is the Chinese remainder theorem on their
product. The nonzero digits occur exactly
at primes in the shift's denominator.
Addition is coordinate by coordinate
modulo p. The weights factor as products
of

    g_p(0)=1,       g_p(a)=1/(p−1)² for a≠0.

For any j=1,…,m, forget the restrictions
on successive shifts. Allow even zero and
denominators above K on these primes.
Summing over all lists giving w_* then
gives the product of the j-fold convolutions
g_p^{*j} at its digits. Here convolution
sums over all ordered lists giving a
specified residue, without normalization.

For a digit with t≥1 nonzero summands,
choose their positions and all values
except the last nonzero one. Its value
is forced, possibly invalid. The weight
at a prescribed output is therefore at
most

    binom(j,t) (p−1)^(t−1) / (p−1)^(2t).

Since m/Y=o(1), summing these bounds
gives, uniformly,

    g_p^{*j}(0) ≤ 1+O(j²/p³),
    g_p^{*j}(a) ≤ O(j/p²) ≤ 1/p for a≠0.

For zero output the first nonconstant
contribution needs at least two summands.
The product of the zero-digit bounds is
at most exp(O(m²/Y²))=1+o(1) by summing
p^(−3) even over all integers above Y.
Multiplying by the nonzero-digit bounds
leaves at most (1+o(1))/r_*.

At each endpoint sum over all lengths
and include multiplicities of walks giving
one ordered list. By (8) the result is
bounded by

    m 9^m (1+o(1)) exp(−4d) = exp(−4d+o(d)).

There are at most s≤exp(d) endpoints.
This contradicts the lower bound
exp(−o(d)) and proves the orientation
claim. Walks with repeated vertices or
repeated shifts were included throughout.

## Return to the port probability

At each n let v_i be the vector ψ(n)
restricted to cell i and zero elsewhere.
These vectors are orthogonal, and
Σ_i ‖v_i‖²=1. Along an oriented edge
i→j with its ordered shift w set

    b_{ij}=c(w)e(−nw).

In (5) the correction with this orientation
uses the sum

    Σ_{i→j} b_{ij} v_i* E v_j.

Its absolute value is at most √τ. Group
by j and take u_j=Σ_{i→j} conj(b_{ij}) v_i.
By orthogonality and the orientation,

    Σ_j ‖u_j‖² = Σ_i ‖v_i‖² Σ_{i→j} |b_{ij}|² ≤ τ.

Now apply Cauchy–Schwarz to Σ_j u_j* E v_j,
since Σ_j ‖E v_j‖²≤1. The opposite
orientations contribute the conjugate
sum because E is Hermitian. Thus the
whole correction inside the arithmetic
average is bounded by 2√τ. This estimate
has no factor for the dimension or
number of sites.

For precision, write T[Z] for summing
T(x_j−x_i) over actual sites with
coefficients E_{ij}√(a_i a_j). Their
total absolute value is at most s by
|E_{ij}|≤1 and Cauchy–Schwarz. The
absolute errors of (5) therefore cost
N^(β−1)o(1). Since ⟨W_B⟩=1+o(1)
uniformly by complete periods and B=N^o(1),
the correction just bounded gives

    T_{χ,u}[Z] =
       ⟨W_B(n) χ̄(n) n^(u−1) Z(n)⟩ + N^(β−1)o(1).           (9)

The chosen graph and orientation may
depend on the conductor. Every bound is
uniform in the allowed conductors, zeros
and instruments.

### One remaining bias

Use a for acceptance on primes, c on
screened composites and B=lcm(M,f₀).
The prime acceptance is ⟨Λ Z⟩+o(1)
by [362](../362-arcs/PLAN.md#when-every-q-exceeds-k),
using 0≤Z≤1 to pay once for the change
of law. Apply (2) to all pairs. Its errors
sum to o(1). In (9) each nonexceptional
zero contributes O(N^(β−1)) since
0≤Z≤1. They sum to o(1) by (3).
For the exception n^(β₀−1)=λ+O(1/L)
uniformly since t exp(−tL)=O(1/L) at
t=1−β₀≥0. We conclude

    a = ⟨W_B (1−λχ₀) Z⟩ + o(1),
    c ≥ ρ ⟨W_B Z⟩ − o(1).                                  (10)

For the second line replace screened
composites by all survivors, at cost o(1)
by 380. Keep only survivors coprime to B
and use complete periods as in 400. The
product for the extra screen is ρ+o(1)
since the sum of reciprocals of primes
dividing f₀ above Y is at most
(log K)/(Y log Y)=o(1).

If λ>0, the two signs of χ₀ each carry
half the mass under W_B up to o(1), by
complete periods and nontriviality on the
units. Bound a−c using the positive part
of 1−λχ₀−ρ. This gives the upper bound
on balanced accuracy

    (1+a−c)/2 ≤ 1−[ρ+min(ρ,1−λ)]/4+o(1).                    (11)

At λ=0 the same formula holds directly.
These estimates were uniform for each
fixed seed, so averaging over the seed
leaves them unchanged. Under (G) this
proves the upper bound in (1).
The [regular construction of 400](../400-ports/PLAN.md#achieving-the-common-grid-score)
attains (1) up to o(1) from below
regardless of (G).

### When would the extra term matter?

First suppose that along a sequence with
an exception we have f₀≤√s. Put
W=(log s)/(2C) with C>1 and
Σ_{p≤t}log p≤Ct for all t≥2 by 380.
Use the grid of

    q = lcm(f₀, ∏_{z<p≤W prime} p)

equally weighted positions j/q. Then
q≤s and q divides B, so the state
identifies n modulo q. Accept only on
units modulo q where 1−λχ₀ exceeds ρ.
This gives a projection, as in 400.
Even if this choice is unknown to the
designer, the optimal decisions using
the supplied lists can only improve it.

The prime acceptance follows from (10).
For this rule the second inequality of
(10) is also an equality up to o(1).
Indeed, on conditioning the original screen
on being a unit modulo q, its projected
law there is uniform up to incomplete
periods. The conditioning probability
is ρ+o(1). Relative to B, the missing
primes above z are all larger than W,
and their reciprocal sum is o(1) since
either Y=z or W is at least a constant
times Y for large N. Hence (11) is
attainable to o(1) in this case.

At the other extreme, if

    s log²(2f₀)/f₀ → 0,

the exceptional term T_{χ₀,β₀}[Z] is
o(1) directly. Its frequency coefficient
has magnitude at most √f₀/φ(f₀) by
the [character calculation of 390](../390-projections/PLAN.md#character-coefficients).
This is O(log(2f₀)/√f₀) by 380.
Furthermore

    Σ_{i,j} |E_{ij}|√(a_i a_j) ≤ √(trace(E* E)) ≤ √s

by Cauchy–Schwarz. Thus (1) holds in
this regime as well. We make no sharp
claim for intermediate conductor sizes
with a significant exception.

Finally suppose (G) fails. There are then
primitive nonprincipal real characters and
zeros β with

    ε=(1−β) log f → 0.

The conductors must tend to infinity by
the [fixed-conductor bound (1.2) of Thorner
and Zaman](https://arxiv.org/pdf/2108.10878v2#page=2).
Take s=f² and choose integer N with
log N=(log f)/√ε+o(1), rounding N upward.
Indeed (1.2) with exponent 1/2 gives
1−β≫1/√f once ε is small, so
log L≤(1/4+o(1)) log f.
Then log s=o(L), d∼2 log f and
(1−β)log H→0. These zeros enter (2) and
are precisely its exceptions by uniqueness.
We have f₀=√s and λ→1. Thus (11) is
attainable and differs from (1) by
ρ/4+o(1). This difference stays positive
and bounded away from zero since
ρ≥1/2−o(1) by the prime product estimate
through L in 380.

Consequently the assertion that (1) holds
for **every** sequence of these budgets
is equivalent to (G). This quantifier
allows growth rates tending to the upper
end of the range. We draw no converse
from a single fixed exponent α.

## Finite checks before scoring

Test the walk argument on four small
graphs. These are checks of the geometry,
counting and weights. They say nothing
about the presence or absence of real
zeros in (G).

Use the primes 7,11,13,17 in this order.
Set Q=7·11·13·17=17017, B=6,
h=1/(64BQ). Divide the circle of length
1/B into 64Q cells of width h. A vertex
is a cell m with center (m+1/2)h.
For a rational v=V/Q modulo one and
an integer offset b take

    m=(64BV+b) mod 64Q.

Use all indicated combinations in each
menu. Include 0 with offset 0 in all.

| Menu | Fractions v | Offsets b | Vertices |
|---|---|---|---:|
| 1 | 0 and each k/p with 1≤k<p for any one prime | 0 | 45 |
| 2 | Sums of any subset of the four 1/p | 0 | 16 |
| 3 | Five partial sums of the four 1/p, starting at 0 | −4 through 4 | 45 |
| 4 | k/77 for 0≤k<77 | 0 | 77 |

Take every nonzero shift w=a/Q modulo
one. Join centers as above using distance
**at most** 4h. Distinct shifts are 64h
apart or more since B is coprime to Q.
Thus an edge exists precisely between
different fractions with offsets differing
by at most four. The label is the difference
of fractions in traversal order. Among
other cases menu 3 tests edges crossing
cell zero and equality in the distance
test. Every reduced shift denominator
r is squarefree.

### Orient the edges

Use both the raw weight 1/φ(r) and its
square g(w). Repeatedly remove the
vertex with least remaining **squared**
degree (sum of squared weights), breaking
ties toward the smallest m. Direct its
remaining edges outward.

In `weights.csv` give four rows ordered
by menu number. Record menu, vertices,
undirected edges, largest number A of
neighbors for one vertex and one oriented
shift, first removed cell, maximum incident
raw and squared sums in the original
graph, maximum outgoing squared sum
after directing, then the number of dead
ends defined below.

Require the last two maxima to obey

    outgoing squared ≤ incident squared ≤ incident raw.

Require A=9 in menu 3 and A=1 elsewhere.
Predict the following.

* In menu 1 the maximum raw sum exceeds
  one and the maximum outgoing squared
  sum stays below 1/4.
* In menu 2 the maximum outgoing squared
  sum is at most 1/4.
* In menu 3 it is strictly below the
  maximum incident squared sum.
* In menu 4 it exceeds 1/4.

### Follow all allowed walks

Start at cell zero, with product R=1.
Use the full graph before orientation.
When taking an edge of denominator r,
reject it if D⁴≥r, where D=gcd(r,R).
Otherwise multiply R by r. Stop on
first reaching R≥256. This takes at
most three edges since each r≥7. An
unfinished walk with no permitted next
edge is a dead end. Count each such
walk once. Only walks that reach the
threshold count as completed.

In `paths.csv` give 549 rows by menu,
length j from 1 to 3, then endpoint m
in increasing order, even if no walks
complete there. Record these three fields,
then

* the number of completed walks,
* how many repeated at least one prime
  in the traversed denominators,
* how many lost at least one prime from
  their union in the summed shift,
* the number of distinct ordered shift
  lists among those walks,
* their total weight (sum over walks
  of products of squared edge weights),
* the unrestricted product convolution
  C at v for this endpoint and length.

Require each completed walk to have
sum v modulo one and endpoint displacement
within 4jh of v modulo 1/B. The sum is
unique even across lengths since 24h<64h.
Require its reduced denominator r_* to
obey r_*²≥R. The multiplicity of one
ordered list over all endpoints of length
j must be at most A^j. The weight at
each endpoint and length must be at
most A^j C.

Use the local functions g_p above with
all four primes. Let a_p be the digit
of v at p, so v=Σ a_p/p modulo one.
C is the product of g_p^{*j}(a_p).
The driver uses the exact formula

    g_p^{*j}(a) =
      [(p/(p−1))^j + u (1−1/(p−1)²)^j]/p,

where u=p−1 at zero and −1 otherwise.
Indeed the local function has total
p/(p−1), and its sum against every
nonconstant character is 1−1/(p−1)².
Take jth powers and invert.

Predict no completed walks in menus 1
and 4, at least one repetition and one
cancellation among completions in menu
2, and more than one completed walk
with the same ordered list to the same
endpoint in menu 3.

### Independent calculations

Use standard Python integers and reduced
fractions throughout, with integers for
denominator one. No input lists or random
choices. The driver builds edges by nearest
multiples of 64 in the measured center
differences in cell units. It recomputes
degrees at each deletion and follows walks
forward, pruning on rejection or completion.

The checker builds the four-digit tuples
and offset differences directly. It updates
degrees after deletion, enumerates candidate
walks by endpoint and length, and sums
the digit weights by listing all p^j
ordered tuples. Check every field, header
and row order. Mark failures of numerical
controls or replay as unresolved, and
retain all forecast misses, including
ties on strict comparisons.

Even the largest menu has fewer than
half a million candidate walks through
length three from cell zero. Each local
sum needs at most 17³ tuples per prime
and length for all digits together. Aim
for seconds per program on one CPU.
