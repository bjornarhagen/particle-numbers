# 341 · How many times should we look?

[334](../334-rate/) gave the order of the accuracy gain
from a fixed number of noisy angles. [337](../337-second/)
showed how feedback changes the leading constant with
two readings. If the budget grows, can feedback change
the **order** of the gain?

## Predictions

Keep the two lists and observer of 334. Toss a fair coin,
then draw n uniformly from the primes or uniformly from
the screened composites in [N,2N). The screen removes
multiples of each prime through z=⌊√(10 log₂ N)⌋. Give
the observer both lists, an independent private seed,
and the index of the block containing n in the
[partition of 331](../331-waits/PLAN.md#what-the-camera-knows).

Each reading is an angle modulo one, with independent
uniform error on I=[−L/2,L/2], for **fixed** 0<L<1.
The ideal angle can be any polynomial of fixed bounded
degree ≥1 in n, with unrestricted real coefficients,
or the movie angle

    n x − t 2R(√(R²+n²)−R),    R>0,    |t|≤N^a

at any position x with any fixed a≥0. Settings and
decisions are measurable. Fixed settings may use the
lists, seed and block. Feedback also allows previous
reports. Either rule may stop early. No extra information.

Let m be the maximum number of readings, with

    1 ≤ m ≤ C log z

for **any fixed C**, with natural logs unless indicated.
Write TV for the largest probability gap between the lists
over events in the entire history. With equal priors the
best accuracy is 1/2 + TV/2. Predict the following orders
for the supremum TV, uniform in this range.

| Settings | Order | Lower bound for m tending to infinity |
| --- | --- | --- |
| With feedback | m/z | (1−L−o(1)) m/z |
| Fixed | m/(z log(2m)) | (log(1/L)−o(1)) m/(z log m) |

Constants may depend on L,C,a and the degree bound.
The two lower constants are **not** claimed optimal for
angles. We also predict sharp constants for a separate
toy model where each reading returns just a yes or no
about one of several independent hidden bits.

In particular, even with feedback a fixed positive
advantage over chance requires expected cost divided
by log z to tend to infinity. Otherwise on some sequence
cut off at C log z with sufficiently large fixed C.
By Markov's inequality the loss in accuracy is at most
the chance of exceeding the cutoff, smaller than half
the specified advantage. This would contradict the cap
bound. Here cost is averaged over both lists and all
randomness.

## Lower bounds from repeated readings

For bounded m just use the
[one-angle result](../334-rate/PLAN.md#one-missing-residue).
Now let m tend to infinity. Take the next g≤m primes
p above z. Uniformly these are (1+o(1))z by the
[prime estimate of 331](../331-waits/PLAN.md#which-terms-survive-the-subtraction).
Indeed every fixed interval (z,(1+c)z) with c>0
eventually contains far more than C log z primes.

No prime on our list is a multiple of one of these p.
For the screened composites, the chance of at least
one such multiple is

    (1+o(1)) g/z.                                            (1)

First keep all counts passing the screen, including
primes. Over complete periods, divisibility by each
target p is independent of passing the screen, and
any two targets are independent. The periods for such
pairs are ≤z! (2z)²=N^o(1). Here N^o(1) means bounded
eventually by N to any fixed positive power. The
screen alone keeps at least 1/z of a period by
multiplying (1−1/j) for all j=2,…,z. Counting the
incomplete period thus adds only N^(−1+o(1)) to each
probability. Sum singles and bound the overcount by
pairs, of order O(g²/z²). Finally remove the primes.
As in 334 the prime fraction among passing counts is
O(z/log N)=o(1). This proves (1).

For a chosen p, look at time zero at a fresh random
position j/p, j uniform on 0,…,p−1. Keep just the
answer to “Did the angle land in I?” A multiple of p
always gives yes. Otherwise the ideal angle is uniform
on the p-point grid. The yes probability is

    α_p = [1 + 2 Σ_{r=1}^{⌊pL⌋} (1−r/(pL))] / p
        = L + O(1/p).                                       (2)

Indeed the overlap of two arcs of length L is the sum
of their linear overlaps over whole-turn shifts.
Average those overlaps divided by L over the grid.
Alternatively, after any fixed error, I contains
pL+O(1) grid points. These random draws are independent
given n. All counts having no target multiple give
the same answer law. This lets us compare probabilities
of a decision directly, even if the false alarm rate
exceeds g/z.

**Fixed.** Take k=⌈log m / log(1/L)⌉ readings on each of
g=⌊m/k⌋ targets. Say composite if any group gives all
yes. Given a target multiple, this is certain. Otherwise
it happens with probability at most

    g max_p α_p^k = O(1/log m),

since k=o(z). Multiply the resulting probability gap
of 1−o(1) by (1).

**Feedback.** For any fixed 0<η<1−L take

    g=⌊(1−L−η)m⌋,      k=⌈2 log m / log(1/L)⌉.

Stay on a target until the first no. Then move to the
next. Say composite on k yes answers at any one target.
Say prime if the targets or readings run out first.
With no target multiple, the chance of saying composite
is at most g max_p α_p^k=o(1). Otherwise consider the
first target dividing n. Its predecessors would take at
most a sum of g−1 independent geometric waiting times
up to and including the first no, unless we already
say composite. This sum has mean at most
(g−1)/(1−L−o(1)) and variance O_L(g) by (2).
With probability tending to one there are at least
k readings left, by Chebyshev's inequality since
k=o(m). Thus we say composite with probability 1−o(1).
Apply (1) and let η decrease to zero for the lower
constant.

## Preparing both upper bounds

We extend the [argument of 334](../334-rate/PLAN.md#keep-the-whole-likelihood-bounded).
There are three obstacles when m grows.

1. Counting all frequencies separately after smoothing
   would give more terms than the arithmetic comparison
   can afford.
2. Multiplying m periods of size N^o(1) need not give
   N^o(1).
3. The maximum density of the noise grows exponentially
   with m.

We will control the **sum of absolute coefficients**,
give a more precise bound on the periods, and use a
one-sided comparison that keeps the density itself.

### Approximate the joint noise with few large coefficients

Pad early stops to m readings. For a fixed list use
the remaining settings decided before any reports.
For feedback take arbitrary fixed settings after stopping.
Giving all the reports can only help. Fix a
block X<n≤X+H and a seed. Replace each movie setting on
this block by the [polynomial of 331](../331-waits/PLAN.md#make-the-frequency-polynomial-within-each-block).
Let d≥1 bound all degrees. The TV cost is O(m N^(−1/4)/L)
by telescoping conditional densities, uniform even with
feedback.

For any **joint** noise law independent of the input
and seed, the report vector at a fixed n and seed is
a deterministic function of the noise vector. For a
density J on the m circles its report density at y is

    J(y−P(n−X)),                                             (3)

where P is the vector of phase polynomials determined
by this path. Indeed adding each phase depends only on
previous reports and preserves length in that coordinate.
Successive changes of variable starting with the last
coordinate prove the formula. Thus changing the joint
noise law costs at most its TV change for the history.

A uniform error on I can be drawn as a mixture with
levels j≥1 of probabilities 2^(−j). Interpolate the
indicator of I linearly from the mesh of spacing
h=L 2^(−j) on I with values zero at the two endpoints.
Extend by zero outside. From level zero to one we add
a triangle of height one centered at zero. At each
higher level add two triangles of height 1/2 centered
at the new points closest to the endpoints. Each
triangle has base 2h. The total mass **added** at
level j is h, and the interpolants increase to the
indicator almost everywhere. Divide by L to get the
mixture.

Conditioned on j the law is a mixture of translates
of a convolution of two uniform boxes of width h.
The sum of absolute Fourier coefficients is at most
1/h by Parseval for the normalized box, since
convolution squares the coefficients. For independent
levels j₁,…,j_m keep only vectors satisfying

    Σ j_i ≤ T = ⌈C′ log z⌉.

Take C′ fixed and large enough depending on C that
the discarded probability is O(z^(−4)). Indeed
E[(√2)^j]=1/(√2−1), so Markov gives the bound
(√2−1)^(−m) 2^(−T/2). Normalize the kept mixture.
Its density is bounded by 2 L^(−m), and its absolute
Fourier sum is ≤2^T L^(−m), hence ≤z^D for some fixed D.

Finally convolve in each coordinate with the
[nonnegative kernel of 334](../334-rate/PLAN.md#keep-the-whole-likelihood-bounded)
of order K=z⁴. This retains both bounds and leaves
only frequencies h with each |h_i|<K. The total TV
cost relative to the original joint noise is at most

    O(m log K/(K L)) + O(z^(−4)) = o(1/z).

For this estimate compare first with the original
independent boxes convolved with those kernels, then
use contraction of TV under convolution for the
discarded probability. Use J for the resulting density.

### A period bound that survives multiplication

On the block use the normalized screen weights of 334,

    g_p(n) = 0 if p divides n, otherwise p/(p−1),
    W = ∏_{p≤z} g_p,    W* = ∏_{p<Y} g_p,    Y=exp((log X)^(1/10)).

Let U be either weight. Write U_q for its factors at
primes dividing q. We use
[the periodic comparison (1) of 334](../334-rate/PLAN.md#a-periodic-part-and-a-slowly-changing-part).
For any q=N^o(1), any q-periodic b and any f of
variation at most N^o(1) over the block, each bounded
by one in absolute value,

    E_block U(n) b(n) f(n)
      = (E_{v mod q} U_q(v)b(v)) (E_block f(n))
        + O_A((log N)^(−A))                                  (4)

for every fixed A.

Put B=D+5. For a frequency in the kernel range call
it significant if for at least one of the two weights

    |E_block U(n) e(h·P(n−X))| > z^(−B),    e(t)=exp(2πit).

We claim the representation from
[334](../334-rate/PLAN.md#apply-this-to-either-screen)
can be taken with the quantitative bounds

    h·P(u) = A_h(u)/q_h + F_h(u),
    q_h ≤ exp(O(√log N)),
    |coefficient of u^j in F_h| ≤ H^(−j) exp(O(√log N))   (j≥1).

Here A_h has integer coefficients and constant zero,
reduced together with q_h. The bounded-degree proof
in 334 needs just one change to yield these estimates.

Write R for a positive bound exp(O(√log N)) whose
constant may change a bounded number of times. The
inclusion-exclusion approximation in (4), through
order b₀=⌊(log N)^(2/5)⌋, has total absolute coefficients
≤Y(b₀+1)Y^b₀≤R, steps ≤R, and mean absolute error
o(z^(−B)). Thus some progression in the block has an
unweighted exponential sum of magnitude at least H/R,
with length at least H/R.

On an interval of length V≥H/R and normalized sum
of magnitude ≥1/R the difference argument of
[334](../334-rate/PLAN.md#proof-by-differences) gives,
for degree d>1 and leading coefficient α, at least
V^(d−1)/R nonzero-product tuples with

    ‖d! α r‖ ≤ R/V,     r=|h₁…h_{d−1}| ≤ V^(d−1).

Here the h_i are differencing steps and ‖·‖ means
distance to an integer. We need **distinct** products.
Replace the worst multiplicity estimate by a second
moment. For positive integer t let τ_t(r) count ordered
factorizations into t positive integers. For x≥1,

    Σ_{r≤x} τ_t(r)² ≤ Σ_{r≤x} τ_{t²}(r)
                      ≤ x(1+log x)^(t²−1).

At each prime, the two distributions of the exponent
over t factors give row and column sums of a t by t
nonnegative integer table. Such a table exists by
matching a list of row indices to a list of column
indices with those multiplicities. The table determines
both distributions, proving the pointwise inequality.
For the last bound sum the first t²−1 factors using
harmonic sums and bound the number of last factors
by x divided by their product.

Cauchy–Schwarz, allowing 2^(d−1) sign choices, now
gives at least V^(d−1)/R distinct r. To spell out how
the losses propagate, put X₀=V^(d−1), let M₀ count
the distinct good r and put η=R/V. Two differ by
v≤X₀/(M₀−1)≤R. Write γ=‖v d! α‖≤2η. If γ>0 the
count along a progression of step v, as in 334, gives

    M₀/v ≤ (2+X₀γ/v)(1+2η/γ).

Every term except 4η/γ is o(M₀/v). Thus γ≤R V^(−d),
also true if γ=0. The leading coefficient has denominator
d!v≤R up to error R V^(−d). Split into progressions
of that step to freeze the rational term. Its remainder
has exponential variation ≤R, so summation by parts
on a progression with large sum gives a prefix whose
lower-degree sum has magnitude ≥V/R. Repeat with
degree decreased by one. At degree one use the
geometric sum bound directly. All substitutions back
from the progression index i to (u−s)/q with |s|≤q≤R
cost at most fixed powers of R in the denominator
and scaled coefficient errors, by the binomial formula.
This includes the initial progression of multiples.
Degree is fixed, proving the quantitative claim.

By (4) the complete weighted exponential mean of
A_h/q_h must have absolute value at least z^(−B)/2.
As in [334](../334-rate/PLAN.md#apply-this-to-either-screen),
it factors over prime powers dividing q_h, each factor
of magnitude at most one. At a prime p>z the local
factor is ≤p^(−c) for c=2^(−d), for sufficiently
large N. Indeed at exponent one use differences over
the field. At higher powers sum first over shifts in
the highest digit, requiring the derivative to vanish
modulo p. The reduced numerator has some nonconstant
coefficient prime to p, and p>d. This works with
either allowed residue law. Thus only O_{B,d}(1)
distinct primes above z divide q_h.

### Compare the densities before integrating

Choose linearly independent significant h₁,…,h_r
spanning the significant vectors, with r≤m. Project
J onto the integer frequencies in their real span S,
calling the result J₀. It still integrates to one
and is nonnegative, with the same upper bound 2L^(−m).
Indeed average translates of J along the perpendicular
space as in 334. This keeps the coefficients in S and
kills all others. In each weighted block mean of (3)
the lost terms sum in magnitude to at most
z^D z^(−B)=z^(−5).

Write P=P₀+F. As in
[334](../334-rate/PLAN.md#a-common-denominator-for-the-retained-frequencies),
solve h_i·P₀=A_{h_i}/q_{h_i} on r independent columns
and set the other coordinates to zero. With determinant
Δ on these columns, P₀ has common denominator

    Q = |Δ| ∏ q_{h_i} ≤ m! K^m exp(O(m√log N)) = N^o(1).

For r=0 take P₀=0, Q=1. Only O(m) distinct primes
above z divide Q. For Δ this uses log |Δ|=O(m log z).
For any retained h its coordinates in the h_i basis
are bounded by m! K^m by the same determinant estimate.
Thus e(h·F) has variation at most N^o(1). This argument
requires **no** such bound on individual F coordinates.

Apply (4) to each retained coefficient with A large
enough for the absolute sum z^D. For both U we get

    E_block U(n) J(y−P(n−X))
      = E_block E_{v mod Q} U_Q(v) J₀(y−P₀(v−X)−F(n−X))
        + O(z^(−4)).                                         (5)

The bounds are uniform in the block, seed and report
vector. For feedback, the choices in (5) can depend on
the report vector.

Call a prime active if it divides Q and z<p<Y. Passing
from W_Q to W*_Q conditions on avoiding zero modulo
each active prime. Their number is O(m). Consequently

    W*_Q ≤ W_Q ∏_{active p} (1−1/p)^(−1)
         ≤ (1+O(m/z)) W_Q.

Multiply by the **nonnegative** density in (5). Write
f_U(y) for its left side. This proves pointwise

    f_{W*}(y) ≤ (1+O(m/z)) f_W(y) + O(z^(−4)).                 (6)

No measurable choice of basis across paths is needed.
Integrate the positive part of the difference. The
integral of f_W is the block mean of W by (3), hence
1+O(z^(−4)). The report domain has volume one. We get
O(m/z) directly without paying a factor of L^(−m).

### Transfer to the actual populations

The arithmetic transfer is the same for both upper
bounds. As [in 331](../331-waits/PLAN.md#why-the-two-screens-can-be-compared),
[Matomäki, Shao, Tao and Teräväinen, Theorem 1.1(ii)
and (1.1)](https://arxiv.org/pdf/2204.03754#page=3)
allow replacing W* by the von Mangoldt weight Λ
with error O_A((log N)^(−A)) in each block mean
against a polynomial harmonic of fixed degree, uniform
in all coefficients. Use it on the left of (5), summing
with cost at most z^D and choosing A sufficiently large
that the error is O(z^(−4)). This uses the original J
of (3) **after** the noise approximation.

Integrate over y and the seed, and give each block
weight H/N. These weights sum to one. Normalization
costs O(z^(−4)) by (4) and the same theorem on the
constant harmonic. Removing higher prime powers costs
O(N^(−1/2) log² N). Removing the remaining log weights
costs O(1/log N)=O(z^(−2)) in TV, as in 334. The
normalized W law is uniform on all passing counts.
Removing its prime component multiplies TV from primes
by 1+o(1). Undoing both the noise approximation and the
phase approximation costs o(1/z). This proves the
upper bound with feedback.

## Why fixed settings lose a logarithm

For bounded m (6) already suffices. Let m tend to
infinity. The key advantage for this proof is that
in (5) we can now use **one** projection and denominator
throughout the entire report space of the given block
and seed. We will use this twice.

* All active primes together have only O(m) units of
  information available to make the history density
  uneven. Very high likelihood ratios spend at least
  order log m of that budget per unit mass.
* After cutting off such ratios, the remaining changes
  mostly cancel when summed. We must justify this even
  for prime powers and overlapping effects on the same
  angle.

### Independent shifts

Write P₀=A/Q with integer vector polynomial A of
constant zero. By the Chinese remainder theorem
P₀(v−X) modulo one is a sum of independent random
vectors, one for each prime power exactly dividing Q.
At p^b the vector is

    u A(v_p−X)/p^b  modulo one,

where u is a unit modulo p^b and v_p has the local
residue law modulo p^b. Let f₀ be the density obtained
from J₀ by adding independent shifts from F and all
**inactive** primes. It has mass one and is bounded
by M=2 L^(−m). Label the s=O(m) active primes p_i.
Write K_i for averaging translates of a density by the
vector above for uniform v_p and K_i⁰ for doing this
conditional on p_i dividing v_p. All these operators
commute and contract L¹. Define

    f = ∏ K_i f₀,     g_i = ∏_{j≠i} K_j f₀,     w_i = K_i⁰ g_i.

Then f is the W density on the right of (5), before
the O(z^(−4)) error. The W* density f* there uses
K_i+(K_i−K_i⁰)/(p_i−1) instead of K_i. Consequently

    f*−f = Σ_i (f−w_i)/(p_i−1) + O_{L¹}(m²/z²).               (7)

Indeed the omitted products have L¹ sum bounded by
Σ_{r≥2} binom(s,r)(2/z)^r. We must save a logarithm
when adding the displayed first-order changes.

### How much can one shift change?

Let H_i be the finite additive subgroup generated by
all shifts in K_i. Write A_i for averaging over that
subgroup. It is a self-adjoint projection and commutes
with every translation. Put

    h_i = A_i g_i = A_i f = A_i w_i.

In L² on the report torus we have

    ‖(K_i−A_i)r‖₂ ≤ δ ‖r‖₂,     δ=z^(−c),     c=2^(−d).       (8)

Indeed for any integer harmonic the two averages agree
if it is trivial on H_i. Otherwise A_i kills the harmonic
and K_i has multiplier of magnitude at most δ. In the
local scalar polynomial cancel common powers of p_i in
the numerator and denominator. The degree is at most d.
At least one nonconstant coefficient survives modulo p_i,
since A has zero constant before translation and the
harmonic was nontrivial. Use the complete-mean bound
above. This holds for **all** integer harmonics, so
Parseval gives (8). The same estimate holds in the
weighted L² norm with density h_i, since multiplication
by √h_i commutes with K_i and A_i.

For a density r define Ent(r)=∫r log r, using 0 log 0=0.
Write D(r‖t)=∫r log(r/t) for relative entropy. When
A_i r=h_i we have

    D(r‖h_i)=Ent(r)−Ent(h_i) ≥ 0,

by invariance of log h_i where positive and convexity.
Here r vanishes wherever h_i does. All our densities
are bounded by M.

The entropy drop d_i(r)=Ent(r)−Ent(K_i r) is nonnegative
and cannot increase after applying another convolution.
Indeed it is the average of D(r_v‖K_i r) over the
translations r_v making up K_i r. Convolving both
arguments only decreases D, by joint convexity of
x log(x/y) and invariance under a common shift.
This convexity follows from the convexity of u log u
applied with weights proportional to y, including
zeros by limits. Thus in any order of the active
primes,

    Σ_i d_i(g_i) ≤ Ent(f₀)−Ent(f) ≤ log M=O(m).

Indeed compare d_i(g_i) to the drop with just its
predecessors already applied. To control D(g_i‖h_i),
repeat K_i a fixed number a₀ of times. Since M is
at most a fixed power of z we can take a₀ large
enough that

    ‖K_i^a₀ g_i − h_i‖₂ ≤ δ^a₀ √M ≤ z^(−3),

by (8) and the fact that ‖g_i‖₂≤√M. This implies
Ent(K_i^a₀ g_i)−Ent(h_i)=o(1) uniformly. For x,y
between zero and M use

    |x log x−y log y| ≤ (1+log M)|x−y| + 2√|x−y|,

by integrating the derivative and bounding the
integral of −log u on the part below one by the
integral starting at zero. Each successive entropy
drop under K_i is at most d_i(g_i). Also applying
K_i⁰ only decreases entropy. Summing proves

    Σ_i D(w_i‖h_i) ≤ Σ_i D(g_i‖h_i) = O(m).                   (9)

### Approximate invariance of the common density

For any two densities r,h with r vanishing where h
does, the r mass on r>Zh, Z>1, is at most

    [D(r‖h)+1/e]/log Z,                                      (10)

where e=exp(1). Indeed the negative contribution to
D is at worst −1/e by u log u≥−1/e. Put Z=z^c and
clip the ratio g_i/h_i at Z, using zero on h_i=0.
Write the result as v. Its L² norm under h_i is
≤√Z since ∫v h_i≤1. Writing δ_i=‖f−h_i‖₁ gives

    δ_i ≤ δ√Z + 2[D(g_i‖h_i)+1/e]/log Z.

This applies (8) under h_i to v and pays the discarded
mass once for each of K_i and A_i. Therefore

    Σ_i δ_i = O(m/log z).                                    (11)

For each j redo this argument with K_j⁰ f₀ as the
starting density, leaving out the j-th operator.
That density has the same bound M, and w_j now plays
the role of f. Thus

    e_ij=‖w_j−A_i w_j‖₁,       Σ_{i≠j} e_ij = O(m²/log z),     (12)

where the last sum is over all ordered pairs.

### Cancellation after clipping

Now put T=m^(1/4). Define

    r_i = min(w_i/h_i, T),     u_i = r_i − A_i r_i,
    b_i = min(w_i, T h_i).

Again take zero on h_i=0. Then |u_i|≤T, A_i u_i=0
and h_i u_i=(1−A_i)b_i. By (9) and (10),

    Σ_i ‖(w_i−h_i) − h_i u_i‖₁ ≤ 2 Σ_i ‖w_i−b_i‖₁
                                  = O(m/log m).

Replacing h_i by f in the two terms on the left
costs at most (1+T)Σ δ_i=O(m^(1/4)), since m≤C log z.
It remains to bound ‖Σ_i λ_i u_i‖ in L² under f for
λ_i=z/(p_i−1)≤1. Its square has diagonal contribution
at most s T². For i≠j,

    |∫ f u_i u_j|
      ≤ T ‖f u_j − A_i(f u_j)‖₁
      ≤ 2T² δ_j + 4T(e_ij + T δ_i).                          (13)

Indeed use A_i u_i=0 and self-adjointness. Replace f
by h_j paying at most 2T² δ_j. Then h_j u_j=(1−A_j)b_j.
Replace b_j by the A_i-invariant function
min(A_i w_j,T A_i h_j). The replacement costs at most
e_ij+Tδ_i in L¹ by (12) and
‖h_j−A_i h_j‖₁≤δ_i, since h_j=A_j f. Applying both
1−A_j and 1−A_i costs at most the factor four and
kills the replacement by commutation. This proves (13).

Summing (13) and the diagonal bound gives

    O(m T² + m² T²/log z) = O(m^(3/2))

for the square. The norm itself is O(m^(3/4)), which
is o(m/log m). This also bounds ∫ f |Σ λ_i u_i|.
Combining the clipping error and the cancellation
bound with (7) gives

    ‖f*−f‖₁ = O(m/(z log m)).

The remainder in (7) is smaller since m≤C log z.
Apply (5) and the same transfer to the actual
populations as before. This finishes both upper bounds.

## Separate toy model with yes or no answers

All that follows concerns a simpler experiment. It
isolates the gain from abandoning a target immediately
after a no. The observer **only** chooses which target
to read and sees a binary reply. There are no angular
reports, positions, actual lists or block indices.

Take m independent targets and a parameter p, writing
β=1/p. Under the first label every target is ordinary.
Under the second each target independently has chance
β to be special, fixed for the entire experiment.
Each time an ordinary target is read, it says yes with
probability α=α_p from (2), independently. A special
target always says yes. This is the response law of
one randomly positioned look in our lower bounds,
after discarding the position and the rest of the
angle. We give all targets the **same** parameters
deliberately. Allow m readings total.

For any strategy, let f be the number of distinct
targets that have given a no. Let k₁,…,k_r be the
positive numbers of answers at the remaining targets
read so far. Under the second label divided by the
first, the likelihood ratio for this history is

    Λ = (1−β)^f ∏_{i=1}^r (1−β + β α^(−k_i)).                 (14)

Each failed target is certainly ordinary, and each
unfailed one has only yes answers. Conditional on any
private seed, the chosen settings add no factors to
the likelihood of this path. Hence TV is the expectation
of (1−Λ)₊ under the first label.

### Exact feedback policy for the toy model

We predict that staying on a target until the first no,
then taking a fresh one, attains the **finite** optimum
for every integer p>1 with 0<α<1. We prove it by an
interchange of readings. Throughout the proof use the
ordinary label for probabilities and maximize the
expected final payoff (1−Λ)₊. A failed target gives
just independent ordinary coins, so we may always skip
it. The padding argument appears in the checks below.

Count a fresh target as an unfailed target of length
zero. Put b_k=1−β+β α^(−k). Given the current likelihood
ratio, reading an unfailed target of length k multiplies
that ratio by

    (1−β)/b_k      on no,      b_{k+1}/b_k      on yes.

The first multiplier decreases with k. The second
increases since the weighted mean with probabilities
1−α and α is always one. For one remaining reading,
the largest k is therefore optimal. Indeed the payoff
is convex in the final ratio, and the chord on a larger
interval bounds the payoff at both endpoints of any
nested interval. The expectation of the chord uses
only the mean.

Induct on the remaining number t of readings. We claim
that in **every state** an optimal rule can always read
an unfailed target of greatest length next, breaking ties
arbitrarily. Ties are symmetric by relabeling. Let A be
such a longest target and consider starting with a
strictly shorter B. By induction we can choose an optimal
continuation after either answer. It can begin by reading
A until the first no or exhaustion, since even a yes at B
leaves A at least tied for longest.

Move the first reading of B to immediately **after** this
run of at most t−1 readings of A. The run length depends
only on A's answers. Under the first label, the reading
of B is independent of them. If A gives a no, read B
next, then follow the former continuation for exactly
those answers in their original order. This gives the
same state and likelihood ratio by (14), even if A's no
was on its (t−1)-st reading and only B remains to be
read. If A gives t−1 yes answers, replace the last
reading of B by A. The one-step comparison proves this
cannot decrease the expected payoff. Thus we can begin
with A without loss. Induction then gives an optimal
continuation at each step, proving the claim. Starting
with all targets fresh gives the stated policy.

### Sharp constants for this toy model only

Suppose p,m both tend to infinity with m=O(log p).
Then α→L. Predict the best TV is asymptotic to

    (1−L) m/p                  with feedback,
    log(1/L) m/(p log m)       with fixed settings.

**Feedback.** By (14), (1−Λ)₊≤βf. Each no can fail
at most one target, so TV≤β m(1−α). For a lower bound
always stay on the current target until the first no,
then try a fresh one. At the cap, f counts every no
and there is at most one unfailed target, with final
yes streak R (take zero if none). The loss of (1−Λ)₊
from β f is at most

    β² m²/2 + β min(m, α^(−R)).

Indeed 1−(1−β)^f≥β f−β² f(f−1)/2, and the remaining
factor in (14) costs at most β α^(−R). The loss also
cannot exceed βm. Under the first label Pr(R≥r)=α^r,
so the expectation of the minimum is O_L(log(2m)).
Sum the terms up to ⌈log m / log(1/α)⌉ with bound one
each, and use the tail probability for the rest.
This proves the first constant. At finite m, this
simple policy need not attain the upper bound.

**Fixed.** The lower bound follows by the equal groups
used for the angle lower bound. Having at least one
special among the g selected targets has probability
1−(1−β)^g∼g/p. Otherwise the false alarm probability
is the same as under the first label, and tends to
zero.

Fix 0<η<1. For an upper bound split a fixed list into
groups according to the chosen target. At most
m log(1/α)/[(1−η) log m] groups have size at least
(1−η)log m / log(1/α). Each such group costs at most
β in TV by conditioning on an ordinary target.
For smaller groups use independence. Under the first
label the likelihood ratio factor in (14) for a group
of size k has mean one and second moment
1+β²(α^(−k)−1). Their product has variance at most

    (1+β² m^(1−η))^m − 1 = O(β² m^(2−η)).

Cauchy–Schwarz bounds the TV from the short groups
by O(β m^(1−η/2))=o(βm/log m). Total TV is bounded
by the sum for the two independent parts by telescoping.
Let η decrease to zero. This proves the second constant
for the toy model.

## Finite checks before scoring

Use standard Python with exact fractions and integers
in `budget.py` and independently in `check.py`. No inputs,
pilots or simulations. Test the binary toy model with

    p = 11, 31, 101,    L = 1/4, 1/2, 3/4,
    m = 1, 2, 4, 8, 12.

For the driver calculate α by (2). For the checker
sum exact overlaps of I with each shifted copy on
the p-point grid, allowing wrap. Require L≤α<1 and
α−L≤1/(4p²L), since (2) simplifies to
α=L+{pL}(1−{pL})/(p² L), with braces denoting the
fractional part. In all comparisons optimize the final
decision, including for the simple policies.

### Choose one target at a time

We can restrict to deterministic policies with exactly
m readings and never read a failed target. Indeed we
may draw all private coins in advance and take the
best seed. A failed target would give just an independent
ordinary coin under either label. Simulate that coin
privately and defer its unused slot to the end.
Fill all remaining slots after the decision with
ignored readings on fresh targets. There is always
a fresh target when needed, since before the last
reading fewer than m targets have been read.

Compute the optimal TV by backward recursion under
the first label. The state is the remaining budget,
the number f of failures and the sorted positive
lengths k_i. At the end use (1−Λ)₊ from (14).
Otherwise try one fresh target and one representative
of each distinct positive length. Take the maximum
over these choices of the average of the two child
values with weights α and 1−α. The likelihood ratio
and the available transitions are determined by the
state. Cache the answers. Also compute the value for
the simple policy that stays until failure.

The checker instead minimizes shared probability
mass, using multiplicities of surviving lengths.
For α=u/D and v=D−u, each terminal path has probability
numerators

    p^m u^(m−f) v^f,
    p^(m−f−r) (p−1)^f u^(m−f−Σ k_i) v^f
        × ∏_{i=1}^r [D^k_i + (p−1)u^k_i]

over common denominator (p D)^m. Indeed a failed target
had ordinary answers and one no, and each unfailed
target of length k_i contributes the mixture probability
of k_i yes answers. Take the lesser numerator at each
leaf and minimize the **sum** of child overlaps at
each choice. Subtract the resulting overlap fraction
from one. Check the simple policy independently by
summing over f and the length R of the final streak
with multiplicity binom(m−R−1,f−1) for f≥1, and
the single all-yes path when f=0.

In `adaptive.csv` save p,L,m,α, the optimal TV, the
simple policy TV and the upper bound βm(1−α).
Require the two TVs to agree for m=1 and to lie in
order below or at the bound for all budgets. Test the
prediction that **staying until the first no is optimal**
at every tested combination, scoring each separately.

### Choose a fixed list

Enumerate every partition of m into positive group
sizes in nondecreasing order. Test groups of equal
or adjacent sizes as a separate restricted family.
This includes the single group and m singletons.
A group of k readings succeeds if every answer is
yes, with probabilities α^k and β+(1−β)α^k.
This binary outcome per group retains the entire
likelihood ratio by (14).

The driver combines groups of the same length using
binomial probabilities. Sum positive differences for
the joint outcomes. The checker instead enumerates
success masks on individual groups and sums the
lesser probabilities of the two laws using integers.
For example the second law contributes D^k+(p−1)u^k
for a success and (p−1)(D^k−u^k) for a failure with
denominator p D^k. Generate partitions independently
by group sizes in one implementation and multiplicities
in the other.

In `fixed.csv` save p,L,m, the optimal TV, the best
TV with sizes differing by at most one, and the TVs
for a single group and m singletons. Save the number
of maximizing partitions and the lexicographically
first one, joining group sizes by plus signs. Require
all TVs in [0,1], the expected weak inequalities by
menu inclusion, and the single-group value β(1−α^m).
The fixed optimum cannot beat the feedback optimum.
Require equality at m=1.

Predict a strict gain from feedback for every m≥4 on
this grid. Test separately at each m≥4 whether group
sizes differing by at most one can **always** attain
the fixed optimum, scoring each p,L,m individually.
To check where changing targets matters, at m=2
predict a strict feedback gain at L=1/4 but equality
at the other two widths for every p.

Compare all saved fields and counts. Keep every missed
guess separate. Disagreements leave affected comparisons
open. No finite check on this toy model establishes an
order or constant for angular reports.
