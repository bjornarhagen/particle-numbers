# 371 · Does waiting for the right frame help?

[365](../365-looks/) lets the camera move after
each launch reading. What if it can also choose
when to look? [327](../327-retune/) showed that
a finite-radius movie can display any preselected
list of answers if we allow an unrestricted wait.
Here we predict that even waiting **any fixed
power of the list scale** leaves the limiting
accuracy of 365 unchanged.

## Instruments and predictions

Use the experiment of [365](../365-looks/PLAN.md#two-instruments-and-their-budgets).
Choose prime or screened composite by a fair
coin, then n uniformly on that list in [N,2N).
The screen crosses out multiples of all primes
through z=⌊√(10 log₂ N)⌋. Other logs are natural.
Keep the same n through the observations.

One look reports the angle of a pure mode in
turns, modulo one, through either of the two
instruments below. Allow a fresh setting at
each step using N, both lists, all past reports
and an independent seed. All rules are measurable.
There are no hints or extra readings.

Use [the clocks of 305](../305-movies/PLAN.md#the-class-of-measurements)
with position x in laps and time t in scaled
cycles after removing the carrier.

* **Ideal movie.** Read nx−tn² at any x,t.
  In fact allow any real polynomial in n of
  degree at most a fixed D≥2.
* **Finite radius.** Read nx−tν(n,R) with

      ν(n,R)=2R(√(R²+n²)−R),    R>0,    |t|≤N^A,

  for any fixed A≥0. Allow a real polynomial of
  degree at most D in place of nx too. We can
  mix movies in a sequence of looks. A look
  uses at most one radius.

Set T=(log N)^α for fixed 0<α<1. Use either
up to exp(T) cuts on each look, identifying
open arcs and exact hits separately, or a real
report with fresh independent uniform error
of chosen half-width in [exp(−T),1/2]. Allow
arbitrary computation, preparation, exact
position and time control.

Allow a fixed number d≥1 of looks, or an upper
bound of at least one on the expected number
under each law. We also allow d growing with
d log(2d)=o(log log N) if at most a fixed number
of distinct radii occur along any path. Radii
may depend on the path and N and be arbitrarily
close. Fix all budget bounds before optimizing.

With [the real-zero gap of 362](../362-arcs/PLAN.md#two-versions-of-the-prime-estimate)
we predict the best balanced score tends to

    1/2          if α≤1/2,
    1−1/(4α)     if α>1/2.

With fixed d or bounded expectations, a common
o(log N) bound on the log of the cut count or
reciprocal noise gives the sharp general ceiling
of 75% in the limit superior. These sharp upper
bounds use (G) from the October 2026 preprints
of [Banks](https://arxiv.org/pdf/2610.15483v1#page=2)
and [Kerr](https://arxiv.org/pdf/2610.21099v1#page=1).
We have not independently verified those proofs.
Using the [older progression result](https://arxiv.org/pdf/2108.10878v2#page=1)
and other classical inputs as in 365 we get
the general ceiling of 87.5% without (G).
All lower bounds follow from one launch reading.

For the ideal movie, waiting any number of
whole cycles changes nothing. At finite radius
the [unrestricted construction of 327](../327-retune/PLAN.md#one-time-can-encode-an-entire-list)
uses a special fixed radius and a time selected
with all the labels known. In particular any
such one-look perfect program on these lists
with a fixed number of cuts or fixed positive
noise must eventually exceed **every** N^A,
even using the older bound. We impose no cost
on setting the clock in these upper bounds.

## A common form for the clocks

We extend the proof on one path in 365. Fix d
or the growing cap above. Truncation for bounded
mean count comes last. The essential new step
is an inverse estimate. If some combination of
angles has a large Fourier average, all its
rapidly varying terms must have almost canceled
or be close to rational polynomials.

Take an even integer k=2m>max(D,4(A+6)).
Use u=n/N, w=u²−1 and

    s=N²/(R²+N²),          c_j=binom(1/2,j),
    G_s(u)=[√(1+sw)−Σ_{j<m} c_j s^j w^j]/s^m,
    H_s(u)=[G_s(u)−G_1(u)]/(1−s).

These functions extend analytically in s
through both endpoints locally at every u>0,
by Taylor expansion. Since √(1+w)=u, G_1
is a polynomial of degree below k. Thus the
finite movie is exactly a polynomial in n of
degree below k plus a coefficient times H_s.
The coefficient is

    −2t R √(R²+N²) s^m (1−s),

of magnitude at most 2N^(A+2), since
R √(R²+N²)≤N²/s. We do not drop the remainder,
even for radii large enough to make it tiny.
An arbitrarily small phase change can affect
a reading on a cut.

### Keep nearly equal radii under control

Order the distinct parameters on one path as
s₁<⋯<s_l. There is a fixed bound on l. Use the
functions

    B_i(u)=H[s₁,…,s_i](u),          1≤i≤l,

the divided differences in s. Start with
H[s]=H_s. Subtract the difference omitting
the last node from that omitting the first
and divide by last minus first. These functions
extend continuously to ordered nodes in [0,1]
allowing repetitions, as do all u derivatives.
Indeed at a complete collision use the derivative
of order i−1 in s divided by (i−1)!. For distinct
nodes this derivative formula holds somewhere
between the extremes by subtracting the
interpolating polynomial and using Rolle's
theorem i−1 times. Its leading coefficient is
the divided difference, by the subtraction
recursion. This proves continuity at complete
collisions, and the recursion handles the rest.
The same argument works after u derivatives.

In the Newton interpolation formula

    H_{s_j} = Σ_{i≤j} B_i ∏_{r<i} (s_j−s_r)

each factor has magnitude at most one. Indeed
the next interpolation polynomial differs from
the previous one by its leading coefficient
times the monic product vanishing at the earlier
nodes. Thus all coefficients in this basis stay
bounded by the sum of the absolute input weights.

For every ordered set of nodes, including in the
limit, a combination g=Σ a_i B_i with max |a_i|=1
cannot be a polynomial in u of degree below k.
Here are the details.

1. At w=0 the Taylor expansion of H_s is

       −Σ_{j≥1} c_{m+j} (1+s+⋯+s^(j−1)) w^(m+j).

   The divided difference of order i−1 kills
   each displayed coefficient with j<i. At j=i
   it gives −c_{m+i} since the polynomial in s
   in parentheses is monic. This triangular
   system shows g is nonzero. Its coefficients
   through order m in w all vanish.
2. At positive infinity each B_i has a convergent
   Laurent expansion in u with finitely many
   positive powers. Its only possible **odd**
   positive power is u itself. For 0<s<1 expand
   √(1+s(u²−1)) as √s u times a power series in
   1/u² and include the subtracted polynomial
   in w and the linear term from G_1. The same
   holds for derivatives at s>0 including at one,
   where the divided difference uses derivatives
   of G. At zero the derivatives of G are
   polynomials in w by its series. The recursion
   and collision formula therefore give the claim.
3. A polynomial of degree below k with that
   property has form Q(w)+a u with deg Q<m.
   Its coefficient at w^m is a c_m, forcing
   a=0. The earlier coefficients then force
   Q=0, a contradiction.

We will also need

    g_v(u)=[g(vu)−g(u)]/(v−1),     1/2≤v≤2,
    g_1(u)=u g′(u).

This family has the same nonpolynomial property
in degrees below k. In the Laurent expansion
some power j<0 or j≥k must occur, by analyticity
and the preceding proof. Its multiplier is
(v^j−1)/(v−1), or j at v=1, always nonzero.

In both families some derivative of order at
least k is nonzero at each u in [1,2]. Otherwise
the analytic function is a polynomial of smaller
degree. We can use finitely many intervals and
orders uniformly. For each point in the compact
space of nodes, coefficients, dilation and u
take a product neighborhood on which one such
derivative has magnitude between two positive
constants. Use a finite subcover. At fixed
parameters partition [1,2] at the ends of its
applicable intervals. This argument works for
each of the finitely many possible l. In
particular the orders and constants are fixed
independently of how the radii move together.

## Inverse estimate for a single sum

Write e(t)=exp(2πit) and ‖t‖ for distance to
the nearest integer. Use either weight

    Λ(n) = log p at prime powers p^j, zero otherwise,
    W(n) = ∏_{p≤z} [p/(p−1)] 1_{p does not divide n}.

Take any interval I in [N,2N), any basis just
described, and a phase

    f(n)=P(n)+Σ U_i B_i(n/N),
    P(n)=Σ_{0≤j<k} α_j n^j,        max |U_i|≤N^(A+4).

Allow no B terms, with maximum zero. Suppose
log N≤B=N^o(1) and for either weight

    |Σ_{n∈I} weight(n) e(f(n))| ≥ N/B.                     (1)

We claim there is a fixed exponent E≥1 and
an integer 1≤q≤B^E such that

    max |U_i|≤B^E,     ‖q α_j‖≤B^E/N^j     (1≤j<k).        (2)

Throughout this estimate a power of B means
B raised to a fixed constant depending only on
A,k and the fixed bound on l. We absorb fixed
factors and powers of log N by increasing these
exponents. We give the argument since a loss of
N to an arbitrarily small **fixed** power would
be too expensive.

### Reduce to unweighted sums

Use μ for the Möbius function, zero at numbers
divisible by a square above one and otherwise
(−1) to the power of the number of distinct
prime divisors. Write * for Dirichlet convolution.
We have μ*1 equal to the unit at one by inclusion
and exclusion, and 1*Λ=log by counting prime
powers. With a subscript ≤ or > denoting the
cut at N^(1/3), these give Vaughan's identity

    Λ=μ_≤ * log − μ_≤ * Λ_≤ * 1 + Λ_≤ + (μ_> * 1) * Λ_>.

Indeed split μ*log and use μ_> * 1 equal to
the unit minus μ_≤ * 1. The isolated Λ_≤ is
absent on I. The W sum has an even simpler
expansion. Multiply the sum of μ(a) over
a dividing n and the screen period by
∏_{p≤z}p/(p−1)≤z. Its outer variable a is
at most z!=N^o(1).

Split a into doubling ranges [Y,2Y) and put
X=N/Y. We have O(log N) ranges. In one of
them, after fixed powers of B in losses, (1)
forces one of two conclusions below. Denote the
inner integer by h. All sums use ah in I, so
X/2≤h≤2X. In both cases X≫N^(1/3).

* In the first two convolutions or the screen
  expansion there are at least Y/B^C values
  of a with

      |Σ_h e(f(ah))| ≥ X/B^C

  on some subinterval for each a. For the
  second convolution combine the first two
  factors as outer coefficient. Its magnitude
  is at most Σ_{d|a}Λ(d)=log a. For the first
  remove the inner log by summation by parts
  at cost O(log N). The ordinary bound O(X)
  on unweighted sums gives the conclusion.
* In the final convolution both Y and X are
  ≫N^(1/3). With outer coefficient
  b_a=(μ_> * 1)(a), there are at least
  Y²/B^C ordered pairs a,a′ with

      |Σ_h e(f(ah)−f(a′h))| ≥ X/B^C

  on their common interval. Indeed apply
  Cauchy–Schwarz over h to remove Λ_>(h),
  whose sum of squares is O(X log² N).
  Expanding the other square gives a sum of
  the indicated absolute values with weights
  |b_a b_{a′}| of size at least XY²/B^C.
  The sum of the squared weights is at most
  Y² times a power of B. To see this bound
  |b_a| by the number of divisors. Summing its
  square up to 2Y counts pairs of divisors with
  common multiples. Writing them as gu,gv with
  g their greatest common divisor gives at most
  Σ 2Y/(guv)=O(Y log³(2Y)) over g,u,v≤2Y.
  Cauchy–Schwarz again and the trivial O(X)
  bound now give the asserted number of pairs,
  increasing C. We may discard pairs with
  |a/a′−1|<B^(−C−3), since there are only
  O(Y²/B^(C+3)+Y) such pairs.

Here and below C denotes a sufficiently large
fixed exponent which may increase. In the
second case fix one a′ leaving at least Y/B^C
good values of a after discarding close pairs.

### Large smooth terms cannot persist

We use a derivative test with power savings only.
For comparison see [Arias de Reyna, equation
(2)](https://arxiv.org/pdf/2407.02094v1#page=1).
Here is a direct proof of exactly what we use.
On an interval of length O(X), suppose a phase
F has a continuous derivative of fixed order r≥2
of magnitude between λ and a fixed multiple of
λ, where 0<λ≤N^(−c) for fixed c>0. If an
exponential sum on the interval has magnitude
at least X/B^C, then

    λ X^r ≤ B^O(1).                                        (3)

For r=2 the first derivative is monotone. Remove
the intervals where it is within √λ of an
integer. There are O(1+Xλ) such intervals of
length O(1/√λ). On each remaining interval
the sum costs O(1/√λ) too. Indeed the successive
phase differences Δ are monotone between
j+√λ and j+1−√λ for some integer j. Write
e(F(h)) as the difference of consecutive
exponentials divided by e(Δ)−1 and telescope.
The reciprocal has constant real part and
monotone imaginary part of size O(1/√λ).
Endpoint terms cost O(1) per interval. We get
O(X√λ+1/√λ), proving (3).

For r≥3 put H=⌊min(X,λ^(−1/2))⌋, at least
a fixed power of N for large N. Some integer
shift H/B^O(1)≤h≤H gives a difference phase
F(x+h)−F(x) with sum of magnitude ≥X/B^O(1)
on the overlap. Indeed extend the exponential
terms by zero and sum H consecutive translates.
The sum is H times the original. By
Cauchy–Schwarz and expansion its squared
magnitude is at most

    O(X) [O(HX)+2H Σ_{1≤h<H} |difference sum at h|].

Discard the first ⌊H/B^(2C+2)⌋ shifts by
the trivial bound. This proves the claim.
The derivative of order r−1 of the difference
has magnitude comparable to hλ≤√λ. Induction
gives H λ X^(r−1)≤B^O(1). If H came from
λ^(−1/2)<X, the left side is at least a
constant times X^(r−2), impossible. Otherwise
we have (3).

Now let U=max |U_i|>0 and normalize the smooth
part as U g. In the first kind of inner sum
its argument is ah/N. In the second kind use
u=a′h/N and v=a/a′, giving U(v−1)g_v(u).
Split into the bounded number of intervals
from the compactness argument. One still has
a sum of magnitude at least X/B^C. On it the
chosen derivative of order r≥k kills the
polynomial. Its magnitude is comparable to
U/X^r or U|v−1|/X^r. This is at most N^(−1)
for large N by the choice of k. Apply (3)
and the separation of a,a′ to get U≤B^O(1).

### Recover the polynomial coefficients

On every good inner interval the smooth factor
now has total variation at most B^O(1), since
the basis and its first derivatives are uniformly
bounded there. By summation by parts a sum with
the polynomial alone still reaches X/B^O(1)
on a subinterval. Subtract two prefixes to
obtain a large sum on [1,L] with
X/B^O(1)≤L≤2X.

Use [Green and Tao, Proposition 4.3](https://arxiv.org/pdf/0709.3562v6#page=20)
for a polynomial in **one** integer variable.
A mean of magnitude at least B^(−C) fails
equidistribution at tolerance B^(−C−1), by
testing the real or imaginary part of e(t).
Hence after multiplying by some integer
1≤q≤B^O(1) the coefficient of index j≥1 is
within B^O(1)/L^j of an integer. Their norm
uses binomial coefficients. Multiplying q by
k! converts these bounds to ordinary powers,
since each power j receives contributions only
from indices ≥j. The [erratum](https://arxiv.org/abs/1311.6170)
concerns the multiparameter Theorem 8.6.

Keep a common q for at least Y/B^C values of
a by counting possibilities. For 1≤j<k get

    ‖q α_j(a^j−a′^j)‖ ≤ B^C/X^j.

In the first kind of sum put a′=0. If Y is
at most a sufficiently large fixed power of B,
only this first kind is possible. Use one a
and multiply q by a^k to obtain (2).

For larger Y use the strong recurrence argument
of [Green and Tao, Lemma 4.5](https://arxiv.org/pdf/0709.3562v6#page=22).
We detail the sizes here. Fix j and write
ε=B^C/X^j. For every 1≤h≤L₀=⌊B^(−C−3)/ε⌋
the polynomial hqα_j(a^j−a′^j) on [1,2Y]
lands within B^(−C−3) of zero on at least a
fraction 1/(2B^C) of its arguments. Testing
a piecewise linear function equal to one there
and zero beyond twice that distance shows
failure of equidistribution at tolerance
B^(−O(1)). Use Proposition 4.3 again on its
leading coefficient. Some integer v≤B^O(1),
v≥1, works on at least δL₀ multipliers h
with δ≥B^(−O(1)), giving

    ‖h v q α_j‖ ≤ η=B^O(1)/Y^j.

Take the earlier cutoff for small Y large
enough that η≤δ²/100. All powers determining
δ and η came before this cutoff. Two good h
give a positive difference b≤2/δ with
θ=‖b v q α_j‖≤2η. If θ=0 we are done.
Otherwise count the good h within residues
modulo b. On each such progression the lift
advances by ±θ. The total count is

    O((b+L₀ θ)(1+η/θ)).

Since L₀ exceeds a fixed power of N and η can
be made arbitrarily small compared with δ,
this forces θ≪bη/(δL₀). Thus
‖b v q α_j‖≤B^O(1)/(XY)^j. Multiply together
the extra factors for all indices j. This
proves (2), with a single fixed exponent E.

## Use the estimate on every path

We give the changes to the [path comparison of
365](../365-looks/PLAN.md#compare-one-path-at-a-time).
For a cap M≥2 on cuts use

    J=⌈(M log N)^(8d+8)⌉,     L₀=d! (2J+1)^d,
    D₀=10d+60,       C=⌈E D₀⌉+d+5,       L_{i+1}=L_i^C.

Use log M≤T+O(log log N) or, for fixed d,
log M=o(log N). As in 365,

    (d+1) log L_{d+1} = O((d+1)³ C^(d+1) log(M log N)).

This is at most (log N)^(α+o(1)) in the first
case and o(log N) in the second. The constants
in C depend on k and the radius cap but
C=O(d+1). A general budget for growing d works
if the displayed right side is o(log N).

Fix a seed and a path. Each angle is now a
fixed function f_i(n). Use the common basis
of that path to express f_h=Σ h_i f_i for
integer rows with |h_i|≤J. Its smooth
coefficients are at most 2dJ N^(A+2) in
magnitude. Collect rows satisfying (2) with
L in place of B^E. Find a transition L to L^C
of unchanged rank exactly as in 365. Denote the
common span by V.

The [minor determinant argument](../365-looks/PLAN.md#find-a-common-denominator-for-the-slow-angles)
gives one b≤L^(d+1). Indeed take the product
of the approximating denominators for the
independent rows times the absolute determinant
of their nonsingular minor. For all rows of
the box lying in V, f_h is a constant plus a
polynomial with integer coefficients divided
by b plus a remainder with derivative in n of
magnitude O(L³/N). The determinant coefficients
cost at most L each, so each ordinary error is
at most dL²/N^j at degree j, and each smooth
coefficient at most dL². Both give the stated
derivative since k and the radius cap are fixed.

Split by residue modulo b and L⁶ nearly equal
intervals. On each residue fix every coordinate
whose unit row belongs to V by further cuts
where its remainder meets any requested angle
boundary. For each boundary there are O(L³)
integer translates to consider by the derivative
bound. Each level of a nonconstant remainder
is met O_k(1) times. In the original coordinate
formula after subtracting a rational polynomial
we have a polynomial and at most one multiple
of √(R²+n²). Squaring gives a polynomial equation
of bounded degree. With a nonzero multiple
the equation cannot be an identity because
R²+n² has simple complex roots. A constant
remainder needs no splitting, even if it is
exactly on the boundary. Retain singletons
as necessary. This gives O(L⁶) pieces per
residue, including the initial intervals.

Use the probability laws Π on primes weighted
by log p and S on screen survivors weighted
by W, each normalized. Discard pieces shorter
than N/L^(2d+20) at cost o((2M)^(−d)) by
[365](../365-looks/PLAN.md#give-away-a-residue-and-a-short-interval).
For a retained reduced cell of length H in one
residue use a=H/(N φ(b))≥L^(−3d−21), with φ
the number of reduced residues. The hypotheses
for [362's progression and screen estimates](../362-arcs/PLAN.md#two-versions-of-the-prime-estimate)
hold uniformly because b=N^o(1), H=N^(1−o(1)).
With ρ₀=min(1,1/(2α)) or 1/2 in the general
budget, these estimates and 360 give

    p=Π(cell)/a ≤ 1+o(1) with (G), or 2+o(1) without,
    s=S(cell)/a ≥ ρ₀−o(1),       s≤1+o(1).

The sum of a is at most one. In nonreduced
residues the prime mass is zero for large N.

On the cell, divide both restricted measures
by a. Every frequency in V now has integral
O(L^(−3)) against their difference after
multiplying the survivor measure by p/s. This
uses the derivative bound times the tile length
O(N/L⁶) and cancellation of the constant term.
For a row outside V each measure separately
has integral O(L^(−10)). Indeed expand the
residue indicator by all additive characters
j/b, with sum of absolute coefficients one.
If a sum for either weight in (1) with phase
f_h(n)+jn/b reached N/L^D₀, use (2) with
B=L^D₀. Multiplying q by b removes the twist
and costs at most L^(d+1). This puts the row
into the larger collection at L^C, impossible.
Removing prime powers of exponent ≥2 costs
O(√N log² N) before normalization as in 362.
Dividing by the total weight ∼N and then by a
still gives the claimed small bound.

Thus all the [strip and box estimates of
365](../365-looks/PLAN.md#exact-ties-and-moving-cuts)
apply unchanged. Coordinates outside V have
all their nonzero frequencies through J small,
so strips at arbitrary endpoints, including
exact hits, cost O(J^(−1/2)) each. A product
of Fejér kernels has at most L terms, so the
error in comparing the box is

    O(d J^(−1/2)+L^(−2))=o((2M)^(−d)).

Multiplying by a and summing gives for each
leaf A

    S(A) ≥ (ρ₀−o(1)) Π(A) − o((2M)^(−d)),

using (G). Without it replace ρ₀ by ρ₀/2.
Sum the leaves with answer prime and restore
the two actual list laws once. The score with
(G) is at most 1−ρ₀/2+o(1). Without it the
upper bound becomes 1−ρ₀/4+o(1).

For real noisy answers [the coupling of 365](../365-looks/PLAN.md#put-the-paths-back-together)
uses M=⌈log N/η⌉ equal bins with common lower
noise width η and simulates each requested
error at the bin center. It loses at most
d/(4Mη)=o(1) in total variation. A fixed mean
budget K under both laws allows truncation at
any fixed d with cost K/d. Send N to infinity
first, then d. All statements include randomized
rules by integration over their independent seed.

### Limits of the argument

If A grows we lack fixed derivative orders and
fixed exponents in (2). If the number of distinct
radii is unbounded along a path we also lose
the compactness argument in a fixed dimension.
We draw no quantitative conclusion in either
case. We give no starting N. We consider a
single angle at each look, with no integration
of an entire movie before reporting the answer.

## Checks and challenges before scoring

Use standard Python integers and fractions.
No pilots, randomness or input tables. At
N=128,256,1024,8192 in order use eleven equal
bins, fixed lower edge at zero, containing
their starting point and excluding their end.
Report floor(11 times the phase) modulo eleven.
For each clock consider all 1,089 pairs

    x=a/33,      t=w+b/33,      0≤a,b≤32 integers,

at each whole wait w=0,N,N². Use the ideal
movie and finite radii R=1,N,N⁴ in that order.
Optimize the decisions separately on **the
same lists** used to choose the settings.
Equal scores count as wins for every attaining
pair, including repeats of a partition.

For the static score take all 33 launch positions
at t=0. Also compare the whole remainder n modulo
33 with arbitrary decisions. Neither the static
nor the ideal movie in this menu can beat it.
Finite-radius phases need not depend only on
that remainder. This finite menu checks the
behavior of specific instruments. The inverse
estimate and its asymptotic application need
proof review.

### Two controls for exact boundaries

For whole w the ideal bin is

    floor((an−bn²)/3) modulo 11.

Check the whole-cycle invariance. Include hits
on the edges, counted with multiplicity over
a,b and counts for w=0. At R=N⁴ we have

    n²−ν(n,R) = n⁴/(√(R²+n²)+R)² ≤ n⁴/(4R²).

Thus 0≤11t(n²−ν)<44(N²+1)/N⁴<1/3.
At a lower edge this moves in the direction
that stays inside the bin. Else the next edge
is at least a third of a bin away. Require
**every** bin to agree, at all three waits.

At R=1,w=0 we have

    ν(n,1) = 2n−2 + 2/(√(1+n²)+n).

The last term is positive and at most 1/n.
Dropping it gives an angle in bin units of
(an−b(2n−2))/3. The true angle is lower
by less than 11/N<1/3. Thus at b>0 an exact
hit of the approximation moves back one bin.
Require a change precisely on those hits,
also checking no movement at b=0. In both
controls test the predicted direction before
taking absolute differences of scores.

### Independent calculations and costs

The driver crosses out multiples and gives
each prime weight C and each screened composite
weight −P, where P and C are the list sizes.
A bin sum u contributes |u|/(4PC) above the
baseline 1/2. With d=33w+b the exact finite
bin is

    floor((an+2dR²−ceil(2dR√(R²+n²)))/3) modulo 11.

Use integer square roots of the scaled radicand,
detecting exact squares. The checker uses
individual classroom tests and the error
Σ min(Cu,Pv)/(2PC) with bin populations u,v.
For each n,R bracket √(R²+n²) by bisection
on dyadic fractions with at least 128 fractional
bits, detecting equality. Tighten until the
integer part of the expression in bin units
is certain. An exact boundary for d>0 requires
an integer square root here. Use the exact
launch bin for d=0.

For independent bin checks the checker can
also verify the computed floor by squaring
its two defining inequalities with sign checks.
Compute the expensive radical part once per
count, radius and time. Adding an/3 then only
needs integer arithmetic. Across all four
list sizes there are fewer than 11,000 raw
counts before screening. Even the bound before
screening gives fewer than 108 million simple
finite bin evaluations per calculation. The
screen leaves fewer than 2,100 counts using
the earlier [365 list sizes](../365-looks/binary.csv),
or under 21 million finite bin evaluations.
This aims at seconds to tens of seconds per
calculation on one ordinary CPU. The tables
need no trajectory samples or saved settings.

### Evidence and forecasts

* In `polynomial.csv` save N,z,P,C, whole-mark
  score, static score and winning positions,
  ideal score and winning pairs, and the number
  of ideal lower-edge hits at w=0. Use one row
  per N.
* In `radius.csv` save N,R,w, best finite score,
  winning pairs, number of bin differences from
  ideal and the number of backward edge changes
  in the R=1,w=0 comparison (zero for other
  rows). Within N order by R then w as above.

Compare all fields, order and row counts of
four and 36. Store integers and reduced fractions.
Require valid counts, scores in [1/2,1],
positive winning counts within the menu sizes,
static≤ideal≤whole mark, and finite scores at
w=0 at least the static score. Require the two
boundary controls above with positive counts
of both kinds of hits. At R=N⁴ require equality
of both scores and winning counts with ideal.

At each N predict ideal strictly beats static.
For R=1 and R=N separately predict a nonzero
number of differences from ideal at every wait.
At each of those radii predict the score at
w=N² strictly beats the score at w=0 and
strictly beats ideal. Keep every miss including
equality on a strict forecast. A disagreement
or uncertain comparison leaves the affected
result open.
