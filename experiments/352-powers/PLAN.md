# 352 · Can a few lights recognize squares?

[297](../297-square/) compares a wave with many reference
waves, one for each possible square root. Could a fixed
number of exact brightness comparisons do the same job
if we choose their positions, radii and times carefully?

We predict **no** for the movie of [350](../350-signs/)
with any fixed power limit on waiting. In fact we predict
the same for every fixed integer exponent r≥2. This time
the camera knows the whole range [N,2N) but gets **no
short block index**. That distinction matters.

## A fair test with two close counts

Comparing k² with k²+1 leaves an easy clue. At launch look
at a quarter lap. A unit arrow points right at multiples
of four. Exactly half the squares in the long run do
this and none of their neighbors do. Call the count a
square there and a neighbor elsewhere. With equal prior
probabilities this gives 75% accuracy in the limit.

Instead write K=N^(1/r). Choose a positive integer M
depending on N such that

* M=o(K) and
* every fixed positive integer eventually divides M.

For example take M=b! for the largest b with (b!)²≤K.
Choose k uniformly among the integers with
N≤k^r and k^r+M<2N. Toss an independent fair coin to
select which count to show,

    n = k^r    or    n = k^r + M.

The second count lies strictly between consecutive r-th
powers for large N since (k+1)^r−k^r≥r k^(r−1).
At every fixed rational launch position the two arrows
agree exactly for all sufficiently large N. This covers
only fixed positions. A camera can still change its
positions as N grows.

Predict **the best accuracy on these two lists tends to
50%**, including with such changes. In particular no
allowed rule can recognize all r-th powers throughout
[N,2N) at every large N. We make no claim of 50% against
uniformly chosen nonpowers from the entire interval.

## Allowed comparisons

Use [the exact model of 350](../350-signs/PLAN.md#what-comes-back-from-the-camera)
without its free block. Each comparison returns −, 0 or +
for a real trigonometric polynomial of bounded degree in
a bounded number of angles, in turns. Allow any mix of
real polynomial angles in n of bounded degree and

    n x − 2 t R (√(R²+n²)−R),     R>0,     |t|≤N^a,

for any fixed a≥0 and arbitrary position x. All degree
and count bounds are fixed independently of N. All
coefficients, settings and decisions can use N, both
lists, an independent private seed and previous signs.
Use measurable rules and no other observations.

First cap the number of comparisons. At a fixed seed
list every angle on the whole decision tree. There are
boundedly many. As in 350 it suffices to show that every
event determined by the list of signs has probability
gap o(1), uniformly over all choices. A common bound on
the expected number of comparisons under each law then
suffices by truncation.

## A useful basis for all radii

Over a short block [350](../350-signs/) used a Taylor
polynomial to examine averages of arrows. Over our whole
range a fixed Taylor polynomial need not be accurate
even to one turn. We will show instead that large
nonpolynomial terms cancel in those averages.

Set y=n/N and choose an even integer d=2L≥2 at least
as large as all allowed polynomial degrees and as a+2.
The shape of any square root in the list, up to a
constant multiplier, is

    F_s(y)=√(1+s(y²−1)),       s=1/(1+(R/N)²).

List the distinct parameters as s₁<⋯<s_m. Start a
basis with 1,y,…,y^d. For each i=1,…,m add the divided
difference in the parameter s

    B_i(y) = [0,…,0,1,s₁,…,s_i] F(y),

with L+1 initial zeroes. We prove below that the basis
remains independent when parameters come together, even
at zero or one. The divided differences absorb cancellations
between almost identical shapes.

### What happens at repeated parameters

For arguments t₀,…,t_j, the divided difference of a
smooth function g is the integral of

    g^(j)( Σ u_i t_i )

over u₁,…,u_j≥0 with sum at most one, taking u₀ to
make the total one. For j=0 use g(t₀). This expression
is symmetric. Integrating first in u_j shows that
multiplication by t_j−t₀ gives the difference of the
two shorter expressions, omitting first t₀ and then
t_j. At all equal arguments the result is g^(j)/j!.
In particular the divided differences above converge
with all fixed orders of y derivatives as the parameters
converge. The square root stays smooth for y in a fixed
neighborhood of [1,2] and s∈[0,1].

Appending one argument t introduces the derivative of
order l at t, where l counts previous copies of t.
Its coefficient in the divided difference is

    1 / ( l! ∏_{earlier t_i≠t} (t−t_i) ).

Indeed this follows by the shorter-expression rule with
a different argument placed first whenever possible,
ending at the all-equal case. Other terms use only
earlier derivative data. The initial zeroes give
constant multiples of (y²−1)^j through j=L and the
first one gives y. These are already in the polynomial
basis. Thus the B_i together with the polynomials span
all original shapes and, in a limiting list, the extra
derivative data. Each change from the added derivative
data to the B_i is triangular with nonzero diagonal.

### Why the extra shapes cannot become a polynomial

Put D=rd+1. Even in a limiting list the functions

    (d/dv)^D B_i(v^r)

are linearly independent on 1≤v≤2^(1/r). Otherwise a
nontrivial combination would be a polynomial in v of
degree at most rd. By the triangular observation, the
same would hold for a nontrivial combination of the
extra derivative data. Apart from nonzero scalar factors
these are

    (v^(2r)−1)^j [1+s(v^(2r)−1)]^(1/2−j).

At s=1 the extra terms have j≥1. Their poles at zero
have distinct orders r(2j−1). They must all drop out
since the other terms are bounded there. We may approach
zero by real analyticity on v>0. All remaining terms
are analytic in u=v^(2r) near zero, so the polynomial
in v must itself be a polynomial in u of degree at most L.

Now consider the largest remaining s strictly between
zero and one. Continue the equality in real u down to
the first singularity u=1−1/s. Among the terms at this
s the largest j≥1 diverges fastest, since u−1 is nonzero
there. Eliminate each such term in turn. For j=0 the
first derivative diverges. All smaller s have bounded
derivatives there. Repeating removes every interior s.
At s=0 the extra terms have distinct degrees j>L in u,
which cannot give a polynomial of degree at most L.
This proves independence. It also proves independence
of the original basis, since the D-th derivative after
substitution kills every initial polynomial.

### Size of a combination

Consider any fixed integer combination of the angles
in the tree, denoted by Θ(n). Write it exactly as

    Θ(n) = P(n) + V(n/N),         V(y)=Σ c_i B_i(y),

with P a polynomial of degree at most d. Write A=max |c_i|
or zero for the empty sum. Then A=O(N^(a+2)) uniformly
in the settings. Indeed the coefficients in our basis
are bounded by a constant times the sup norm on [1,2].
Otherwise normalize the largest coefficient to have
absolute value one and pass to convergent subsequences
of all coefficients and parameters, fixing m first.
This gives a dependence in the limiting basis.
Apply the bound only to the movie terms after removing
positions and subtracting constants at y=1. We have

    2R |√(R²+N²y²)−√(R²+N²)| ≤ N²(y²−1)

by rationalizing. All unrestricted polynomial terms
and constants enter P alone.

## When can an average arrow stay long?

Write e(w)=exp(2πiw). Work on either list, n=k^r+Δ
with Δ=0 or M. Even allow restriction to k in a given
residue class modulo any fixed q. The number of k in
such a progression is comparable to K. Suppose the
absolute mean of e(Θ(n)) there stays bounded below
by a positive constant along a sequence. We claim
that A stays bounded, and for P(n)=Σ α_j n^j we have

    Q≤C,       N^j |α_j−b_j/Q|≤C,    j=1,…,d,               (1)

with integers Q≥1 and b_j, for a fixed C. There is
no restriction on α₀.

### Rule out a growing nonpolynomial term

Otherwise for A unbounded take a subsequence with
A→∞. Then A=o(K^D) by the choice of d. Write

    f(v)=V(v^r+Δ/N)/A,        v=k/K.

Pass again to convergent subsequences of parameters
and normalized coefficients. The functions f converge
through derivative order D+1 on a neighborhood of
[1,2^(1/r)]. The limit has D-th derivative not
identically zero by independence above, since Δ/N→0.
That derivative has only finitely many zeroes there
on the compact interval by real analyticity.

Choose a scale J of shifts in the progression index so

    J→∞,    J/K→0,    B=A(J/K)^(D−1)→∞,    B/K→0.

For example first choose B as the geometric mean of
max(1,A/K^(D−1)) and min(A,K). The ratio of the first
to the second tends to zero. Then take the integer
part of K(B/A)^(1/(D−1)) for J. This rounding changes
the resulting B by a relative o(1).

Difference the phase D−1 times, taking positive steps
comparable to J in the progression index while retaining
a mean bounded below in magnitude. Here is an elementary
justification. For unit complex numbers z_i on 1,…,H
extend by zero. Apply Cauchy–Schwarz to the sum of J
translates, supported on at most H+J sites. Expanding
the square and taking absolute values gives

    |mean z|² ≤ (1+J/H)
        [1/J + (2/J) Σ_{h=1}^{J−1} |Σ_i z_{i+h} conj(z_i)|/H].

When H is comparable to K and the left side stays above
a positive constant, some h comparable to J has a
correlation bounded away from zero. Indeed the terms
with h below a sufficiently small fixed fraction of
J cannot supply the sum on their own. Repeat on the
overlap intervals, losing only O_D(J) sites in total.

After these differences P(k^r+Δ) is constant. For the
rest let G(v) be the differenced A f(v). Each difference
of step h integrates a derivative over [0,qh/K].
Consequently |G'| and |G''| are O(B) throughout.
Away from arbitrarily small fixed neighborhoods of
the zeroes of the limiting D-th derivative, |G'| is
also bounded below by a positive constant times B.
Indeed the shifts tend to zero in v so the integrated
D-th derivative stays away from zero with constant sign
there. All q and all D−1 steps have the required fixed
or comparable sizes.

Replacing the mean of e(G) by the corresponding normalized
integral costs O((1+B)/K) by the mesh q/K and derivative
bound. Outside the chosen neighborhoods the integral
on each piece is O(1/B), by integrating by parts with
1/(2πiG'). Inside, its magnitude is at most the length.
Letting those lengths tend to zero contradicts the
retained lower bound on the mean. Thus A stays bounded.

### The polynomial part

Now e(V(n/N)) has bounded variation along the progression,
since the basis has uniformly bounded first derivatives.
Summation by parts gives a prefix of length comparable to
K on which e(P(k^r+Δ)) alone has mean bounded away from
zero in magnitude. Apply the [ordinary polynomial estimate
of 350](../350-signs/PLAN.md#when-a-mean-stays-large)
in the progression index l, starting at one. For each
nonconstant coefficient of degree i the error from a
rational of bounded common denominator is O(K^(−i)).

Substitute l=(k−b)/q with b an integer of size O(K).
This preserves those orders by the binomial formula
and enlarges denominators by only bounded factors.
Taking coefficients at degrees rj gives errors
O(N^(−j)) for the coefficients of P(u+Δ) as a
polynomial in u. Translating back by the integer Δ
of size O(N) again preserves the orders. Constants
do not enter higher terms. This proves (1).

## From averages to exact signs

Here we give the changes needed to [the sign argument
in 350](../350-signs/PLAN.md#separate-the-angles-that-can-stay-close).
Suppose some sequence of trees and sign events has a
probability gap bounded away from zero. Include every
distinct radius on each tree in one common ordered basis.

For each integer row of angle multipliers use the least
positive integer C for which (1) holds and A≤C. Take
a diagonal subsequence so each row's cost stays bounded
or tends to infinity. The rows of bounded cost form a
subgroup of the integer lattice. All coefficients use a
common basis, so adding rows adds the corresponding
functions in that basis. If a nonzero multiple of a row
has bounded cost the row does too, by division and
enlarging denominators by a fixed factor. Thus as in
350 use a basis of this subgroup as the initial rows
of a fixed integer matrix with integer inverse.

Take a common fixed denominator q in (1) for those
initial rows. On a fixed residue of k modulo q the
rational polynomial parts are constant modulo one
within each list and **agree across the lists**, since
q divides M eventually. Subtract them and add back their
values modulo one there. Reduce free constants modulo
one too. The resulting slow angles are bounded functions
of y throughout [1,2] by (1), the bound on A and the
compact basis. They are exact polynomials plus sums
of square roots of positive quadratics with bounded
degrees and counts, since the original movies have
that form. The same functions apply on both lists.

Write w for the remaining transformed angles modulo
one. The residue classes of k have limiting probability
1/q. On each, y has the same limit on both lists,
the law of v^r for uniform v on [1,2^(1/r)]. Indeed
the mesh of k/K is q/K and Δ/N tends to zero. This
limit has a bounded density and no atoms.

For every nonzero integer frequency in w and real
fixed λ, the mean of the corresponding exponential
times e(λy) tends to zero. Otherwise a subsequence
with mean bounded away from zero in magnitude gives
bounded cost by the preceding estimate. The added
linear term λn/N does not affect boundedness. This
contradicts divergence of the cost outside the initial
rows' subgroup. As in 350 these tests imply convergence
in distribution of (y,w) to the product of the stated
y law and uniform measure on the remaining circles.

Now apply [the zero bound and normalization in 350](../350-signs/PLAN.md#keep-a-tiny-brightness-difference-honest)
with y−1 in place of its interval variable. In brief,
write the tests as trigonometric polynomials in w,
with coefficients depending on the exact slow angles.
Cut at the zeroes of coefficient comparisons on a
finite ratio grid. The number of cuts stays bounded
for each mesh, even with unbounded individual real
coefficients. Identically zero tests keep their exact
tie. On each other piece divide by the largest absolute
coefficient and round to the grid. The uniform circle
measure where the sign could change tends to zero with
the mesh, uniformly over the normalized vectors. This
includes the case with no remaining circles.

After passing to limiting pieces for each fixed mesh,
their **probabilities** now weight the sublevel bounds
instead of their lengths. They still sum to one, and
endpoints have zero limiting mass. Consequently the
two sign laws agree up to a vanishing gap, contradicting
the chosen sequence. This proves the prediction with
no rate or numerical starting point.

## Exact challenges before scoring

Use standard Python with integers and fractions. No
pilots or input tables. Take K=2^8, 2^12, 2^16, 2^20,
r=2,3,4 and N=K^r. Use M=b! as above. Write H for the
number of eligible k. Require M²≤K<((b+1)!)² and
verify the endpoints and the strict gap to the next
power. Keep the paired labels balanced.

### A fixed position on each range

At launch test every position 1/q with q=2,…,31.
There are q possible angles at equal intervals.
Compare two ways to read them.

1. Take a **single arc** of any length at any orientation.
   The test says power inside the arc and shifted count
   outside it. A brightness threshold can do this. Mix
   with a unit reference at the middle of the arc. The
   squared length of the sum falls with circular distance
   from the middle. Put the threshold strictly between
   marks. Every consecutive set in circular order is
   possible, including a set crossing the zero angle.
   Allow constant answers too.
2. Decide separately at **every mark**. Even this is one
   allowed trigonometric sign of degree at most 15 for
   these q. Prescribe values ±1 on the marks, take their
   finite Fourier expansion and use representatives of
   frequencies between −15 and 15. Take the real part.
   This interpolation follows by summing a geometric
   series over the q marks. Here the choices use both
   lists. There is no implication for arbitrary growing q.

For any set S of marks called powers, the accuracy is

    1/2 + (number of powers in S − number of shifts in S)/(2H).

Maximize over the two menus. Also find the two optima
if k is uniform modulo q over a full period, keeping
the same shift. In [positions.csv](positions.csv)
save K,r,q and the four scores as exact fractions for
every setting. In [best.csv](best.csv) save K,r,N,b,M,H,
the smallest q in the menu that does not divide M and
its arc score, the least maximizing q and maximum score
for each actual menu, and the pair count and score of
the neighbor control below.

The driver counts complete periods and the final part
of a period. It adds successive marks from each possible
arc start. For unrestricted decisions it chooses the
larger count at each mark. The checker counts the actual
marks over the entire range directly and also uses
one period starting at zero. It finds the greatest and
least sums of consecutive differences on a line using
running prefix extrema. A wrapped arc is the complement
of an ordinary interval and the total difference is
zero. For unrestricted decisions use the overlap of
the two lists on the marks. Determine the final k by
integer search independently in each program.

Require the following for every row.

* All accuracies are between 1/2 and 1, with the arc
  score at most that for unrestricted decisions under
  the same law.
* If q divides M all four scores are exactly 1/2.
* Each actual score is within t(q−t)/(qH) of its
  full-period counterpart, with t the remainder of
  H on division by q. Indeed the t extra residues of
  k each have probability excess (q−t)/(qH) over
  the uniform law. Any rule has conditional success
  between zero and one at each residue of k. The
  bound survives maximization in each direction.

At each K,r make two further predictions on the actual
menus, allowing ties.

1. The maximum arc advantage above 50% is at least
   two thirds of the maximum advantage with unrestricted
   decisions. This tests whether a simple bright region
   already captures much of what the positions offer.
2. The first q that does not divide M attains the
   largest arc score. This tests whether the earliest
   visible displacement gives the most useful signal.
   Different roots can still land on the same marks,
   so displacement alone need not settle this.

### Neighbor control

Use M=1 instead and recompute the number H' of eligible
pairs. Call the answer a power exactly at full brightness
at 1/4 lap with the reference pointing right.
For even r the limiting accuracy is 3/4 as for squares.
For odd r≥3 it is 5/8. Indeed half the roots give powers
divisible by four. Only odd exponents allow the shifted
count to be divisible by four, and then exactly the
roots equal to three modulo four do it. Require the
actual accuracy within 1/H' of the corresponding limit
by the preceding period estimate.

Compare all fields, 360 position rows and 12 summaries.
Keep every missed prediction. Disagreement between
methods leaves the affected results unresolved. These
finite tests challenge the choice of lists and the
value of one brightness threshold. The statement about
all polynomial waits depends on the proof above.

## Why exclude the short block?

For a follow-up we predict the opposite answer if the
camera knows a block of length comparable to N^(3/4)
containing n. Near the block center one could follow
the first four derivatives of n^(1/r) in the variable
(n/N)² with four distinct radii proportional to N.
The derivatives of a square root involve successive
powers of a reciprocal, suggesting an invertible
Vandermonde matrix. An error of order N^(1/r−5/4)
would be smaller than the root spacing needed to
distinguish a power from a neighboring integer. We
leave the calibration, decision and tests for that
study.
