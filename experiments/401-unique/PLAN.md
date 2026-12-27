# 401 · How close must an almost perfect sorter be to a grid?

The [38-site bound in 398](../398-sorter/)
rules out every smaller design for a particular
list. Must every perfect 38-site sorter
use the same arrangement? How far can the
sites and weights move if the wrong lamp
may light with a small probability?

## Instrument and forecasts

Use the [single pure count and two ports
of 393](../393-gaps/). Each promised count
is odd. For physical position y_j in laps
write z_j=exp(4πi y_j). Use q sites with
positive weights a_j summing to one. A
design chooses positions, weights and
a fixed orthogonal projection onto the
prime port. At input n the unit vector
has entries √a_j exp(2πi n y_j). Require
at most ε of the power in the wrong port
on **every** promised input. Thus ε bounds
the probability of error on each count for
one reading. The designer knows both lists.
We study fixed designs under this maximum
error requirement.

Double the positions modulo one. Measure
distance to the regular grid by minimizing,
over permutations and common rotations δ,

    max_j max(|a_j−1/q|, |t_j|),
    z_j=exp(i(δ+2πj/q+t_j)),        j=0,…,q−1.

Use the shortest angular errors t_j in
radians. The two lifts for each physical
position are interchangeable. Changing
one lift changes the corresponding entry
sign for every n and can be absorbed into
the projection. We ask how large the
distance can be at each ε, with q fixed
at the exact perfect minimum.

We predict the following.

* At ε=0 every optimal design of positions
  and weights is regular, for each of the
  three screened lists N=127,128,129 and
  every single deletion that 398 settled.
  In particular the 38-site optimizer is
  unique up to the indicated symmetries.
* On the three original lists, the largest
  possible distance has order √ε as ε
  decreases to zero.
* At N=129 delete the prime **137**.
  The minimum stays 38 and exact uniqueness
  survives. But the largest possible distance
  now has order **ε^(1/4)**. We predict
  the other single deletions that retain
  the 38-site proof all keep order √ε.

Here order means upper and lower bounds
by positive constant multiples for all
sufficiently small ε>0. The constants
can depend on the list. We give no finite
ε threshold. We also test two targeted
changes of the input list to trace the
effect to a difference between counts.

## Why every perfect 38-site arrangement is regular

Write D for the set of distances between
oppositely labelled counts divided by two.
The moments are

    m_k = Σ_j a_j z_j^k.

Perfect sorting is equivalent to m_k=0 for
every k in D by 393. For 22 sites we use
the [equality argument in 398](../398-sorter/PLAN.md#why-22-and-the-equality-case).
For 38 assume D contains

    {1,…,45} minus {17,22,38}, and also 51.                 (1)

The [proof in 398](../398-sorter/PLAN.md#why-38)
shows that the matrix with entries m_(j−i)
on indices 0,…,37 is positive definite.
At 38 sites its enlargement to 0,…,38
must have a one-dimensional kernel.
Fix a nonzero null vector p. Its endpoints
are nonzero since either consecutive block
of length 38 has full rank. Every added
row still gives zero against p by the
Gram matrix argument of 398.

Put

    x=|m₁₇|, y=|m₂₂|, z=|m₃₈|, X=x², Y=y².

As in 398, x<.62 and Y≤1/2. We will
force x=y=0. This suffices, since then
the first 38 columns of the Gram family
are orthonormal. Its square matrix of
amplitudes must have orthonormal rows,
forcing regular spacing and equal weights.

### If only one of x and y is nonzero

In the kernel equations the only possible
couplings are at distances 17,22,38.
Every component missing both endpoints
has full rank, so all its coefficients
vanish.

* For x=0 and y>0, the possible support
  is 0,16,22,38. Row 44 forces p₂₂=0,
  since the other distances 44,28,6
  give zero. Then row 22 forces p₀=0.
* For x>0 and y=0, the possible support
  is 0,4,17,21,34,38. In row 47, only
  the term of p₀ can survive, since the
  other distances are 43,30,26,13,9.
  Thus m₄₇=0 too. In row 51 only the
  term of p₃₄ remains, so p₃₄=0.
  Rows 34 and 17 force p₁₇=p₀=0.

Both cases are impossible.

### If x and y are both positive

Use unit phases A,B so

    m₁₇=−x conj(A),    m₂₂=−y conj(B),    m₃₈=z conj(AB).

The third equality can always be arranged
by a common rotation, since 17+22 differs
from 38 by one. Reversing and conjugating
p also gives a null vector of the same
norm. By a common phase choice and scaling
arrange

    p_(38−i)=A² conj(p_i),     |p₀|=|p₃₈|=1.

Adapt the [adjacent rows of 398](../398-sorter/PLAN.md#two-equations-for-z).
Set

    r=x/y,     c=X−Y,     d=(1−X−Y)/(xy),
    a=r(1−c),  b=(1+c)/r=a−cd,    Q=A/B.

For i=0,…,6 put f_i=r conj(p_(4−i))
if i≤4 and f_i=p_(i−5)/Q otherwise.
The rows at i+17 and i+22 give

    p_(i+17)/A = x p_i + y f_i,
    p_(i+22)/B = y p_i + x Q p_(i+5).

At row i, weight these right sides by
x,y and add. The result is p_i, with
the extra term z Q conj(p₀) at i=0 only.
At row 39+i the weights y,x give z p_(i+1).
Consequently through i=1,…,6

    Q p_(i+5) = d p_i−f_i,
    z p_(i+1) = a p_i−c f_i.                                (2)

At i=0 the second relation becomes

    z p₁ = a p₀−cr conj(p₄)+zrQ conj(p₀).                   (3)

### How the overlaps are linked

Multiply the second equation of (2) at
i=6 by Q, substituting the first equations
at i=1,2. This gives

    z(d p₂−r conj(p₂))=a(d p₁−r conj(p₃))−c p₁.

Use z p₂=a p₁−cr conj(p₃) and conjugate
to get z p₂=b p₃+(c/r) conj(p₁).
For the real parts take σ=+1, and for
the imaginary parts σ=−1. Write P_i for
the corresponding component. We have

    z P₂ = a P₁−σcr P₃ = b P₃+σ(c/r) P₁,
    z P₃ = (a−σcr) P₂.

The first two expressions for z P₂ have
coefficient determinant ab+c²=1, so

    P₁=(b+σcr) z P₂,     P₃=(a−σc/r) z P₂.

At least one component of p₂ is nonzero.
Indeed, otherwise p₁=p₃=0 as well.

* At z=0 equations (2) at i=4 and (3)
  would give a p₄=cr conj(p₀) and
  a p₀=cr conj(p₄). This is impossible
  since a>|cr| by c<1/2.
* At z>0, (2) at i=3 gives p₄=0.
  Then (3) forces z=1−c and Q conj(p₀)=−p₀.
  We have z<1, since the unit vectors
  at 17 and 38 are orthogonal and their
  squared overlaps X,z² with the vector
  at 0 must sum to at most one. Thus c>0.
  Now p₆=0 by (2) at i=1. The second
  equation of (2) at i=4,5 gives
  zQ p₅=cr p₀ and aQ p₅=c p₀.
  Hence ar=z, forcing r²=1 and c=0.

Use any nonzero P₂. Substitution gives

    z²(a−σc/r)=a−σcr.

The right side is positive. At σ=−1 it
equals r while a+c/r=r−c²/(xy)≤r,
contrary to z<1. Therefore σ=+1 and

    H=X−c(X+Y)>0,     z²=X(1−2c)/H=1−c²/H.                (4)

### The smaller edge must be very small

Use indices 0,17,22,34,38,44. Apart from
0, their Gram matrix consists of two
pairs (17,34) and (22,44), and an isolated
unit vector at 38. This follows by (1).
Project the vector at 0 onto these three
orthogonal spaces. Its total projected
squared norm is

    X/(1−X)+Y/(1−Y)+z² ≤ 1.                                 (5)

For the first pair remove from the vector
at 17 its projection along 34. This leaves
squared length 1−X and the same overlap
with 0. Normalize it to obtain the first
term. Use the same argument for 22.

From (4) and (5), multiply by H(1−X)(1−Y)
and divide by Y>0 to get

    X(3−4X+X²+2XY) ≤ Y−(2−3X)Y².                           (6)

In particular X<Y, since 3−4X>1 and
2−3X>0. The right side is at most
1/[4(2−3X)] by completing the square.
Thus 4X(2−3X)(3−4X)≤1. This cubic is
strictly concave on [.05,.385] by its
second derivative and exceeds one at
both endpoints. Since X<.62²<.385,

    X<.05,       X<Y≤.5.

### An impossible size for p₁

On indices 0 through 38 the steps of
17 and 22 give the cycle from 398.
Ignore the edge of length 38 by keeping
both endpoints fixed. Every interior row
has off-diagonal magnitudes summing to
at most x+y<1, since two edges of size y
cannot meet. Thus every |p_i|≤1 by
considering a maximum. Use (3) with c<0
to obtain

    z |p₁| ≥ r(1−c)−r|c|−zr = r(1−z)
            ≥ r Y/2 = xy/2.                                 (7)

Indeed (5) gives 1−z²≥Y.

For an upper bound follow the part of
the cycle containing 1 between the endpoints,

    0,22,5,27,10,32,15,37,20,3,25,8,
    30,13,35,18,1,23,6,28,11,33,16,38.

The equations for the interior are
tridiagonal with diagonal one. Decompose
the solution as the sum from each endpoint,
the other endpoint set to zero. For one
such solution eliminate successively
from the zero end. Start at the first
interior point with pivot one. At the
next interior point the pivot becomes

    1−w²/previous pivot,

where w is the magnitude of the edge
just crossed. This follows by substituting
the previous equation and multiplying the
two conjugate entries. Every pivot is
at least .875 after an x edge and at
least .4 after a y edge. Indeed

    1−.05/.4=.875,         1−.5/.875>.4,

and y edges never follow each other. The
first pivot satisfies either bound.

Now solve back from the unit endpoint.
Each move to an interior point multiplies
the magnitude by the crossed edge weight
divided by that point's pivot. For clarity,
the pivot bound refers to the edge on the
**other** side of the point, toward the
zero endpoint. The counts through index 1
are as follows.

| Unit endpoint | x factors | y factors | Pivots ≥.875 | Other pivots ≥.4 |
| ---: | ---: | ---: | ---: | ---: |
| 38 | 3 | 4 | 4 | 3 |
| 0 | 9 | 7 | 9 | 7 |

The denominator products thus exceed .037
and .0004 respectively. Therefore

    |p₁|/(xy) ≤ X y³/.037 + X⁴ Y³/.0004
              < .05·.708³/.037 + .05⁴·.5³/.0004 < .5,

contradicting (7). This proves exact
uniqueness at 38 sites.

## How much error allows how much motion?

Fix one list and a minimum q where the
regular grid works and the preceding
uniqueness results apply. Use the signed
gap set S=D∪(−D). In particular no k
in S is zero modulo q. For ε>0 every
design meeting the port requirement has

    |m_k| ≤ 2√ε     for k in S.

Indeed split the corresponding inner
product over the two orthogonal ports.
Each term uses at least one vector of
length at most √ε and the other has
length at most one.

The distance to a regular grid tends
uniformly to zero with ε. Otherwise pass
to a convergent subsequence of doubled
positions and weights with distance bounded
away from zero. The limit has all required
moments zero. Drop zero weights and merge
coincident doubled positions. Since this
still gives a perfect design by 393, the
minimum q forbids any such loss. The limit
is regular, contradicting the distance.

### The first-order test

Permute and rotate to write

    z_j=ω^j exp(i t_j),      a_j=1/q+v_j,       ω=exp(2πi/q)

with the sums of t_j and v_j both zero.
Subtracting the average angle changes the
maximum error by at most a factor of two
from a closest arrangement. Write
T=max_j max(|t_j|,|v_j|) and η=√ε.
For any sequence h write

    F_r(h)=Σ_j h_j ω^(rj).

For a signed gap k of residue r, expansion
in the small angles gives

    m_k=F_r(v)+(i k/q) F_r(t)+O(T²).                       (8)

The finitely many gaps keep the constants
bounded. Suppose every nonzero residue
has at least two distinct signed gaps.
Subtract their formulas to bound F_r(t)
by O(η+T²), then use either formula for
F_r(v). Both zero coefficients already
vanish. By geometric summation

    h_j = (1/q) Σ_{r=0}^{q−1} F_r(h) ω^(−rj).

Hence T=O(η+T²). Since T tends uniformly
to zero, absorb the quadratic term to get
T=O(η). This rate is sharp. Transfer a
small weight τ from one site to another
while keeping the same grid and perfect
projection. Each state moves by O(τ) in
norm by differentiating the square roots
near 1/q. The wrong port therefore has
power O(τ²). Choosing τ a sufficiently
small positive constant times √ε gives
distance τ and meets the requirement.

### A missing constraint at q=38

Suppose instead that every nonzero residue
has at least two signed gaps except 17,
with just −21, and its negative, with
just 21. Require also all three gaps

    −42, −4, 34,           each congruent to 34 modulo 38.

The square of the free angular mode at 17
will appear at 34. To see this, keep the
next terms of (8),

    m_k = F_r(v)+(i k/q) F_r(t)
          + i k F_r(vt) − k² F_r(t²)/(2q)+O(T³),

where products are taken coordinate by
coordinate. Add the two outer equations
and subtract twice the middle one. The
constant and linear terms in k cancel,
giving

    m_(−42)−2m_(−4)+m₃₄ = −q F₃₄(t²)+O(T³).

Thus F₃₄(t²)=O(η+T³). Meanwhile all
coefficients of t except those at ±17
are O(η+T²) by (8). In the identity

    F₃₄(t²)=(1/q) Σ_r F_r(t) F_(34−r)(t)

only r=17 can use two exceptional factors,
since −34 and zero differ from 34 modulo
38. Every other product is O(T(η+T²)).
This gives

    |F₁₇(t)|²=O(η+T³).

The opposite coefficient is the conjugate.
Use the one remaining equation (8) in
each of these residues for v. All squared
coefficient magnitudes are now O(η+T³).
Inversion gives T²=O(η+T³) and absorbing
the cubic term gives T=O(ε^(1/4)).

For sharpness assume the composites have
distinct residues of (n−1)/2 modulo q.
For small positive τ take

    θ_j=2π·17j/q,      t_j=τ cos θ_j,
    v_j=(21τ/q) sin θ_j.

The weights stay positive with sum one.
The arrays have only the two indicated
frequencies. At 17 the coefficients are
F₁₇(t)=qτ/2 and F₁₇(v)=21iτ/2. Thus the
first-order terms in (8) vanish at k=−21
and by conjugation at k=21. All required
moments are O(τ²).

Choose the composite port to project onto
the span of the composite states. Their
Gram matrix G starts at the identity by
the distinct residues, so G⁻¹ has bounded
norm for small τ by continuity. For any
prime state, let h list its inner products
against those composite states. Its power
in their span is h* G⁻¹ h by the projection
formula, obtained by solving G times the
projection coefficients equal to h.
This is O(τ⁴). Composite errors vanish.
Choose τ a small enough constant times
ε^(1/4). Even the weight change at j=1
is a fixed positive multiple of τ, so
the distance attains the claimed order.

This distinction comes from the number
of signed gaps with each residue. It
requires accuracy on every allowed count.
It does not address the large-list limit
of the average score in [400](../400-ports/).

## Finite checks and predictions before scoring

Use standard Python alone, exact integers
and rational numbers. No input tables or
pilots. The [saved results in 398](../398-sorter/bounds.csv)
are known. Rebuild the promises and all
required gap sets independently. Keep
misses, including ties on strict forecasts.
Compare every field, row count, order and
header. Failed requirements, unresolved
cases and disagreements leave affected
results open. The general arguments and
limits above require separate proof review.

### Lists and controls

Recreate all 95 rows of promises from
398 in the same order. Use the three
intervals [N,2N) at N=127,128,129,
discarding multiples of 2,3,5,7. For
each N take the full surviving list then
each single deletion in increasing order.
Retain for this study exactly the 80
settled rows. For these rows the selection
can be made as follows. Select q=22 or
38 when its lower test holds and the grid
works. The lower tests are respectively
gaps 1 to 21 except possibly 17 plus
gap 34, and (1). Require 59 cases for 22
and 21 cases for 38. Check the retained
rows agree with the settled test in 398,
using also its first missing gap bound
and least working regular grid. At **every**
retained 22-site case check gap 29 too
for the equality proof.

Add these three targeted controls in
the following order.

1. Remove both 229 and 137 from the
   original N=129 list. Compare it with
   the single deletions of 229 and 137.
2. Change the range and promise. From
   the original N=129 list remove 163,
   197,221,239,247. Add 103 and 391.
   This is a specified finite list from
   103 through 391, with 137 retained.
3. Use control 2 and also add 281.

Use true prime and composite labels on
these controls. Require all inputs still
pass the same screen and both labels
occur. Predict all three retain the
38-site proof and grid. Test all multiples
of q through the actual largest gap in
each case. In particular the enlarged
range calls for 38,76 and 114.

### Which exponents apply?

Save 83 rows in `designs.csv`, first the
80 original choices then controls 1,2,3.
Use these fields.

* Control number (0 on original choices),
  N (129 on control 1 and 0 on 2,3),
  single removed count or 0, minimum and
  maximum allowed count, prime and
  composite totals.
* Size of D, largest scaled gap, certified
  q (0 if neither test and grid match),
  number of distinct composite residues
  of (n−1)/2 modulo q.
* Number of nonzero residue classes with
  fewer than two distinct representatives
  in S, and number of signed gaps congruent
  to 17 modulo q.
* Number of prime and composite pairs at
  gap 55, then the prime and composite in
  the pair if unique (both 0 otherwise).
* A denominator 2 or 4 for the proved
  exponent in ε or 0 where open. Use 2
  only for full signed coverage in the
  first-order test. Use 4 only at q=38
  with exactly the two singleton classes
  specified above, the three signed gaps
  of the second difference and distinct
  composite residues. Require all applicable
  uniqueness conditions before either.

On a control without a certified q give
zeros in the residue fields. Require both
original 22-site cases N=127,128 and the
original 38-site case N=129 to have no
missing second representative. Predict
this also for all settled 22-site deletions.

Among original 38-site cases predict
exponent 1/4 only on removing 137, with
all others 1/2. Predict the single pair
at gap 55 on the original list is 137
and 247. Predict that removing 137 removes
only 55 from D, and that first removing
229 leaves both these sets D unchanged.
On controls 1,2,3 predict exponents
1/4,1/4,1/2 respectively. At control 2
predict no pair at gap 55 and at control
3 predict a single pair, 281 and 391.
The controls were designed by hand around
these differences. No special role for a
physical constant is assumed.

The driver uses direct classroom labels,
takes absolute differences then signs them
and tests multiples. The checker uses a
sieve, looks for each possible signed
offset by set intersection and checks
the grid by reduced residue sets of the
two labels. For each nonzero residue it
can enumerate all its possible lifts in
the signed gap range. Recheck all terms
of the second difference when invoked,
including that 17+17 is the only way
to get residue 34 from the two exceptional
residues and the linear terms vanish in
the proposed perturbation.

### Path and arithmetic checks

In `paths.csv` give 23 rows. Start at
38, then at 0. For each take the successive
edges on the displayed path to 1 inclusive.
Give unit endpoint, start and end vertex
of the edge, the crossed edge length (17
or 22), the length on the other side
of the arrival vertex, its pivot lower
bound and the product of these lower bounds
so far from this endpoint, as reduced
fractions. Check both edge and pivot counts,
the products and final inequalities. The
driver follows neighbors in the graph of
distances 17,22. The checker steps around
the cycle modulo 39 and locates index 1.

Check the full index patterns of rows i,
i+17,i+22,39+i for 0≤i≤6 using (1),
both single nonzero cases, the six-vector
submatrix including all forced zero pairs,
and the two endpoint cubic bounds, concavity
and transfer estimates in the proof.
Require these additional exact identities,
with X=x² and Y=y²,

    a=2xy+X d,     b=a−cd,     ab+c²=1,
    a+cr=r,        a+c/r=r−c²/(xy),
    xy(a−cr)=X(1−2c),      xy(a−c/r)=H,
    H−c²=X(1−2c),
    c²(1−X)(1−Y)−H(X+Y−2XY)
        =Y [Y−(2−3X)Y²−X(3−4X+X²+2XY)].

The driver checks them by exact rational
substitution at x,y independently from
1 through 13. After multiplication by xy
all displayed differences are polynomials
of degree at most twelve in each variable
directly from the definitions. The grid
therefore suffices as in 398. The checker
uses integer polynomial coefficients after
clearing the monomial denominators, or
equivalently sparse Laurent polynomials.
Expect seconds per pass.
