# 398 · Why does adding one count cost sixteen more sites?

[393](../393-gaps/) determined 57 of 60
minimum site counts for a perfect sorter.
The three open rows use the screened
lists in [N,2N) for N=127,128,129.
At all three, the screen discards multiples
of 2,3,5 and 7. The last step from N=128
to 129 just adds the prime **257**.

Keep the same instrument. A single pure
wave has an unknown count on the list.
Collect it at s positions y_j in laps
with positive weights a_j adding to one.
The amplitude at site j is √a_j times
exp(2πi n y_j) for count n. The device
may use all labels to design a fixed
orthogonal projection. It must send all
power into the prime port for each prime
and all power into the other port for
each surviving composite.

We predict the three exact minima
**22, 22 and 38**, even with arbitrary
positions and weights. At 22 sites in
the first two cases we also predict
equal weights and a regular grid after
doubling positions. We leave uniqueness
of the optimal design at 38 open.

## What has to vanish?

Use the scaled cross-label gap set

    D={ |p−c|/2 : p prime, c surviving composite }.

Every count on the lists is odd. Write

    z_j=exp(4πi y_j),     m_k=Σ_j a_j z_j^k.

By [393](../393-gaps/PLAN.md#an-elementary-test-on-any-two-finite-lists),
the condition is exactly m_k=0 at k in D.
Indeed these sums and their conjugates
are the cross inner products, so the two
spans must be orthogonal and that suffices.
Equal weights on q equally spaced doubled
positions work if and only if no multiple
of q lies in D, by geometric summation.

The key arithmetic claims, to be checked
directly, are as follows.

* Each D has every integer from 1 through
  37 except 17 and 22. Gap 38 is missing.
  Each has gaps 39 through 43, 45 and 51.
* Gap 44 occurs only at N=129, from the
  single pair 257 and 169. It is the only
  addition to D from N=128 to 129.

The largest scaled gap is at most 64, so
the grids claimed above work. The difficulty
is ruling out smaller irregular designs.

### Use all the inner products

Write T on consecutive indices 0,…,l−1
with entry m_(j−i) in row i, column j.
This is a Gram matrix of the l vectors
with entries √a_h z_h^j. Its diagonal is
one. Its rank is at most s and it is
positive semidefinite, meaning every vector
has a nonnegative quadratic form. A zero
form gives a dependence of the vectors,
so a null vector padded by zeros still
gives zero in **every** new row if we
enlarge the matrix.

For the rest of the proof put

    x=|m₁₇|,       y=|m₂₂|,       z=|m₃₈|.

At indices 0,17,34 the end vectors are
orthogonal by gap 34. The middle unit
vector has inner products of magnitude x
with both, so 2x²≤1.

## Why 22, and the equality case

Assume only that D includes 1 through 21
except possibly 17, and includes 34.
Take l=22. The only possible off-diagonal
terms are five disjoint pairs at distance
17. Each two by two block has determinant
1−x²≥1/2. Thus the rank is 22.

Assume also gap 29 and s=22. At l=23
there must be a nonzero null vector p.
The new column 22 can be coupled only
to 5 and 0. All unchanged blocks have
full rank, so p is supported on 17,0,22,5.
We need p₂₂≠0 by the previous paragraph.
Row 17 gives p₁₇=−conj(m₁₇)p₀, and row
5 gives p₅=−m₁₇ p₂₂. If p₀=0, row 22
would give (1−x²)p₂₂=0. Thus p₀≠0.
Now apply row 34 to these same coefficients.
Distances from 0,22,5 are 34,12,29, all
forced zeros. This leaves

    conj(m₁₇) p₁₇ = 0,

so x=0. At l=22 all columns are orthonormal.
By the square matrix argument of 393 the
weights are 1/22 and the doubled positions
are equally spaced up to rotation. Each
site can use either lift from its doubled
position independently.

## Why 38

We will use just the following gaps in D.

    {1,…,45} minus {17,22,38}, together with {51}.          (1)

First we have

    x < .62,      y < .708.                                  (2)

The second follows from gap 44 as before.
For the first use the four indices
0,17,34,51. Gaps 34 and 51 force zeros,
leaving a tridiagonal matrix. Its determinant
is 1−3x²+x⁴ by expansion along the last
row, so this quantity is nonnegative. On
0≤x²≤1/2 it decreases in x² and is
negative at x=.62.

Take l=38. If x=0, distance 22 gives
only disjoint pairs. If y=0, distance 17
gives chains of at most three vertices.
All blocks then have full rank by (2),
since even the three by three determinant
1−2x² is positive.

Suppose both magnitudes are positive and
the matrix is singular. Join indices when
their distance is 17 or 22. The graph is
one path. Indeed, on 0 through 38 these
distances give the cycle stepping by 17
modulo 39, since 17+22=39 and 17 shares
no factor with 39. Delete index 38.

### A null vector on the path

Take a nonzero null vector p. Write

    p_j=h_j u_j,       u_j=|p_j|.

The nullspace has dimension one since
the value at one end of the path determines
every subsequent value, using one row at
a time. To see that every u_j is positive,
keep the magnitudes and choose phases along
the path so every off-diagonal contribution
to the quadratic form is negative or zero.
This gives the smallest form at those
magnitudes. It must still be zero by
nonnegativity. The resulting magnitudes
therefore satisfy at each vertex

    u_i = x Σ_{|j−i|=17} u_j + y Σ_{|j−i|=22} u_j.          (3)

The sums stay on the path. A zero would
propagate throughout. Thus every edge
had its minimizing phase already, since
any larger contribution would make the
original form positive. Fix h₀=1 by a
common rotation. On all such edges,

    h_(i+17)=A h_i,       A=−conj(m₁₇)/x,
    h_(i+22)=B h_i,       B=−conj(m₂₂)/y.

Also u_(37−i)=u_i. Indeed reversing the
indices and conjugating preserves the
nullspace and the norm.

### What the next rows force

For i=0,…,6 take row 39+i against p.
Only its columns i+1,i+17,i+22 can
contribute, at respective distances
38,22,17. Hence

    conj(m₃₈) h_(i+1) u_(i+1)
        = A B h_i (y u_(i+17)+x u_(i+22)).

This gives z>0 and

    z u_(i+1) = y u_(i+17)+x u_(i+22).                    (4)

The ratio h_(i+1)/h_i is constant, say ρ,
so h_i=ρ^i through i=7. Use two walks
on the path.

    0,22,5               gives   ρ⁵=B/A.
    0,17,34,12,29,7      gives   ρ⁷=A³/B².

Thus A=ρ¹⁷ and B=ρ²², which fixes h_i=ρ^i
on the entire path. Also conj(m₃₈)=zρ³⁸.
Now row 38 reads, after dividing by ρ³⁸,

    z u₀ = x u₂₁ + y u₁₆ = x(x+y) u₄.                    (5)

Here 21 and 16 are opposite ends of the
path, so u₁₆=u₂₁ and u₂₁=x u₄ by (3).

### Two equations for z

Write

    r=x/y,       c=x²−y²,       d=(1−x²−y²)/(xy),
    a=r(1−c),                   b=(1+c)/r.

Then b=a−cd. For i=0,…,6 put

    f_i = r u_(3−i)       for i≤3,
          0               for i=4,
          u_(i−5)         for i≥5.

By (3) and reflection,

    u_(i+17) = x u_i + y f_i,
    u_(i+22) = y u_i + x u_(i+5).

Indeed for i≤3 the other neighbor of
i+17 is i+34, the reflection of 3−i.
Substitute into (3) at i, then into (4),
to obtain

    u_(i+5) = d u_i − f_i,
    z u_(i+1) = a u_i − c f_i.                              (6)

The second equation at i=1 gives
(z+cr)u₂=a u₁. At i=6 it gives

    z(d u₂−r u₁)=a(d u₁−r u₂)−c u₁.

Eliminate d z u₂ by the i=1 relation to
obtain (z−c/r)u₁=b u₂. Multiply the two
relations. Since u₁ and u₂ are positive,
(z+cr)(z−c/r)=ab=1−c². Thus

    z²+c² z/(xy)=1.                                        (7)

For the other equation put e=x(x+y).
By (5) and (6) at i=4,

    u₄=z u₀/e,      u₅=a u₀/e.

Using (6) at i=0,3 gives

    r u₃=(d−a/e)u₀,      z u₄=a u₃−cr u₀.

Therefore

    z² = e [(1−c)d−cr] − a²/r
       = 1−2x(x+y)+y(x+y)c−r c².                          (8)

At x=y, (7) and (8) already contradict
each other since x>0. Otherwise subtract
them to obtain

    z = x² + xy (2x−yc)/[(x−y)²(x+y)].                    (9)

### A moment cannot exceed one

We finish by showing that (9) would force
z>1. For the nonnegative matrix on the
right of (3), the largest row sum is at
least one by taking the index of maximum
u_i. The same reasoning holds for its
square.

* When x<y, no vertex meets two y edges.
  Thus x+y≥1. Since y<.708 we have
  x>.292, y≥.5 and xy≥y(1−y)>.206.
  Also y−x<.416 and
  (y−x)²(x+y)≤(2y−1)²<.174, since that
  product decreases in x for x<y. Then

      z = x² + 2x²y/[(y−x)²(x+y)] + xy²/(y−x)
        > .292² + 2·.292·.206/.174 + .206·.5/.416 > 1.

* When x>y the largest row sum is at
  most 2x. No x edge can join two vertices
  both meeting two x edges, since that
  would require four indices in progression
  of step 17. Thus the largest row sum
  of the square is at most 2x(x+y).
  At a vertex with two x edges use the
  neighbor bound x+y. Everywhere else
  use its own bound x+y and neighbor
  bound 2x. Hence x≥.5 and

      y≥1/(2x)−x>.186,      xy≥.5−x².

  Thus (x−y)²(x+y)<.434²·.806<.152 by
  increasing x to .62 and decreasing y
  to .186. Also yc=y(x²−y²)≤2x³/(3√3)
  by differentiation, giving yc<.1.
  For x≤.6, (9) now gives

      z > .25 + .14·.9/.152 > 1.

  For x≥.6 it gives

      z > .36 + .1156·1.1/.152 > 1.

But z is the magnitude of a weighted
average of unit complex numbers. This
contradiction proves full rank 38 under
(1), hence s≥38. All three lower bounds
use the exact port condition, without any
spacing restriction on the original sites.

## Finite checks and predictions before scoring

Use standard Python only. No numerical
pilots or input tables. The three base
counts, earlier bounds and grid sizes
are known from 393. The gap pattern,
deletion predictions and algebra here
use hand derivations. Check every field,
header, row count and ordering. Retain
misses including ties on strict forecasts.
If a required check fails or the programs
disagree, leave the affected result open.
The proof arguments require review.

### Which constraints change?

Take N=127,128,129 in order. In `holes.csv`
give 192 rows in that order and then
increasing k from 1 through 64. Give N,k,
the number of pairs with p−c=2k and the
number with c−p=2k. Include the zero counts.
Check the sum against the product of the
two list sizes, the gap claims above through
45 and at 51, and the single source of
gap 44. Require the only change of membership
in D on passing from N=128 to 129 to be
the addition of gap 44. Also check the
screened lists themselves change exactly
by 257 at this step.

In `bounds.csv` take each N in the same
order. Give the original lists first and
then remove each single allowed count in
turn, in increasing order, restoring the
others. Expect 31,30,31 allowed counts
respectively, giving 95 rows including
the unchanged cases. Give

* N, removed count or zero, remaining
  prime and composite counts, size of D,
* first missing m, lower bound from 393
  (m+1 if a multiple occurs, else m),
* 0 or 1 for whether the 22-site lower
  bound applies by its stated gap test,
  then the same for the 38-site test (1),
* the largest of the applicable lower
  bounds, the smallest working equal grid
  size q, and a 0 or 1 for whether this
  settles the minimum.

Require both labels nonempty. Require the
lower bound at most q. After deleting a
count require no new gaps or increase in q.
In the base rows require the original
393 bounds and grid sizes, the 22-site
test including gap 29, and the 38-site
test for N=129. For any remaining gap
between lower and upper bounds make no
claim of optimality.

At N=129 forecast that exactly 20 single
deletions retain the hypotheses (1).
Forecast the **only** reductions in q
on this list will be to

* 22 on deleting 169 or 257,
* 31 on deleting 191 or 253,
* 33 on deleting 181 or 247.

Test these three sets and the number of
decreases separately. Predict that both
deletions giving 22 still allow the
equality proof. The latter requires gap
29 as well as the 22-site test.

Use direct classroom labels and a loop
over all prime and composite pairs in the
driver, updating the gap counts when an
input is omitted. Test integer multiples
for each candidate grid. In the checker
use a sieve, rebuilding each D by testing
possible offsets in both directions.
For q check disjoint residues of (n−1)/2
modulo each size directly, starting at one.
Recompute the hypotheses of both bounds.

### Arithmetic controls on the proof

In both programs rebuild the graph at
l=38. Check each degree and the full path
order by starting at 21 and ending at 16,
its reversal by j↦37−j, both phase walks,
the lack of adjacent double x vertices
and the neighbor formulas used in (3)–(6).
Check all needed gap indices in rows
38 through 45 from (1) and the 22-site
block and row 34 separately. Enforce the
strict numerical estimates in (2) and
the last case split by integer or rational
comparisons, squaring positive quantities
if necessary.

Check the algebraic simplifications at
xy≠0. Define

    L=e[(1−c)d−cr]−a²/r,
    R=1−2x(x+y)+y(x+y)c−rc².

Require the following exact identities.

    a=2xy+x²d,       b=a−cd,       ab=1−c²,
    (z+cr)(z−c/r)−ab = z²+z c²/(xy)−1,
    L=R,
    xy(1−R)=x² c²+xy(2x−yc)(x+y).

The driver uses sparse Laurent polynomials
in x,y,z with integer coefficients. The
checker substitutes positive integers
1 through 13 for x and y and 1,2,3 for z
in every combination using exact fractions.
Indeed multiplying the differences by xy
clears all negative powers, and each result
has degree at most twelve in each of x,y
and at most two in z. This follows directly
from the definitions of a,b,c,d,e,r. Thus
the grid suffices by the root bound for
polynomials in one variable applied to
each coordinate in turn. These are checks
on identities, independent of the physical
range (2). Expect seconds per pass.
