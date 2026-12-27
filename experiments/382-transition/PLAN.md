# 382 · Why does the fastest pattern change?

On two copies of a stationary dip, one dip
deepens as the other fills in the fastest
growing motion. [376](../376-periods/)
shows this alternation can lose on longer
rings. [379](../379-fastest/) shows it wins
on every even repetition of one particular
deep dip. We ask how the winner changes as
the wave shape varies between the two cases.

## Predictions

* A single real number R from **one cell**
  tells exactly which phases beat alternation
  on every ring. For even m the threshold for
  any faster motion is R>4 sin²(π/m).
* We can join the near-uniform one-turn waves
  of 376 to the 8π dip along a family of
  one-turn waves. Every fixed even m≥4
  changes winner at least once on the way.
  We leave the location and uniqueness of
  the switch in wave shape open.
* At R=0 on long rings, the gap between
  alternation and the closest other motions
  shrinks like **1/m⁴**. On the side R<0
  it shrinks like 1/m². A choice of shape
  depending on m gives differences of order
  1/m⁶ in the other direction.

Use the damped wave with fixed γ>0 in
[379](../379-fastest/PLAN.md#start-with-the-alternating-direction).
As there, fastest means the largest growth
rate in the linear equation, assuming the
mode is excited. This leaves the subsequent
nonlinear motion and turn count open.

## One cell and all possible angles

Use a smooth stationary field Q with positive
nonconstant length and positive current j.
Its squared length ρ has least period T.
The base phase advances by Φ over T. Use
only rings on which m cells close the wave.
In this plan R will denote a scalar test
value, and the length of Q is √ρ.

Use the alternating field P of 379 with
spatial eigenvalue −y, y=y_B in 376.
It never vanishes. Set

    h=|P|,    w=h²,    g=2φ′/h,    φ=arg P,
    V=3ρ−1+y−2(Q·P)²/w−3φ′².

The real spatial operator is

    M X=−X″+(ρ−1)X+2(Q·X)Q.

Describe X by its two coordinates (ha,b)
in the frame along P and perpendicular to
it. Complexify the two real entries, as in
[379](../379-fastest/PLAN.md#a-test-in-the-frame-of-p).
A phase factor ζ per cell in the base frame
becomes ξ=−ζ here. On m cells ζ^m=1.
Allow all unit ξ in the one-cell comparison.
Use H¹ functions a,b with values at T equal
to ξ times those at zero. Write

    ξ=exp(iν),    z=2−2 cos ν=4 sin²(ν/2),   0≤z≤4.

The two conjugate choices give the same
spectrum and only ξ=1, or z=0, represents
alternation. The form of M+y and the squared
norm are

    E=∫ [w|a′−g b|² + |b′|² + V |b|²],
    N=∫ [w|a|² + |b|²].                                      (1)

Write d(z) for the lowest eigenvalue of
this shifted problem. On any ring where
the phase is available, d(z)<0 means a
faster motion than alternation. Indeed
−y+d(z) gives growing exponent

    λ(y−d(z))=(√(γ²+4(y−d(z)))−γ)/2

when y−d(z)>0. The function λ is strictly
increasing, with finite positive derivative
at y>0.

These lowest eigenvalues are continuous
in z and in smooth families of cells. As
in [376](../376-periods/PLAN.md#compare-the-limiting-spatial-eigenvalues)
rescale the cell to a fixed interval and
remove the phase condition by the factor
exp(iνx/T), 0≤ν≤π. The form and norm then
vary continuously as forms on H¹. On
compact parameter neighborhoods w and T
are bounded above and away from zero.
Unit minimizing vectors are bounded in H¹
by (1) and a uniform test value. Inserting
each minimizer into the nearby problem
proves continuity. Existence and discrete
spectrum follow as in 376.

### Exclude hidden faster branches

At ξ=1, (1) is nonnegative and its kernel
consists just of a constant and b=0.
Indeed the two alternating negative spatial
eigenvalues of 376 are −y_B<−y_A. At ξ=−1
the lowest is −y_C>−y_B before shifting,
so (1) is strictly positive. These facts
use the [count](../376-periods/PLAN.md#count-all-growing-directions)
and [strict comparisons](../376-periods/PLAN.md#the-two-columns-for-every-root)
of 376. For a closing ring of odd size take
twice as many cells to include both phases.

For ξ≠1 we can make the first square vanish
for any b by solving a′=g b. Set a(0) equal
to ∫g b divided by ξ−1. Thus at ξ=−1 the
form of L=−∂xx+V on b is strictly positive.
In particular it is strictly positive on
functions vanishing at both endpoints.
Those functions belong to every phase.
At any ξ≠1 the extra condition b(0)=0
therefore gives E>0 for every nonzero pair.
Even if b is identically zero, a nonzero
constant a is forbidden in this phase.

That one condition costs only one dimension.
Hence there is at most one nonpositive
eigenvalue of (1), including multiplicity,
for each ξ≠1. At ξ=1 this is already known.

## A quadratic in the angle variable

At shifted eigenvalue D use momenta
s=w(a′−g b), v=b′. Integration by parts
in (1) gives

    a′=s/w+g b,           b′=v,
    s′=−D w a,            v′=(V−D)b−g s.                     (2)

Both momenta have the endpoint factor ξ,
by varying both endpoint values freely at
zero. Conversely a solution with all four
endpoint conditions is an eigenfunction.
Use U(D) for the matrix mapping all four
initial values to their terminal values.
Its entries are real for real D. They are
analytic in D by successive integration of
the system. On bounded sets of coefficients
the term with n integrations is bounded by
the nth power of a constant times T to the
nth power divided by n!. The same argument
applies to analytic variation in a cell
parameter on a fixed interval by extending
locally to complex values.

The coefficient matrix of (2) has trace
zero, so det U=1 by differentiating the
determinant. Also U preserves the skew form

    a₁s₂+b₁v₂−s₁a₂−v₁b₂.

Differentiate this expression using (2).
Thus U⁻¹ is similar to U transposed. The
characteristic polynomial has leading and
constant coefficients one, and coefficients
of ξ³ and ξ equal to −tr U and −tr U⁻¹,
which are equal. Dividing by ξ² gives a
real quadratic

    f(z,D)=det(U(D)−ξ Id)/ξ²
          = z² + A(D)z + B(D),                              (3)

since ξ+ξ⁻¹=2−z. Its zeros in D are exactly
the shifted eigenvalues at that phase.

### Sign and simple zeros

For every z, f(z,D)>0 when D<d(z). To fix
the sign, take D<min(0,min V) and deform
w continuously to one, g and V to zero by
linear interpolation. Throughout, E−D N
is positive for all nonzero pairs and U
still preserves the skew form. Thus f stays
real and never vanishes. At the end we
have two independent copies of u″=−D u,
giving

    f(z,D)=[2 cos ν−2 cosh(T√(−D))]² > 0.

Continue in D below the lowest eigenvalue.

At a simple eigenvalue D₀ the determinant
in (3) has nonzero D derivative. Here is
the argument. The matrix U(D₀)−ξ Id has
rank three and its kernel is spanned by
some nonzero initial vector q. If the
derivative vanished, U′(D₀)q would lie
in its range. Indeed choose q as the first
column of an input basis. Only differentiation
of that zero image contributes to the
derivative of the determinant. We could
then choose u satisfying

    (U(D₀)−ξ Id)u=−U′(D₀)q.

Differentiate the solution with initial
vector q in D and add the solution at D₀
with initial vector u. The new pair Y has
the required endpoint conditions including
momenta. Differentiating the eigenvalue
equation gives

    (M+y−D₀)Y = X,

where X is the nonzero eigenfunction
from q in the same coordinates. Pairing
with X contradicts self-adjointness in
the norm of (1). Hence the zero is simple.
At a simple lowest eigenvalue f_D<0 by
the sign below it. In particular

    B(0)=0,          B′(0)<0.                                (4)

### Compute just one number

Let S be the transfer on (b,b′) for
−b″+Vb=0 across one cell. Put

    R=2−tr S.

At D=0, s is constant in (2). Ordering
the data as s,(b,v),a gives triangular
blocks with diagonal 1,S,1. Since det S=1
by the constant Wronskian,

    f(z,0)=(1−ξ)² det(S−ξ Id)/ξ² = z(z−R).                 (5)

Now d(4)>0 gives R<4. For each 0<z≤4,
the sign of d(z) is exactly the sign of
z−R. Indeed if d(z)>0 then f(z,0)>0. If
d(z)<0 the simple zero at d(z) changes the
sign to negative and the one-dimension
bound excludes any further zero through
D=0. A zero at D=0 must itself be the
lowest eigenvalue.

Equivalently R=0 is the point where the
lowest **periodic scalar** eigenvalue of L
is zero. On the periodic space the form of
L is positive on the same subspace with zero
endpoint values, so again at most one
nonpositive eigenvalue is possible. The
zero equation has a periodic solution
exactly when tr S=2. Moreover a negative
lowest periodic scalar eigenvalue stays
negative at small nonzero angles, by
continuity. There the square cancellation
gives d(z)<0, so R>0. For a positive lowest
scalar eigenvalue the same comparison gives
d(z)>0 at small nonzero angles, so R<0.

For even m the first positive z is
4 sin²(π/m). This proves the predicted
criterion. At equality the first other
angle ties alternation. For any m the test
counts every phase beating alternation,
one real dimension per factor after pairing
conjugates. The comparison value −y is
available on odd rings only by looking
at a doubled ring.

### How many different winners can tie?

For all angles together the minimum of d(z)
is attained at just one z, counting opposite
angles together. Indeed set D to that minimum.
Then f(z,D)≥0 for all z, with equality at
each minimizer. A monic quadratic is strictly
negative between any two distinct roots.
On a finite set of available z the same
argument allows at most two distinct winning
z values, necessarily adjacent on that list.
This argument uses the sign below the
spectrum even if the minimum on the finite
list is positive.

## At the transition

For a given cell, near z=0 the lowest branch
d(z) is the unique small root in D of (3).
Use (4), continuity and the implicit function
theorem. The same holds uniformly near that
cell in any smooth family. By (5) this gives
an exact factorization

    d(z)=C(z) z(z−R),        C(0)=−1/B′(0)>0.                (6)

Indeed subtract f(z,0) from f(z,d(z))=0.
The reciprocal of C is the average of
−f_D(z,s d(z)) for 0≤s≤1. Thus C is smooth
and strictly positive nearby, including
where the two factors vanish.

Since z=ν²−ν⁴/12+O(ν⁶), the leading term
of d is −C(0)R ν² for R≠0. At R=0 the
coefficient of ν² vanishes and the first
term is C(0)ν⁴. For each fixed cell with
R≤0, the branch therefore increases strictly
for small positive z, and d is positive
away from zero. All other angles outside
any such neighborhood have a uniform
positive lower bound by compactness.

Consequently on sufficiently large even
rings the nearest pair of angles to
alternation gives the next spatial eigenvalue.
The second eigenvalue at z=0 has a fixed
positive gap. On odd rings the nearest
pair wins outright. Set ν_m=2π/m on even
rings and π/m on odd ones. The gap to the
alternating spatial reference satisfies

    d(2−2 cos ν_m) ∼ −C(0) R ν_m²       if R<0,
    d(2−2 cos ν_m) ∼  C(0) ν_m⁴         if R=0.

For a gap in growth rates multiply the
leading terms by 1/√(γ²+4y).

### How the winning angle moves away

Consider cells tending to any critical
cell with R=0 through cells with R>0.
Use a star to mark that limiting cell.
When all angles are available, the minimum
of d lies strictly inside (0,R) by the
sign rule. There d′=0. From (6) and the
uniform bounds on C, its reciprocal and
its z derivative we have

    z_best=R/2+O(R²),         |ν_best| ∼ √(R/2),
    d(z_best) ∼ −C_*(0) R²/4.

Here the continuous angle comparison gives
the limit of the best values on longer and
longer closing rings at fixed shape, since
their angles become dense and d is continuous.
Finite rings use the discrete test (5).

### Tune the shape to the ring

Fix a positive integer k. Suppose along
even m tending to infinity we can choose
cells approaching a critical one with

    R=(2πk/m)².

On such a ring take the pair of angles
ν=±2πk/m measured from alternation. Then

    z_k=4 sin²(πk/m)=R−R²/12+O(R³),
    d(z_k) ∼ −C_*(0) (2πk/m)⁶/12.                            (7)

Those two motions barely beat alternation.
For k=1 they are the only faster ones for
large m since z₂/R→4. For any fixed k
there are exactly k faster pairs for large
m since z_(k+1)/R→(1+1/k)²>1. For k>1 the
closer pairs beat alternation by order m⁻⁴,
so (7) concerns the last pair that gets
through. We next show such choices exist.

## A continuous family of one-turn cells

Here write A₀,B₀,C₀ for the stationary
roots called A,B,C in 376. Set

    t=(B₀−A₀)/(C₀−A₀),       a=A₀/(C₀−A₀),
    l=2/(3a+t+1),            (A₀,B₀,C₀)=l(a,a+t,a+1).

Take 0<t<1 and a>0. The roots sum to two.
Use a new coordinate u increasing from 0
to π over a cell. Put

    ρ=l(a+t sin²u),     dx/du=√(2/l)/√(1−t sin²u).

This gives ρ′²=2(ρ−A₀)(B₀−ρ)(C₀−ρ).
Differentiate off the turns and extend by
continuity to get the radial equation for
√ρ. Integrate the base phase with derivative
j/ρ, where j=√(A₀B₀C₀/2). This constructs
the stationary wave. By symmetry the advance
Φ in one cell is

    2√(a(a+t)(a+1)) ∫₀^(π/2) du / [(a+t sin²u)√(1−t sin²u)].

Set tan v=√((a+t)/a) tan u. Then

    Φ=2√(a+1) ∫₀^(π/2) [1−a t sin²v/(a+t cos²v)]^(−1/2) dv.

At fixed t this increases strictly with a,
with positive derivative. Its limit at zero
is π by dominated convergence using t<1,
and it tends to infinity with a. Hence
there is exactly one a(t) for Φ=2π. This
choice is real analytic on 0<t<1. The
integrands are locally analytic with
denominators bounded away from zero on
the compact integration interval, and the
implicit function theorem applies. At
t=0 the formula gives a(0)=3, so the roots
tend to 3/5,3/5,4/5.

This construction includes the 8π example,
since its roots give one such t and phase.
The uniqueness here concerns a at fixed t.
It uses no assumption about monotonicity
of T or R. Along this family both transfer
matrices vary analytically in t in the
interior. Indeed in the formulas of
[379](../379-fastest/PLAN.md#the-length-and-rotation-of-p)
w, φ′ and (Q·P)² are algebraic in ρ and
the parameters, with w positive. Substitute
the coordinate u into (2) and the scalar
system to use fixed endpoints. This proves
the asserted analytic dependence of R.

### Where does R start?

At the uniform limit use [376's Fourier
calculation](../376-periods/PLAN.md#compare-the-limiting-spatial-eigenvalues)
in the frame of Q. At fixed angle 0<ν≤π
the absolute frequency ratios up to one
are 1/2±ν/(2π), since the original factor
is −exp(iν). Additional ratios beyond one
give positive lower-branch values. With x
the square of a frequency ratio the lower
eigenvalue at the limit is

    E(x)=(2x+3−√(9+16x))/5.

The alternating eigenvalue tends to E(1/4).
To beat it one needs

    1/4 < x < (√13/2−1)².

Indeed equate the two values of E by
squaring with positive right side and
use the minimum at x=7/16. Only the plus
frequency ratio can beat alternation, and
it does so exactly for ν<π(√13−3). Beyond
that angle all values are strictly higher.
Use 376's convergence at each fixed phase.
Then (5) traps R as t tends to zero,

    R → R₀=4 sin²(π(√13−3)/2)>2.                            (8)

For any two angles bracketing this strict
interior cutoff, the corresponding two
z values bracket R for sufficiently small
t. The inequality follows from √13>7/2.

At the 8π dip R<0 by the positive scalar
bound of 379. Therefore every R between
zero and R₀, excluding only R₀, is attained.
In particular each even m≥4 crosses its
first positive z, since z₁≤2. There are
only finitely many roots of any of these
level equations up to the 8π example, since
R is analytic and nonconstant in the
interior and the limit at zero is strictly
above the levels. At least one crossing
changes sign. For (7) take the first point
with R=0 and approach it from below in t.
The intermediate value theorem gives the
required small positive levels arbitrarily
close to this point. No uniqueness of that
choice or simple crossing in t is needed.

## Checks and challenges before scoring

Use standard Python, integers and fractions.
No pilots or input tables. Compare every
field, order and row count. Retain every
miss including equality in a strict forecast.
An unresolved comparison or disagreement
leaves the affected conclusion open. The
finite work tests identities, thresholds
and the angle factors in (7). It does not
integrate the transfer equation to locate
the critical shape. The operator argument,
continuation and asymptotics need proof
review.

### Identities

Check the trace and preservation of the
skew form for the matrix in (2), treating
1/w, g, D w and V−D as independent. For
(3) multiply the normalized quadratic in
2−ξ−1/ξ by ξ² and recover the reciprocal
polynomial with arbitrary trace and middle
coefficient. Check the factorization in
(5) for arbitrary scalar trace after clearing
the same denominator. Check the coefficient
−1/12 through degree three in R when
z=R−R²/12+R³/360 is substituted in z(z−R).
Check the two roots of the squared equation
E(x)=E(1/4) with (√13)²=13. The driver
uses polynomial coefficients. The checker
may use the four coordinate vectors for
the bilinear identity and evaluation at
five distinct values for each polynomial
variable of degree at most four. For the
degree-six product use seven values and
interpolation, or direct series multiplication.

### Thresholds along the family

For m=4,6,…,128, let z_j=4 sin²(πj/m)
for j=1,…,m/2 and let K be the largest
j with z_j<R₀. Require 1≤K<m/2 and
z_K<R₀<z_(K+1). Hence exactly K pairs
beat alternation close enough to the
uniform end, for that fixed m. Each of
the K distinct positive values z₁ through
z_K is attained by R on the way to the
8π dip. The value z₁ is the threshold
for alternation to beat or tie all others.

In `critical.csv` save 63 rows with m, K
and lower and upper bounds for each of
z₁, R₀−z_K, z_(K+1)−R₀ in that order.
Find K by scanning z_j in the driver.
The checker uses squared integer comparisons
for K=⌊m(√13−3)/2⌋ and checks the adjacent
thresholds. Predict 2.65<R₀<2.66 and the
smallest distance to either adjacent
threshold uniquely at m=76. Require K
to increase by zero or one at each step
and to equal one at m=4 and 6.

### Close comparisons for a changing shape

For k=1,…,8 in order and within each
m=64,128,256,512,1024, set R=(2πk/m)².
Require 0<R<R₀ so a cell attaining this
level exists. In `patterns.csv` save 40
rows with k,m and lower and upper bounds
for each of

    R,      R−z_k,      z_(k+1)−R,
    U = 12 z_k (R−z_k)/R³.

U measures the approach of −f(z_k,0) to
R³/12. Predict exactly k faster pairs in
every row, with no tie against alternation.
Test via both signed margins above. Predict
.9<U<1 and strict increase of U with each
doubling of m at fixed k.

### Precision

Save lower and upper bounds as integers
in trillionths rounded outward, retaining
exact endpoints. Require ordered bounds
and use the stored bounds for comparisons
of stored values. Use intervals with at
least 128 fractional bits of accuracy,
rounding outward if limiting precision.
Refine until comparisons and required
roundings are certain.

Bound π/4 by 4 atan(1/5)−atan(1/239)
in the driver and atan(1/2)+atan(1/3)
in the checker. For √13 use integer
square roots and bisection respectively.
For z_j and R₀ use sine and square in the
driver, and twice one minus cosine at
the doubled argument in the checker.
Use alternating series with next-term
error when terms decrease. Use monotonicity
to bracket endpoint arguments. Handle
j/m=1/6,1/4,1/3,1/2 by the exact values
z_j=1,2,3,4. Check adjacent output-grid
points in the checker.
