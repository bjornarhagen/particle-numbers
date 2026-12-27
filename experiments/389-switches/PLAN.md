# 389 · Which ring sizes change winner?

[386](../386-crossing/) finds the unique
shape where R changes sign. For any even
number m of cells, however, alternation
starts winning at the **positive** level
4 sin²(π/m). Can the winner switch back?
Which competing motions can beat alternation
at all?

## Predictions

* At every fixed phase advance Φ>π per cell,
  R decreases with strictly negative derivative
  along the entire nonconstant family, on
  both sides of zero. Each positive level
  below the limiting value at uniform length
  is crossed exactly once.
* Take m cells and a total of n turns,
  with 2n>m. On an even ring alternation
  loses near uniform length and wins after
  a single switch, with just two exceptions.
  On two cells it always wins. On four
  cells with three turns it always wins too.
* For both even and odd sizes we give an
  exact integer test for which phases cross
  the alternating rate. On odd rings this
  uses a reference rate from the doubled
  ring. Close rational approximations to
  √3/2 can make the last possible comparison
  require many turns.

We compare linear growth rates for the
stationary waves of [376](../376-periods/),
with fixed positive damping. The comparison
requires excitation of the relevant growing
motion to observe its rate. We do not rank
all nonalternating phases against each other,
locate the switching shapes numerically, or
predict nonlinear losses of turns.

## Two integrals with moving endpoints

Use the normalized quantities of [386](../386-crossing/PLAN.md#normalize-the-stationary-roots).
For convenience repeat them here, naming
the cubic in the spatial first integral P.

    0<q<1,     a=q/(1+q),    −q<b<a,
    A=1−q,     B=1+b,        C=1+a,
    u=2q²/(1+q),      D=1−u=AC,     S=(2+u)B−2D,
    t=(B−A)/(C−A)=(q+b)/(q+a).

Use x equal to one minus the normalized
squared length. Its range is [−b,q]. The
square of its spatial derivative is

    P=−2(x+b)(x−q)(x+a)
     =−2x³+(u−2b)x²+u B x+u b.

Define

    W=−2D x²+2B u x+B u,
    F=S[2x³+(2b+3u)x²+3Bu x]+3B²u²,
    Δ=3 S u [3u(B+2)−2b²],
    H=u(1−b)−2b²=2(q+b)(a−b),      K=8+u.

Here W,F are strictly positive even at the
turns by 386, as are D,H,K. The two roots
of P at the endpoints are simple. Use

    I(f)=∫_(−b)^q f(x) dx/√P,     I₀=I(1),      X=I(x)/I₀.

The phase advance and the argument in the
[formula for R](../386-crossing/PLAN.md#a-quadrature-for-r)
use the same interval,

    Φ=√(2BD) I(1/(1−x)),      J=√|Δ| I(W/F),
    R=2−2 cos J   for Δ<0,    R=2−2 cosh J   for Δ>0.       (1)

Indeed j²=BD/2 in normalized coordinates.
Integrate j/(1−x) over both halves of
the cell. The same factor two on W/F
cancels the half in (6) of 386.

When Δ=0, R=0. Study 386 proves directly
that dR/dt<0 at this point on the fixed-Φ
curve. Also u strictly increases with t
with positive derivative there and everywhere
in the interior, by the formula for u and
the implicit argument in [386](../386-crossing/PLAN.md#fix-the-phase-advance).
We prove the sign away from this point.

### The derivative table

Temporarily use b,u as independent parameters.
This is valid since du/dq>0. The following
four linear polynomials will give the
derivatives. Their arguments here are x,
and the subscripts name the direction of
differentiation.

    p_b = D(b+x)
    p_u = u[(5+u)b²+3b−2−u]
           + [−(4+2u)b²+(u−4)b+3u] x
    j_b = u[(2+u)b²+4ub+u]
           + u[(4+u)b+5u] x
    j_u = −(8+8u+u²)b³−(24u+4u²)b²−(4u+u²)b+6u²
           + [−4b³−(16+6u+u²)b²−(14u+2u²)b+3u²] x.

The claim is

    Φ_b = √(2BD) I₀ p_b(X)/(BD H),
    Φ_u = √(2BD) I₀ p_u(X)/(BD u K H),
    J_b = √|Δ| I₀ 6 j_b(X)/(Δ H),
    J_u = √|Δ| I₀ 6 j_u(X)/(Δ K H).                         (2)

In particular Φ_b>0 since X>−b.

### How to verify the differentiation

Use either integrand written as

    √|λ| N/(G√P)

with the factor √2 outside for Φ. For
θ=b or u choose a multiplier M and a
linear polynomial Y from the table.

| Quantity | θ | λ | N | G | M | Y |
| --- | --- | --- | --- | --- | --- | --- |
| Φ | b | BD | 1 | 1−x | H | p_b |
| Φ | u | BD | 1 | 1−x | u K H | p_u |
| J | b | Δ | W | F | H | 6 j_b |
| J | u | Δ | W | F | K H | 6 j_u |

Differentiate at fixed x and multiply
by 2Mλ G² P^(3/2)/√|λ|. The result is

    E=M[2λ(N_θ G−N G_θ)P−λ N G P_θ+λ_θ N G P].

The polynomial certificate for each row
is an identity with an auxiliary polynomial
Q in x,

    E = 2Y G² P + 2Q_x G P − 2Q G_x P − Q G P_x.             (3)

For a reproducible way to specify Q let
d be the degree of G in x, either 1 or 3.
Start with E−2Y G² P and Q=0. The starting
degree is at most 2d+4. For k from d+2
down to zero take the current coefficient
of x^(k+d+2) divided by

    (2k−2d−3) G_d (−2),

where G_d is the leading coefficient. This
is the coefficient of x^(k+d+2) in the last
three terms of (3) with Q=x^k. Add this
quotient times x^k to Q and subtract the
corresponding last three terms from the
remainder. The checks below require exact
polynomial divisions and zero final remainder.
The divisor cannot vanish here. The integer
factor is odd, and G_d is −1 or 2S. We
have excluded Δ=0 throughout (2) and (3).

At fixed x, (3) expresses the derivative
after multiplying by Mλ/√|λ| as

    Y/√P + ∂_x [Q/(G√P)].

One cannot discard that total derivative
at the moving endpoints. First fix the
integration limits by setting

    x=−b+(q+b) sin²v,         0≤v≤π/2.

The measure dx/√P becomes √2 dv/√(x+a).
All functions in the original integrals
are now smooth up to both endpoints in
every sufficiently small neighborhood of
an interior parameter choice. When the
integrand times x_v is differentiated with
v fixed, the chain and product rules add a
total derivative. The combined expression
after the same multiplication is

    Y x_v/√P + ∂_v [(Q+Mλ N x_θ)/(G√P)].                    (4)

Here x_θ is the derivative at fixed v.
At either endpoint, substituting P=0 in
(3) gives Q P_x=Mλ N P_θ since G≠0.
The moving root obeys P_θ+P_x x_θ=0, so
the numerator of the bracket in (4)
vanishes at both endpoints. It is smooth
in sin²v and hence vanishes at least
quadratically in distance to the endpoint.
The denominator vanishes only linearly.
Integrate first inside the open interval,
then take the limits. Only I(Y) remains.
Since Y is linear this gives (2).

## A strict sign throughout the family

Form the quadratic

    V(x)=[j_b(x)p_u(x)−u j_u(x)p_b(x)]/(u H).               (5)

The polynomial division is exact. On
the fixed-Φ curve db/du=−Φ_u/Φ_b. By (2),

    dJ/du = −6√|Δ| I₀ V(X)/(Δ K p_b(X)).                    (6)

We show V(X)<0. Use x=q−(q+b) sin²v
instead in the mean defining X. The weight
is proportional to (1−t sin²v)^(−1/2).
Thus X=q−(q+b)z where 1/2<z<1. Indeed
the weight strictly increases with sin²v.
Pair v with π/2−v to see that the weighted
average of sin²v exceeds 1/2.

For an exact sign test substitute

    u=2q²/(1+q),    b=−q+t q(2+q)/(1+q),
    x=q−(q+b)z

into V and multiply by (1+q)⁵. The result
is a polynomial of degrees at most 10,3,2
in q,t,z respectively. Now put

    q=r/(1+r),    t=s/(1+s),    z=(1+2w)/(2+2w)

and multiply by (1+r)¹⁰(1+s)³(2+2w)².
Call this polynomial U(r,s,w). The exact
coefficient test below asserts that every
coefficient is nonpositive and some are
negative. Since r,s,w are strictly positive
and finite, this proves the sign.

Hence J decreases with u for Δ<0 and
increases with u for Δ>0. For Δ<0 we
know 0<J≤π by 386, even for nonclosing
cells. Equality at π in the interior
would contradict strict decrease on its
open side of the crossing. Therefore
R=2−2 cos J has strictly negative derivative
in t wherever Δ<0. On Δ>0 we have J>0,
so R=2−2 cosh J also has strictly negative
derivative. Together with 386 at Δ=0
this proves the first prediction.

The limits t=0 and t=1 do not describe
nonconstant positive finite cells in this
family. No derivative at these endpoints
enters the proof.

## Which phases can beat alternation?

### The limiting threshold for every phase advance

Put σ=Φ/π>1, fixed. As t decreases to zero,
the parameter d of [386](../386-crossing/PLAN.md#fix-the-phase-advance)
tends to σ²−1. Indeed

    √(d+1) ≤ σ ≤ √((d+1)/(1−t)).

In the original spatial units the cell tends
to a uniform wave with

    T=π√(3σ²−2),      length squared h=2(σ²−1)/(3σ²−2),
    phase gradient p=σ/√(3σ²−2).

These follow from the length and root
formulas of 386 and p=Φ/T in the limit.
Use [376's Fourier comparison](../376-periods/PLAN.md#compare-the-limiting-spatial-eigenvalues)
in the frame of the base wave. At frequency
y times 2π/T put X₀=y². The limiting
matrix has diagonal entries w²+2h and w²
where w=y(2π/T), and opposite
off-diagonal entries ±2ip w.
The lower eigenvalue is

    E(X₀)=[4X₀+2(σ²−1)−2√((σ²−1)²+4σ² X₀)]/(3σ²−2).

This is negative precisely for 0<X₀<1.
The larger eigenvalue is positive. At
alternation the minimum is E(1/4). For
every other cell factor −exp(iν) relative
to the base wave, 0<ν≤π, the absolute
frequency ratios up to one are 1/2±ν/(2π).
For real motions include also the conjugate
factor. The comparison for a single cell
with an arbitrary factor is valid even
if the base field does not close. Remove
its phase and use the periodic coefficients.
As in 376 the radius and phase gradient
converge uniformly, so rescaling to fixed
cell length gives convergence of the lowest
value for each fixed factor by the same
form argument.

Write Y=X₀−1/4 and L=√(σ⁴−σ²+1). Then

    E(X₀)<E(1/4)  exactly when  0<Y<σ²−L.

Indeed the comparison is
√(L²+4σ² Y)>L+2Y with positive right
side since Y≥−1/4 and L≥1. Squaring
gives Y(σ²−L−Y)>0. We have
0<σ²−L<1/2 by comparing squares.
Thus only the plus frequency ratio can
beat alternation. Its threshold occurs at

    h₀=√(1/4+σ²−L)−1/2,       0<h₀<1/2.

For a closing wave, [382](../382-transition/PLAN.md#compute-just-one-number)
compares the alternating reference against
each angle, using the continuous one-cell
problem. Thus, as in (8) there, for small
t any two angles straddling 2πh₀ strictly
give lower and upper bounds on R through
their values of 2−2 cos ν. It follows that

    R → R₀=4 sin²(πh₀)     as t→0.                           (7)

For nonclosing phase advances we can use
the same limit argument. At fixed t,
approximate σ by numbers with rational
σ/2. If a given angle has a strict spectral
comparison, it persists under such
approximation, and continuity of R gives
the weak bound needed to squeeze the
limit. Only closed rings have a finite
list of available angles.

### Integer criterion

On a closed ring with m≥1 cells, total
turn count n and 2n>m, set σ=2n/m. Each
conjugate pair has one representative
phase exp(2πiℓ/m) with integer m/2<ℓ<m.
Its distance from alternation is
ν=2π(ℓ/m−1/2). Write

    v=(ℓ/m)²−1/4,        0<v<3/4.

From (7) and strict decrease, the pair
beats alternation somewhere exactly when
ℓ/m−1/2<h₀, equivalently

    σ²(1−2v) > 1−v².                                        (8)

Indeed v<σ²−L is equivalent to L<σ²−v,
and the right side is positive. In that
case the pair beats alternation for every
sufficiently small positive t. Its level
is crossed exactly once before the zero
of R found in 386. After that crossing
the pair loses to alternation. At equality
in (8) the tie is only at the uniform
limit, excluded here. For a smaller left
side the pair always loses as well.
The remaining factor +1 has ν=π, hence
always loses since R<4.

All these statements compare a phase's
best motion to the alternating reference.
For even m the reference motion is present.
For odd m use the same cell on a ring of
2m cells and 2n turns to realize the
reference. The pair comparisons on odd
rings do not by themselves rank the available
motions once none beats that reference.

### The first competitor

For m=1,2 no such pair exists. For larger
m take ℓ=⌊m/2⌋+1, the closest pair to
alternation. If this pair never beats
alternation then no other does either,
since its angle is smallest. At the least
possible n=ℓ, σ²=1+4v. Thus (8) reduces to

    2v−7v²>0.

For odd m≥3 or even m≥6 we have ℓ/m≤2/3
and 0<v≤7/36<2/7. The criterion continues
to hold for all larger n. At m=4 the value
v=5/16 fails the strict test at n=3 and
satisfies (8) at n=4 and higher. For even
m this proves the predicted classification
of whether alternation takes first place
partway along the family or holds it
throughout. At a switch the closest pair
ties it. Different positive comparison
levels cannot coincide since the angles
strictly increase with ℓ.

### How many turns can the last pair require?

At fixed m a pair can ever beat alternation
for some turn count precisely when v<1/2,
or 4ℓ²<3m². This is immediate from (8).
So when such indices exist, take the
largest ℓ strictly below m√3/2. The least
turn count n_* admitting all possible
pairs at once for small positive t is
the first integer n>m/2 with

    n² > m²(1−v²)/[4(1−2v)].                               (9)

This follows also from the initial
interval of angles in (7). When m√3/2
is just above an integer, the denominator
can be small. With no possible pair use
the smallest admissible n for n_*.

For all m≥3 the closest pair is at least
possible at some n since ℓ/m≤3/4 there.
Use the largest possible index ℓ=⌊m√3/2⌋
and set δ=3m²−4ℓ². Then v=1/2−δ/(4m²).
Equation (9) becomes

    n² > 3m⁴/(8δ)+m²/8−δ/32.                               (10)

We have δ≥3 by reducing modulo four. Also
δ<4√3 m since m√3−2ℓ<2. It follows that

    limsup n_*/m² = 1/√8,
    liminf n_*/m^(3/2) = √(√3/32).

Indeed the lower bound on δ gives the upper
bound on the first limit, and the upper
bound gives the lower bound on the second.
Rounding to the next integer changes n_*
by at most one from the square root for
large m. Both bounds are attained in the
limit by integer recurrences.

* Write m+2j√3=(7+4√3)^k for k=1,2,….
  The coefficient of √3 stays even by
  multiplication. Multiplying by the
  conjugate gives m²−12j²=1, so ℓ=3j
  has δ=3. The positive difference
  m√3−2ℓ is 3/(m√3+2ℓ)<2. Thus this
  really gives the largest possible index.
* Write 2j+m√3=(2+√3)^(2k+1), k=1,2,….
  The parity follows by multiplication by
  7+4√3 again. Here 4j²−3m²=1, so
  2j−m√3=1/(2j+m√3) and ℓ=j−1 is the
  desired index. Consequently δ=8j−5
  and δ/m tends to 4√3.

For example the first sequence gives
m=7 and 97 in its first two steps. At
m=97 the last pair has ℓ=84 and δ=3.
Even n=34m cannot reach it since
97²/8>34² in (10) after dividing by m².

## Checks and challenges before scoring

Use standard Python integers and fractions.
No numerical pilots or input tables. The
symbolic polynomial calculations for (2)–(6)
and the sign test were used to derive this
proof before scoring. Check them in both
programs. The finite ring comparisons are
new tests. Compare every field, order and
row count. Keep misses including equality
on a strict prediction. A disagreement or
unresolved comparison leaves the affected
conclusion open. The moving endpoints,
spectral limits, density and conclusions
for arbitrary m,n require proof review.

### Prove the four identities

The driver uses exact polynomial coefficients
in b,u,x. Form each left side in (3) by
symbolic differentiation. Recover Q by the
stated descending recurrence, requiring
all polynomial divisions exact over the
rationals. Require zero remainder for each
of the four rows.

The checker uses 29 distinct positive integer
values of b and 29 of u. At each pair test
whether the polynomial E−2YG²P lies in the
span of the last three terms for Q=x^k,
0≤k≤d+2. Use the values at x=0,…,10 and
solve by exact elimination. Obtain partial
derivatives in the parameters independently,
for example by the centered formula

    [f(−2)−8f(−1)+8f(1)−f(2)]/12

in offsets from the chosen parameter,
exact through degree three. Apply to the
individual factors λ,N,G,P. Check the
identity as a polynomial even if some
factor vanishes at a test point. Only
G_d must be nonzero for the recurrence,
and S=2b+u(3+b)>0 on this grid.

To see that these tests suffice, all terms
have x degree at most 2d+4≤10. The leading
degrees of the proposed columns are distinct.
The starting remainder has degree at most
ten in each of b,u. Indeed λ,N,G,P,M have
respective degree bounds 3,1,2,1,3, and
Y at most three. Each elimination can
instead multiply the current remainder by
the leading divisor and subtract the pivot
coefficient times the corresponding column.
Each column has degree at most three in
each of b,u. Thus after at most six steps
the degree is at most 28. Vanishing at
these parameter values forces the cleared
remainder to vanish identically.

### Check the sign

In `gradients.csv` save all 132 coefficients
of U, including zeros. Use increasing powers
of r then s then w, from zero through 10,3,2
respectively. Give those three powers then
the integer coefficient. Require exactly
69 negative entries, the others zero.

Both programs require V in (5) to be a
polynomial. Check that its monomials
x^i b^j u^k satisfy

    i≤2,      i+j≤3,      k≤2.

Indeed the first substitution then needs
at most five factors of 1+q to clear its
denominators. Its q degree after clearing
is bounded by 2(i+j+k)+5−(i+j+k)≤10.
Powers of t and z are at most i+j and i
respectively. This justifies the second
substitution and its stated degree bounds.

Use direct coefficient substitution in
the driver. The checker may first divide
the numerator in (5) by u, then by H in b
with leading coefficient −2. Alternatively
use an independent formula for V and check
the cleared identity at ten distinct integer
values for each variable. Its degree in
each variable is at most nine by the
displayed formulas. Check the whole stored
polynomial by direct rational evaluation
of (5) at 11,4,3 distinct positive inputs
for r,s,w respectively. These all give
interior parameters with positive u,H.

### Count finite comparisons

In `thresholds.csv` save 128 rows in order
of m=1,…,128. Put n₀=⌊m/2⌋+1. Save m,
n₀ and the number of pairs satisfying (8)
at each of n=n₀,m,2m,8m, in that order.
Give the number of possible pairs at
arbitrarily large n, their last index ℓ,
δ and n_* of (10). When there are none
use ℓ=δ=0 and n_*=n₀.

The driver scans the indices with (8) and
uses integer square roots on the threshold
in (9). The checker finds counts by the
initial segment property and the limiting
Fourier comparison with E(1/4). Use exact
signs by squaring the radical comparison
after checking signs. Find n_* by integer
search in (10). Check n_* and the preceding
integer if admissible. Include only strict
wins, counting equality at the limiting
comparison as a failure to cross.

Require the stated exceptions at m=1,2
and m=4,n=3, the predicted first competitor
at all other minimum turn counts, and
nondecreasing counts through the four
turn settings on each row. Check 4ℓ²<3m²
for the last possible index and the reverse
strict inequality for the next integer.
Require δ≥3 whenever defined. For both
integer recurrences test the first 16
positive k in memory, including the
quadratic identities and largest-index
property. Predict n_*/m takes its largest
value uniquely at m=97 among the 128 rows,
strictly between 34 and 35 there. Predict
at least one m with fewer than all possible
pairs at 8m turns and that 8m suffices at
every size through m=6.
