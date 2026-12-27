# 617 · Parity at any fixed link distance

**A blank wave can report the sign
product after any prescribed finite
number d≥2 of reciprocal links.**
For each distance we can design a
chain and a time such that a single
comparison of intensity to one gives
the answer for sufficiently weak
inputs. No wave along the route
makes an intermediate decision.

There is a severe cost. The allowed
amplitude depends on the chain and
the time. In this construction the
weaker output can fall exponentially
with distance even after dividing by
the squared input scale. Some common
return times are extremely long.

## Setup and scope

Use [614's equations](../614-relay/).
The fields are spatially uniform.
This distance counts **links in an
interaction graph**, without implying
propagation through a physical
distance. All fields have the same
free potential. Couplings remain fixed.

    input A ─┐
             ├─ node 1 ─ node 2 ─ ··· ─ node d
    input B ─┘

Let y be the real field vector.
The matrix G on the physical fields
has diagonal 1, negative entries −k
on the indicated edges, and zero
elsewhere. Write ∘ for componentwise
multiplication.

    U = 1−y²,   y″ = y ∘ (G U)
    E = ‖y′‖²/2 + Uᵀ G U/4.

All fields start at rest. Inputs are
√(1+2as), √(1+2at) with s,t=±1.
The other fields start at 1. Energy
per unit length is 2a² independent
of signs. Each input has energy a²
and all initial interactions are
zero. Energy stays constant.
Deleting the last link leaves the
last field exactly at 1 by uniqueness.

We prove an existence result with
quantifiers in this order.

1. Choose the distance d.
2. Construct fixed positive links
   and a fixed observation time T,
   independent of both signs and a.
3. Take a sufficiently small a>0.
   Then sign(y_d²−1) at T is st.
   Small clock and intensity errors
   are allowed as specified below.

## Building the path from frequencies

In displacement coordinates x=y−1,
replace the two inputs by their
symmetric and antisymmetric directions.
The symmetric coordinate 0 is
(x_A+x_B)/√2. Together with nodes
1,…,d it sees the matrix

    G_s = Id−J,

where J has zero diagonal and
positive adjacent entries r₁,…,r_d.
This corresponds to physical links
r₁/√2 from each input to node 1
and rⱼ along the path for j≥2.
The remaining antisymmetric direction
has eigenvalue 1 under G.

Prescribe d+1 distinct spectral
points for J. Use ±c, with c near
3/5, and put .495 mass at each.
Use symmetric pairs strictly inside
(−.2,.2) for the rest, adding zero
if needed. Give equal shares of .01
to these d−1 inner points. This is a
probability measure.

### Why the prescribed spectrum is possible

On functions of these points use
the weighted inner product. Apply
Gram–Schmidt to 1,z,…,zᵈ with
positive leading coefficients.
The resulting polynomials qⱼ form
an orthonormal basis, since a
polynomial of degree ≤d vanishing
at all d+1 points is zero.
Multiplication by z is self-adjoint.
Its entry at (i,j) is zero if
i>j+1 by degree, and by symmetry
also when j>i+1. Parity kills its
diagonal. Each next entry rⱼ is
positive by comparing consecutive
leading coefficients. This gives J.

For a point z of mass w, a normalized
eigenvector is √w times the column
(q₀(z),…,q_d(z)). In particular
q₀=1 gives exactly the prescribed
endpoint masses. This construction
depends continuously on the distinct
points and positive weights. For the
whole physical G every eigenvalue
is in [1−c,1+c]. The positive
potential controls large fields.

### A single common time

Take all positive points of the form

    c(h)=4h(1−h²)/(1+h²)²,
    0<h<√2−1,    h rational.

These values are dense in (0,1),
since c(h)=sin(4 atan h). Both
positive square roots √(1±c(h))
equal (1−h²±2h)/(1+h²). The
numerators and denominator are
odd in lowest terms. To see this
use h=a₀/b₀ in lowest terms.
For opposite parity the integers
are already odd. For two odd integers
all three reduce by a factor of two
and become odd, by their squares
modulo 8.

Use M the least common multiple of
the reduced denominators, always odd.
At T=Mπ/√2 every frequency
ω=√(2λ) of the linearized equations
has ωT an odd multiple of π.
Consequently the entire linear
displacement reverses. It leaves
the output exactly at its initial
value of one.

## The first nonlinear output

Let X=(s,t,0,…,0). Let l be the
linearized displacement from the
exact square-root launch and L the
linearized displacement from X at
rest. For any fixed design and
finite interval,

    x = l + a² W + O(a³)
    W″ + 2G W = Q(L),    W(0)=W′(0)=0
    Q(L) = −G(L²)−2L ∘ (G L).

Indeed x(0)=aX+O(a²). The remaining
cubic force is −x ∘ G(x²). On a
fixed interval the linear propagators
are bounded. On a ball ‖x‖≤2a
the nonlinear force is O(a²), giving
‖x−aL‖=O(a²) by the integral
equation. This closes the bound
since ‖L‖≤√2. Substituting again
gives the expansion with uniform
remainder. Its constants can depend
strongly on T.

Write R=W_d(T). Since l_d(T)=0,
this is the limit of (y_d(T)−1)/a².
A force cos(ωᵢτ)cos(ωⱼτ) on mode k
contributes the scalar factor

    J(k;i,j) = 1/[ωₖ²−(ωᵢ+ωⱼ)²]
             + 1/[ωₖ²−(ωᵢ−ωⱼ)²]

to its displacement at T. In each
forced solution the difference of
endpoint cosines is 2, canceling
the 1/2 from the cosine product.
No denominator is zero since all
three frequency indices are odd.

### Opposite inputs

Here L=X cos(√2τ). Its square in
symmetric coordinates is √2 e₀
times cos²(√2τ), where e₀ denotes
the unit vector at site 0. Since
GX=X, the symmetric force is

    −√2 (G_s+2 Id) e₀ cos²(√2τ).

On eigenvalue λ the scalar factor
above is (1/λ+1/(λ−4))/2.
Multiplying out, the identity
term vanishes at the remote site
and the response becomes

    R₋ = −√2 [G_s⁻¹−3(4 Id−G_s)⁻¹]_{d,0}.

Let P=∏rⱼ. The two corner cofactors
are P and (−1)ᵈ P respectively
by triangularity. Hence

    R₋ = −√2 P [1/det G_s − 3(−1)ᵈ/det(4 Id−G_s)] < 0.

For each pair ±z the determinant
ratio in the larger-to-smaller
direction is (9−z²)/(1−z²)>9,
and a central zero gives 3. Thus
the second term cannot overturn
the first. Reversing the last
link changes the sign of the
cofactor and hence R₋. Its removal
kills the whole response.

### Matching inputs

Approach c=3/5 from below using
the odd ratios. Keep the inner
points fixed. Write λₗ=1−c,
λₕ=1+c and their frequencies ωₗ,ωₕ.
Only ωₕ≈2ωₗ can cause small
denominators. Near the limit,
a sum including one inner frequency
and even the smallest frequency
strictly exceeds the largest.
For a difference resonance move
one term to the other side to
obtain the same sum condition.

Use unit low and high eigenvectors
V,H of G_s. Choose V positive.
Indeed the maximum of vᵀJv at
unit norm can use absolute values
entrywise. A nonnegative maximizer
is an eigenvector and any zero
forces its neighbors to be zero.
Since signs alternate along the
path, Hⱼ=(−1)ʲ Vⱼ. Each extreme
mode in L has amplitude A=√2 V₀
for positive matching signs. Reversing
both signs leaves Q unchanged.

The triple product in **physical**
coordinates is

    C = V₀³/√2 + Σ[j=1,…,d] (−1)ʲ Vⱼ³.

This accounts for splitting the
first component between two inputs.
Here V₀=√.495 and r₁V₁=c V₀.
Since r₁≤c by the operator norm,
V₁≥V₀. The remaining squared norm
is at most .01. The remaining
absolute cubes sum to at most .001,
so C≤(1/√2−1)V₀³+.001<0.

To see the sign of the singular term,
expand Q in **ordered** mode pairs.
Projecting a pair i,j onto mode k
gives the negative of λᵢ+λⱼ+λₖ
times their physical triple product
and their two input amplitudes.
For the two different orderings
the terms −2L ∘ (G L) can be
symmetrized. Thus the contributions
which can grow are

    −A²(λₕ+2λₗ) C [H_d J(h;l,l)+2V_d J(l;h,l)].

In units of 1/(ωₕ²−4ωₗ²), the
first J tends to coefficient one.
The second tends to −2, since

    (ωₕ²−4ωₗ²)/[ωₗ²−(ωₕ−ωₗ)²]
       = −(ωₕ+2ωₗ)/ωₕ.

The second contribution is essential.
As ωₕ²−4ωₗ²=2(5c−3), we get

    (5c−3) R₊ → −A²(λₕ+2λₗ) C V_d [(−1)ᵈ−4]/2

with the right side evaluated at
c=.6. It is strictly negative.
Continuity of the eigenvectors
follows from the polynomial
construction. The coefficient R₊
therefore diverges to positive values
from below and to negative values
from above. The time itself varies
along this sequence. At each point
the exact endpoint identity has
already eliminated T from the
coefficient.

Choose one fixed design sufficiently
close from below. Then R₊>0 and
R₋<0. The two values generally
differ in magnitude. For small
positive a the sign of y_d²−1
is the sign of the displacement
and gives the required product.
The divergence does not imply
arbitrary physical amplification.
The small-amplitude expansion here
is for a **fixed** design.

## Why distance changes clock sensitivity

At T+δ the linear displacement
equals −cos(√(2G)δ)x(0). For k<d,
(Gᵏ X)_d=0. Each factor can move
at most one step. The two shortest
paths have weight (−1)ᵈP/√2 each.
For δ=βa^(1/(2d)) we obtain

    (y_d(T+δ)−1)/a² →
       R − 2ᵈ P(s+t) β^(2d) / [√2 (2d)!].

The limit is uniform for bounded β
by the cosine series, continuity
of W and the fixed-time bound.
Choose b>0 so that the correction
is less than half the smaller
absolute R for |β|≤b. For sufficiently
small a the sign is then reliable
throughout this window, even with
additive intensity error at most
a² min(R₊,−R₋)/4. Both the constants
and the required smallness of a can
depend on the entire design.
A greater distance makes the first
leakage power higher. It can also
make the usable signal much smaller.

## The weak output has an exponential cost

For the stated spectra with c≤.62
we can bound

    |R₋| ≤ 2.4 (5+√24)^(2−d).

Here is a polynomial approximation
proof. Every polynomial in J through
degree d−1 has zero (d,0) entry.
For b=1 or −3 approximate 1/(b−z)
on the spectrum using

    p(z) = (1−r(z))/(b−z)
    r(z) = (z²−c²) T_{d−2}(5z)
             / [(b²−c²) T_{d−2}(5b)].

T_j denotes the Chebyshev polynomial,
defined by T_j(cos θ)=cos(jθ).
Since r(b)=1, p has degree at most
d−1. The error vanishes at ±c.
On the inner points its magnitude
is bounded by

    c² / [(b²−c²)(|b|−.2) |T_{d−2}(5b)|].

Orthogonal diagonalization gives
the same bound for the corner of
the inverse. The cosine recurrence
gives |T_j(5b)|≥(5+√24)ʲ/2 at
both b. Apply these two estimates
to R₋, noting that 3 Id+J is the
negative of −3 Id−J. The resulting
constant is less than 2.4.

Thus even an arbitrarily strong
matching coefficient cannot save
a vacuum threshold against fixed
noise on both classes. This bounds
the leading opposite coefficient
for this construction. It leaves
open larger amplitudes, other
spectra and other measurement rules.

## Finite tests

The [plan](PLAN.md) selected 42
spectra. All 21 approaches from
below gave positive matching
coefficients. All 21 from above
gave negative ones. Opposite inputs
always gave the predicted negative
response. The table shows case 2,
the closest approach from below,
with h₁=228/1405.

| d | M | R₊ | R₋ |
|---:|---:|---:|---:|
| 2 | 2026009 | 21583 | −.07329 |
| 3 | 982614365 | 10834 | −.01383 |
| 4 | 982614365 | 983.16 | −.001214 |
| 5 | 566968488605 | 81.14 | −3.466 × 10⁻⁵ |
| 6 | 566968488605 | 12.36 | −5.257 × 10⁻⁶ |
| 7 | 383837666785585 | .8777 | −1.289 × 10⁻⁷ |
| 8 | 383837666785585 | .1332 | −1.954 × 10⁻⁸ |

These [measurements](tests.csv)
evaluate coefficients. They do not
integrate nonlinear trajectories
out to the huge T values. They
assume precise link values and a
shared observation time. An error
in frequency can accumulate phase
over this entire time.

### Nonlinear controls and failures

For two shorter choices we integrated
the full motion at a=.0001 and .01.
Observe at T and T±a^(1/(2d)).
The [48 readings](controls.csv)
include all sign pairs.

* At d=2, M=25, all 12 weak trials
  passed. At a=.01, 10/12 passed.
  The early (−,−) and late (+,+)
  readings failed. At T alone all
  four labels still passed.
* At d=3 the short choice M=65 puts
  the outer shift **above** .6 and
  the inner one outside the small
  interval used in the proof. Both
  predicted coefficients are negative.
  At T both matching labels failed
  at both amplitudes. Across the
  three sample times only 6/12 weak
  and 8/12 stronger trials passed.

The second case tests the cost of
choosing a short return without the
spectral restrictions. Distance alone
does not supply a working relay.

## Reproduction

Run `python distance.py` and
`python check.py --details` with
standard Python. The driver uses
exact rational monic orthogonal
polynomials. Adjacent squared links
are ratios of successive squared
norms. It sums the projected forcing
terms with 86 decimal digits.
The independent checker reconstructs
the links by peeling the endpoint
resolvent's continued fraction,
projects each input with Lagrange
polynomials and solves the dynamic
linear system for each sum and
difference frequency with 78 digits.
The maximum scaled table discrepancy
was below 5 × 10⁻¹³. The checker also
verifies the signs and the blocked
and reversed last links on the
opposite input.

For the shorter runs the driver
uses RK4 for the nonlinear correction
with steps ≤1/128 and ≤1/256.
Relative energy drift fell from
3.37 × 10⁻⁹ to 2.11 × 10⁻¹⁰ or
less. The full Taylor replay at
8 and 16 steps per unit had drift
below 6.89 × 10⁻¹⁵. Maximum scaled
refinement changes were below
1.62 × 10⁻⁸ and 5.28 × 10⁻¹².
The two fine calculations agreed
within 5 × 10⁻⁹. These are numerical
checks. The any-distance result is
the fixed-design argument above.
