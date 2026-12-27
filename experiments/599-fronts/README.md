# 599 · One real receiver reaches the quarter trip bound

**Phase control of the receiver can
be dropped.** On the length 96 ring
a real receiver launched at rest can
distinguish any two smooth carrier
states except a single global rotation
or reflection. The required observation
time for the full class is exactly 24.
This assumes repeated trials with
arbitrary profiles and ideal data.

The obstacle in [597](../597-horizon/)
was a cross term. Two real profiles
added together interfere. But if one
profile concentrates along a leading
edge while keeping the integral of its
square fixed, the interference with
a smooth probe goes to zero. We lose
the ability to sample a general point
along that edge. The wave equation
recovers the missing information from
a family of line integrals.

## Statement and inputs

As in [595](../595-kernel/) set
I=|v|², U=C² and □=∂t²−∂x². Use
the same fixed coupled equations

    □C = (1−U−2I) C,
    □v = (1−2U−16I) v.

Take arbitrary smooth initial carrier
data v,v_t in a real plane, repeated
for each smooth strictly positive
periodic profile f. Set C=ε f, C_t=0.
Measure only U everywhere on 0<t<24.

**Theorem.** Two launches have
identical coefficients of ε², ε⁴,
ε⁶ in these observations if and
only if one global orthogonal map
takes both initial carrier functions
to the other pair. This is also
equivalent to identical full responses
for all the profiles. No shorter
universal time works even at full
strength. Without the sixth order,
48 is sharp by 595.

Only necessity at time 24 remains
to prove. Sufficiency follows from
symmetry and uniqueness. For any
shorter time place two narrow smooth
bumps at opposite points, with zero
velocities, and reverse one sign.
Every past cone sees at most one
bump, giving agreement locally by
the same symmetry even at finite ε.
See 595 for both lower bounds.

## What the lower orders already give

Compare two candidate launches with
identical observations through sixth
order. Let V=v at ε=0. Write

    C = ε h_f + ε³ l_f + ε⁵ n_f + O(ε⁷),
    v = V + ε² W_f + ε⁴ Z_f + O(ε⁶).

We use the following consequences
of 595 and the first part of 597.

* The background intensity I₀ and
  F=1−16I₀ agree. Thus □V=F V for
  both launches. The linear receiver
  h_f is common and solves
  □h_f=(1−2I₀)h_f with data f,0.
* All V(P)·V(Q) agree for causally
  related events within the observed
  time span including time zero.
* The squared norms |W_f(P)|² agree
  for all profiles and all events.

For the last point there is an easy
check specific to a real receiver.
Where h_f≠0, U through sixth order
determines l_f,n_f once h_f is known.
The identity 2I=1−U−□C/C gives I
through fourth order. At any zero
add an arbitrarily small positive
multiple of another profile with h
nonzero there and take the limit as
in 595. Now I₄=|W_f|²+2V·Z_f. The
last term agrees because it uses
only causal pairs as proved in 597.
We may use signed or vanishing smooth
profiles in these identities. For
example |W_{f+c}|² at an event is
a polynomial in a constant offset c.
Equality for every sufficiently large
c implies equality at c=0.

## Concentrating one input

Use characteristic coordinates
(a,b)=(x−t,x+t). Fix an event
O=(l,d) in these coordinates, with
0<d−l<48. Its past cone has
l≤a≤b≤d and area element
dP=da db/2 in physical coordinates.
By 595 the two launches each have

    W_f(O) = −2 ∫ G(O,P) V(P) h_f(P)² dP,
    h_f(P) = [f(a)+f(b)]/2
             + ∫[a,b] k(b,a,z) f(z) dz.

The scalar k is common and bounded.
The matrix G can differ but is
continuous inside the closed cone
and equals Id/2 on either leading
edge. These formulas include all
the linearized carrier forces.

Pick a smooth nonnegative φ supported
strictly inside (0,1) with ∫φ²=1.
Put

    f_η(x) = η^(−1/2) φ((x−l)/η),

extended periodically for small η.
Its mass is O(√η). The integral
correction in h is uniformly O(√η).
The full h vanishes outside the strip
a≤l+η in this cone. Thus its L¹
norm on the cone is O(√η). Squaring
it gives the weak limit

    ∫ h_{f_η}² ψ dP  →  (1/8) ∫[l,d] ψ(l,b) db

for every continuous ψ. Indeed the
f(b) term is confined to the small
triangle b≤l+η of area O(η²). Even
after squaring its contribution and
the overlap with f(a) integrate to
O(η). Terms involving k also cost
at most O(η) after integration. The
f(a)² term has unit mass in a. Its
factor 1/4 and the area factor 1/2
give 1/8. This is a one-sided limit,
with no further factor at the edge.
Using the edge value of G gives

    W_{f_η}(O) → −R(l,d)/8,
    R(l,d) = ∫[l,d] V(l,b) db.

For any fixed smooth g write

    B(f,g) = −2 ∫ G(O,P) V(P) h_f(P) h_g(P) dP.

Now B(f_η,g)=O(√η). The identity

    [|W_{f+g}|² + |W_{f−g}|²
     − 2|W_f|² − 2|W_g|²]/4
      = W_f·W_g + 2|B(f,g)|²

follows by expanding W_{f±g}.
Its left side agrees for both
candidates. Taking η to zero
shows that **R(l,d)·W_g(O) agrees
for every g**. The unwanted overlap
has entered squared and vanishes.

By the density of the span of h_g²
on this cone from 595, the continuous
kernels R(l,d)ᵀ G(O,P) V(P) agree
at every P. Set P=(c,d) on the
opposite edge. The bare dot product

    R(l,d)·V(c,d)

agrees whenever l≤c≤d.

## From integral data to point data

Fix Q=(c,d) and any L≤c with
d−L<48. Throughout L≤a≤b≤d put

    Z(a,b) = V₁(a,b)·V₁(Q) − V₂(a,b)·V₂(Q).

For a≤c the preceding argument with
l=a gives ∫[a,d] Z(a,b) db=0.
For a≥c the whole interval belongs
to the causal past of Q, so this
integral is again zero. Along b=d
the event and Q are always causally
related, hence Z(a,d)=0.

The common background equation gives
−4∂a∂b Z=F Z. First integrate in b
using ∂a Z(a,d)=0. Then differentiate
the zero integral with respect to a.
This gives

    ∂a Z(a,b) = (1/4) ∫[b,d] F(a,r) Z(a,r) dr,
    Z(a,a) = ∫[a,d] ∂a Z(a,b) db.

Set K=sup|F|/4, D=d−L and
M(a)=∫[a,d] |Z(a,b)| db.
The two identities imply

    |∂a Z(a,b)| ≤ K M(a),
    |Z(a,a)| ≤ D K M(a).

Now write Z(a,b) as Z(b,b) minus
the integral of ∂a Z(s,b) from
a to b. Integrating the bound in b
gives

    M(a) ≤ 2 D K ∫[a,d] M(s) ds.

Grönwall's inequality backwards from
d yields M=0. Continuity gives Z=0
throughout the triangle. The argument
does not require a small D or a
nonzero carrier.

For distinct positions y,z a distance
D<48 apart, unwrap the shorter arc
in increasing order y<z. Take events
(y,s),(z,t) in physical coordinates
with s,t independently close to zero
and nonnegative. Set a=y−s, b=y+s,
c=z−t and d=z+t. For sufficiently
small times we have a≤b≤d, a≤c≤d
and d−a=D+s+t<48. The triangle
argument with L=a applies. Thus
all these dot products agree. Taking
the value, both first derivatives
and the mixed derivative in s,t at
zero gives every initial pairing of
the fields and their velocities.
Continuity fills the diagonal and
antipodal pairs. The Gram argument
of 595 proves the theorem.

## Finite widths can mislead

In the [planned calibration](PLAN.md)
use a piecewise polynomial pulse
φ(u)=30u²(1−u)² for 0≤u≤1 and zero
elsewhere. Its integral is one and
∫φ² is 10/7. This pulse is C¹ and
serves only for the integration test.
Its width is η=h². The test uses

    H = [f(a)+f(b)]/2 + λ(b−a) ∫[a,b] f,
    J = ∫∫ (1+a+2b) H² da db,
    f(x) = φ(x/η)/h,     0≤a≤b≤1.

The two choices of λ give free
propagation and one integral iteration
with 1−2I₀=7/8 respectively. This
test omits later iterations and uses
da db, twice the physical area. Its
limiting J is (10/7)∫₀¹(1+2b)db/4
or 5/7.

The [18 tests](tests.csv) and
[18 controls](controls.csv) give
these exact limits. Here cross
is the same weighted integral of
H(f)H(1), and zero uses weight a
in place of 1+a+2b with H(f)².

| Quantity | λ=0 | λ=7/64 |
|---|---|---|
| (J−5/7)/η | 3/7 | 2647/5376 |
| cross/√η | 1 | 803/768 |
| zero/η | 5/28 | 5/28 |

The last weight vanishes along the
edge. All 18 finite readings were
strictly positive. The limiting
identity cannot be imposed unchanged
on a finite pulse.

Run `python3 fronts.py` then
`python3 check.py --details` here.
The [driver](fronts.py) integrates
polynomial terms exactly. The
[checker](check.py) samples each
piece using rational quadrature
exact through degree 14 in each
variable. On a≤b≤η set b=ηy,a=bx.
On a≤η≤b set a=ηx,b=η+(1−η)y.
The remaining region contributes
zero. Before substitution the
integrands have total degree at
most 13. The first Jacobian adds
one power of y.

Extrapolation to η=0 is exact here.
On both unit squares h H(f) is a
polynomial in η of degree at most
two, as is H(1). The area factors
are η²y and η(1−η), and the weights
are affine. Thus J, cross/h and zero
are polynomials of degree at most
six. Subtracting their known constant
limits where needed and dividing
by η still gives polynomials. The
checker interpolates seven widths
and verifies two unused widths.

## What is supplied

The order of limits matters. For
each fixed width take the amplitude
coefficients first. Only then
shrink the pulse. At fixed launch
amplitude the gradient cost grows
as ε²/η². In the test ∫f'² equals
120/(7η²). One can shrink ε to
control that cost, further reducing
the signal. Algebraic use of signed
profiles requires data from positive
offsets and subtraction. The proof
also uses limits of noiseless data,
repeated preparation and wavefront
alignment. It gives neither a
finite noise margin nor an autonomous
reconstruction procedure.

The question comes from the
identity hierarchy and the real
polarization obstruction in 597.
The strategy of using concentrated
waves to probe inverse problems has
precedents, including [nonlinear
wave interactions in one dimension](https://www.aimsciences.org/article/doi/10.3934/ipi.2023022).
The argument here uses elementary
one-dimensional wave integrals and
the fixed carrier and receiver model.
