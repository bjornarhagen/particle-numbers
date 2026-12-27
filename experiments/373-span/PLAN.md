# 373 · An exact growth rate and the price of looking locally

[369](../369-mode/) used a mode on the infinite
line to estimate the one growing motion on a
ring. Can we find it exactly on the ring? How
much information must a local camera miss, even
if it knows that motion perfectly?

## Predictions

Use the one-turn dip Q, damping γ>0 and
continuous wave of [366](../366-escape/). Set
L=8π and center the dip with Q(0)=a real and
positive. Use the real dot product on complex
numbers. We predict the following.

* Two explicit periodic fields span a space
  preserved by the linearized spatial operator.
  This gives an exact formula for the growing
  direction, its rate λ and both critical
  directions of [372](../372-tangent/).
* For a known upper bound on the disturbance,
  there is a sharp limit on deciding the sign
  of the growing motion from one local reading
  with bounded error. Even an arbitrary
  nonlinear reading with the same sensitivity
  limit cannot improve the worst case.
* We give numerical brackets for velocity
  kicks with a known dip at launch. Predict
  that looking one unit to either side already
  suffices to decide some launches with error
  .01 in units of the kick size bound.

We distinguish a **linear sign** from the
outcome of the **nonlinear wave**. For the
latter we require a fixed positive margin as
the size decreases. A projection vanishing
to first order can allow a quadratic effect
to decide the answer, as in 372.

## Two fields on the exact ring

Write ρ=|Q|² and take the squared radii A,B
and third root C from [355](../355-dip/).
The current j is positive. We have

    A=a² < B=max ρ < C,      A+B+C=2,       2j²=ABC,
    ρ′²=2(ρ−A)(B−ρ)(C−ρ),       Q″=(ρ−1)Q,
    2|Q′|²=ρ²−2ρ+AB+AC+BC.

The last line follows from the radial equation
and ρ|Q′|²=ρ′²/4+j². Put

    H=(A+B)/2=1−C/2,      D=(B−A)/2,
    f=√(C−ρ),     V=f Q,     T=iQ′+(j/C)Q,     W=T/f.

The function f from 366 stays strictly positive
even at the far end of the ring. All these
fields are smooth and periodic. V,W are
linearly independent since iQ′ has a component
perpendicular to Q wherever the radius changes.

For the spatial operator

    M X=−X″+(ρ−1)X+2(Q·X)Q

we claim the exact identities

    M V = 3H V + 2j W,        M W = −(3j/C) V − H W.         (1)

### Verify the closure

Since Q·iQ′=−j, resolving Q′ in the directions
Q and iQ gives

    ρ′ iQ=2ρ iQ′+2j Q,      ρ′ Q′=2|Q′|² Q+2j iQ′,
    2|Q′|²−2j²/C=(C−ρ)(2H−ρ).

From the radial equation and 366,

    2f f′=−ρ′,     f′²=(ρ−A)(B−ρ)/2,     f″=(ρ−H)f.

Use M Q=2ρ Q and the product rule. Then

    M V=(ρ+H)f Q+ρ′ Q′/f
       =(ρ+H)f Q+(2H−ρ)f Q+2j W.

For W use

    M T=−2j f² Q/C−ρ′ iQ,
    f³(1/f)″=2f′²−f f″=(3C/2−1)f²−G,
    G=(C−A)(C−B)=2C(C−1)+AB.

The first identity follows from differentiating
the equation for Q. Thus

    f³ M W = −2j f⁴ Q/C − (C−1)ρ′ iQ − (j/C)ρ′ Q′
             − [(3C/2−1)f²−G] T.

Replace ρ′ iQ and ρ′ Q′ by the formulas above,
then use iQ′=T−(j/C)Q. The two terms containing
ρ′ together become

    [2(C−1)f²−G] T − (j/C) f⁴ Q.

The G terms cancel. Dividing by f³ gives (1).

### The negative eigenvalue and its direction

The matrix with these columns has trace 2H
and determinant −3H²+6j²/C=−3D². Define

    y=√(H²+3D²)−H,      r=(H−y)/(2j)=3j/[C(3H+y)],
    P=−r V−W,           p=P/‖P‖₂.                          (2)

Here 0<D<H and (H−y)(3H+y)=3AB, so r is
positive. By (1), M P=−y P. Moreover

    P(0)=f(0)[j/(aC)−ra]>0

since 3A<3H+y. Hence p is exactly the unit
direction of [359](../359-kicks/), where
uniqueness of the negative direction was
proved. The growth rate for any γ>0 is

    λ=(√(γ²+4y)−γ)/2,       σ²=y,       μ=γ+λ.

## The two exact tangent thresholds

In [372](../372-tangent/) the initial velocity
is ±ε(iQ+sQ′), with real slope s. For fixed s
and small ε the sign that matters there is
that of

    J(s)=[1+(1+y/2)s²]⟨p,Q⟩−2s⟨p,iQ′⟩.

To calculate both integrals, observe

    W·Q=−jf/C,     W·iQ′=(|Q′|²−j²/C)/f=f(2H−ρ)/2.

The first equality in the second formula uses
Q·iQ′=−j, including the minus sign. In the
integrals weighted by f the factor √(C−ρ)
from the radial equation cancels. Use both
legs between the minimum and the maximum
and substitute ρ=H+D cos θ. Then

    ∫ f dx = √2 π,      ∫ ρ f dx = H√2 π.

It follows that

    ⟨P,Q⟩/(√2 π)   = −rH+j/C = y(H−y)/(6j),
    ⟨P,iQ′⟩/(√2 π) = rj−H/2 = −y/2.

For the first simplification use
(H−y)(3H+y)=3AB. The first inner product is
positive. Thus, with the exact constants

    b=3j/(H−y)=C(3H+y)/(2j),     c=1+y/2,

we have

    J(s)/⟨p,Q⟩ = 1+2bs+cs²,
    z₁=1/(b+√(b²−c)),       z₂=(b+√(b²−c))/c.              (3)

The root reality follows from 372 or the
bounds below. For −z₂<s<−z₁ the turn goes,
for slopes strictly outside [−z₂,−z₁] it stays.
We leave equality open. Predict **loss** at
s=−182/16, the only undecided exact slope in
372, since 182/16 lies below the middle of
its earlier bracket for z₂. We use the same
nonlinear result as 372. The improvement here
is in locating the two roots.

## What can the visible interval tell us?

Use the state U=(w,v) of 366 with shape Q+w
and velocity v. Assume a global bound ‖U‖≤ε
in the real Hilbert space H¹×L²,

    ‖U‖²=∫ (|w|²+|w′|²+|v|²) dx.

We want the sign of the linear functional

    F(U)=⟨p,v+μw⟩=(λ+μ)α(U).

Fix 0<R<L/2. Observe only the restriction
to I=[−R,R], leaving the exterior arc E
unseen. Denote the restriction by O. Define
the norm of a visible state as the least
global norm among all its extensions. We
also consider the special case of velocity
kicks with w=0 everywhere. Then the state
space is L² and F(v)=⟨p,v⟩.

### Start with the entire local image

Let K be the closed subspace of states invisible
on I. Their velocities vanish on I and their
displacements on E have zero endpoint values
and belong to H¹ there, extended by zero on I.
The least-norm extension U₀ of a visible state
extends velocity by zero and displacement
across E by solving w″=w with the known endpoint
values. In particular the visible norm includes
the cost of joining the two ends.

Indeed the solution on an exterior arc of length
l with coordinate t from one endpoint and
endpoint values u₀,u₁ is

    [u₀ sinh(l−t)+u₁ sinh(t)]/sinh(l).

Integration by parts against a function with
zero endpoint values shows that the extension
is orthogonal to K in the state norm. Every
other extension adds a vector of K. For pure
velocity the visible norm is just the L² norm
on I.

Write the state inner product as ( , ). The
representing vector h with F(U)=(h,U), and
its projection k onto K, are

    h=(μJp,p),       k=(μJ_E(p|E),p|E)

with both components of k extended by zero.
Here J inverts 1−∂xx on the periodic ring
and J_E inverts it on E with zero endpoint
values. These scalar equations act on both
components. They have unique solutions, for
example by adding a combination of exp(t) and
exp(−t) to a particular solution to match the
two boundary conditions. The corresponding
homogeneous problem has only the zero solution
by integration by parts. Integrating against
arbitrary displacements gives the formula for h.
Testing against displacements in K gives the
formula for k. For velocity alone take h=p,
k equal to p on E and zero elsewhere.

Define

    d=‖k‖,    a₁=‖h−k‖,    n=‖h‖=√(a₁²+d²).

Both a₁ and d are positive. Indeed a nonzero
solution p of the eigenfunction equation
cannot vanish on any open interval by
uniqueness for the ordinary differential
equation. For an exact local image with
‖U₀‖≤ε the full range of possible F is

    F(U₀) ± d √(ε²−‖U₀‖²).                                 (4)

Here and below ± denotes the closed interval
with those endpoints. This follows by adding
vectors in K, with the extremes attained along
±k/d. Every intermediate value is attained too.

### Retain one number and allow bounded error

Use the unit state e=(h−k)/a₁ and read

    S=(e,U)=F(U₀)/a₁.

This is available locally and has sensitivity
one in the visible norm. For a given exact
scalar reading S in [−ε,ε], the full range
of F is now

    a₁ S ± d √(ε²−S²).                                      (5)

Indeed h=a₁e+k with k perpendicular to e.
The extreme states S e ± √(ε²−S²) k/d are
allowed. The sign is forced exactly when
|S|>d ε/n. If a reported value M differs
from S by at most ηε, with η≥0, then for
any feasible report the sharp cutoff is

    |M| > (d/n+η) ε.                                         (6)

Above this cutoff every compatible F has the
sign of M. For a report strictly inside the
cutoff one can choose an allowed S with
|S|<d ε/n and realize both signs by (5).
At equality zero is possible. The claim of
sharpness concerns a forced strictly positive
or strictly negative sign of F.

### A sharp guarantee over a whole class of launches

There is another way to ask for a guarantee.
Suppose in advance that |F|≥κ ε for a known
0<κ≤n. Can we always decide the sign?
Allow any one real-valued reading of the
visible state, even a nonlinear function,
such that the change in the reading is at
most the norm of the change in the visible
state. The sensor may use ε and all known
parameters. Allow arbitrary additive error
in [−ηε,ηε]. This fixes the scale of both
the reading and the error. Require success
for every allowed state and error.

Define

    t₀=min(η,a₁/n),     κ₀ = a₁ t₀ + d √(1−t₀²).           (7)

Guaranteed success is possible **exactly**
when κ>κ₀, with κ₀ as in (7). In that case
simply take the sign of the noisy reading of S.
Indeed when S≤ηε, (5) gives

    F/ε ≤ max [a₁ t+d √(1−t²)] = κ₀,

where −1≤t≤min(η,1). Differentiating gives
the maximum at t₀. Thus a positive F in the
specified class forces S>ηε, and similarly
for a negative F. This uses the prior on |F|
and can decide some readings left open by (6).

For the converse take opposite states

    U_± = ±ε [t₀ e + √(1−t₀²) k/d].

They have norm ε and F=±κ₀ ε. Their visible
states are at distance 2t₀ ε since e is
orthogonal to K. The two noiseless readings
of **any** allowed sensor differ by at most
2ηε. The allowed measurement intervals overlap
even at equality, and the same midpoint
report is possible in both cases. No decision
from that report can be right for both.

### What this proves about the wave

Fix R,γ,η throughout. By 366, if |F|≥κ ε
with a fixed κ>0 and ε sufficiently small,
a positive sign keeps the turn forever and a
negative sign gives a first zero at
log(1/ε)/λ+O(1) and final winding zero.
Thus (7) also gives the sharp class threshold
for these nonlinear outcomes. The opposite
examples have κ₀>0, including when η=0.

Without such a prior, require a **fixed**
margin ξ>0 above the cutoff in (6) after
division by ε. By (5) this forces
|F|≥a₁ ξ ε, since the lower endpoint for
positive S increases at least as fast as a₁.
The negative case follows by changing signs.
With a fixed margin inside the cutoff one
can realize opposite signs of order ε in (5)
by taking the allowed S closest to zero.
Strict comparisons with a margin shrinking
to zero need not supply this uniform gap.

## How much of a velocity kick is hidden?

For velocity alone n=1. In this case

    d²=∫_E |p|² dx,      S=∫_I p·v dx /√(1−d²).

We can estimate the missed fraction without
solving for the dip numerically. Use
δ=C−B, g=B−A and t=B−ρ. We have

    |V|²=ρ(C−ρ),      V·W=−j(C−ρ)/C,
    |W|²=(2H−ρ)/2−j²/C².

For the last equality expand |T|²/(C−ρ)
using Q·iQ′=−j and the formula for |Q′|².
Then (2) gives

    |P|²=N+ut−vt²,       N=δ B(r−j/(BC))²,
    u=r²(B−δ)−2rj/C+1/2,       v=r².                        (8)

In this section v denotes a scalar coefficient.
We check below that r>j/(BC) and u>2v>0.
In particular the density increases with t
on [0,1].

### Bounds by elementary functions

Use the k interval of [355](../355-dip/),
where k=a/√2. For a useful lower bound on δ
substitute ρ=B−g sin²θ in the period integral.
Since g<1 and sin θ≤θ on [0,π/2],

    L=2√2 ∫₀^(π/2) dθ /√(δ+g sin²θ)
       >2√2 asinh(π/(2√δ)) > 2√2 log(π/√δ).

Thus δ>π² exp(−L/√2)>10⁻⁷ using
exp(√2 L/2)<6·10⁷ from 369. The upper
bound δ<10⁻⁶ is from 355.

Put m=1−3k²=g+δ/2. On 0≤x≤L/2 use
z=√(ρ−A). As ρ increases from A to B,

    √2 z′=√[(g−z²)(g+δ−z²)],
    g−z² ≤ √2 z′ ≤ m−z².

For a positive constant h the equation
√2 Z′=h−Z² with Z(0)=0 has solution
√h tanh(√(h/2)x). Compare with z by subtracting
the equations and using the integrating factor
with log derivative (Z+z)/√2. This gives

    m sech²(√(m/2)x)−δ/2 ≤ t ≤ g sech²(√(g/2)x).            (9)

Thus the visible part and the exterior can
both be bounded by integrals of elementary
functions. This derivation is on the exact
ring throughout. The previous estimates
from 369 and 372 will serve as checks on the
rate and slopes.

## Checks and challenges before scoring

Use standard Python, integers and fractions.
No input tables or pilots. Use the stated
previous bounds and the exact formulas here.
Check every field, order and both row counts.
Retain all missed forecasts. A disagreement
or unresolved comparison leaves the affected
conclusion open. The analytic and minimax
arguments require proof review.

### Identities

Check (1) after the substitutions for the
two products with ρ′. Use independent
variables A,B,ρ, substituting C=2−A−B
and 2j²=ABC. Check the expression for
2|Q′|²−2j²/C and the equality for f³(1/f)″
after using the formulas for f′² and f″.
For M V check the coefficient of Q after
dividing its numerator by C−ρ, or multiply
the desired coefficient by C−ρ. For M W
check the two coefficients of T and Q in
f³ M W, canceling the common factor j/C
for the latter. Include trace and determinant.

For (2) and (3) check the polynomial relation
(H−y)(3H+y)=3AB after using
y²=3D²−2Hy, the two eigenvector equations
after clearing 2j and C with 2jr=H−y, and
the two moment simplifications. For (8)
compare the coefficients of r²,rj and the
constant using the three inner products there.
Clear 2C and use B(r−j/(BC))²=Br²−2rj/C+A/(2C).
All checks reduce to polynomials of degree
at most four per variable including y where
present. Use polynomial coefficients in the
driver. In the checker use at least five
distinct integer values for each independent
variable with identities cleared of divisions.

### Growth rate and both roots

Use rational interval arithmetic, denoting
lower and upper endpoints by subscripts −,+.
At every displayed square root used in the
finite calculations round its endpoints
outward to multiples of 10⁻¹², including
exact equality. Otherwise use exact fractions
until specified. Use the following order.

1. Take k ∈ [151566170,151566898]/2³⁰ and
   δ ∈ [10⁻⁷,10⁻⁶]. Use A=2k², B=1−k²−δ/2,
   C=1−k²+δ/2, g=B−A, m=1−3k², H=1−C/2,
   D=g/2 and j=√(ABC/2).
2. Calculate y as in (2), r from 3j/[C(3H+y)]
   and at γ=1/2 calculate
   1/λ=(γ+√(γ²+4y))/(2y).
3. Use b=C(3H+y)/(2j), c=1+y/2 and (3).
   Require b²>c. For every ordinary product
   and quotient of positive terms take the
   smallest and largest combinations, using
   opposite ends for division and subtraction.
   Do not add correlations between intervals.

In `roots.csv` save one row with the lower
and upper bounds in order for y,1/λ,z₁,z₂.
Round outward to billionths as integers. Add
the decision at s=−182/16 from these rounded
root brackets, 1 for survival, −1 for loss,
0 for undecided. Require strict containment
in the earlier brackets of 369 and 372.
Predict widths below .000003, .00001,
.000002 and .0002 respectively, using the
rounded endpoints.

### Enclose the missed fraction

Take η=.01 in (6) and (7), for velocity
alone. Compute interval coefficients N,u,v
by (8). Check 0<g<1, 0<m<1, 0<δ, the
elementary δ margins, B>δ, r>j/(BC),
N>0 and u>2v>0 throughout the intervals.

Put X=L/2. Use X ∈ [12.566370614,12.566370615],
checked by the two arctangent series of
[355](../355-dip/PLAN.md#finite-tests-before-scoring).
Let q be the upper endpoint of √(m/2),
and h the lower endpoint of √(g/2).
Define functions on the half ring

    w=m₋ sech²(qx),         z=g₊ sech²(hx).

Then w−δ₊/2≤t≤z by (9). For R=0,1,…,12
calculate bounds L_R and U_R on the half
integral ∫_R^X |P|² dx as follows.

    L_R = N₋(X₋−R) + max(0, lower bound on
          u₋ ∫ w dx − v₊ ∫ w² dx − u₋ δ₊(X−R)/2),
    U_R = N₊(X₊−R) + upper bound on
          u₊ ∫ z dx − v₋ ∫ z² dx.

All integrals are from R to X. The lower
polynomial u₋t−v₊t² is nonnegative and
increasing on [0,1] with slope at most u₋.
Decreasing the argument by at most δ₊/2
therefore costs at most u₋δ₊/2, also when
t<w and the lower estimate for t is negative.
The upper polynomial is increasing there too.
Apply interval arithmetic with opposite ends
for subtractions as before.

For sech²(ax) and sech⁴(ax) use primitives

    T/a,       (T−T³/3)/a,      T=tanh(ax).

Evaluate T at R and at both endpoints for X.
Bracket each T by rounding outward to multiples
of 10⁻¹⁵. At zero use zero. Evaluate T−T³/3
at the endpoints of the T bracket using
monotonicity. Use the same end of the X
interval as the T bound. Subtract the primitive
at R with opposite endpoints.

By symmetry use

    d ∈ [√(L_R/U₀), √(U_R/L₀)]

for R≥1, taking the indicated outward endpoints.
Check the integrals have ordered positive bounds
and d₊²+η²<1. Thus t₀=η and (7) is increasing
in d on the bracket. Evaluate

    η√(1−d²)+d√(1−η²)

at the two d endpoints, rounding the square
roots as usual and using lower bounds at the
lower endpoint and upper bounds at the upper.

In `windows.csv` save 12 rows in order of
increasing R. Store R then the lower and upper
endpoints for d, the cutoff d+η and κ₀ from
(7) in order. Round all three pairs outward
in millionths as integers. Require ordered
brackets between zero and one. Use the rounded
brackets for the following forecasts.

* Predict both cutoffs below .70 at R=1 and
  below .20 at R=3, with both below .02 for
  the first time at R=8. For a first passage
  require strict separation above the target
  at all preceding radii.
* At R=1 require the upper bound on d+2η
  below one. Then v=±ε e passes (6) with a
  uniform gap even with the worst reading
  error. Predict the brackets for κ₀ and d+η
  already disjoint at R=1.

### Independent calculations

For root endpoints use integer square roots
in the driver and integer bisection with exact
squared comparisons in the checker. Verify
equality before rounding upward. In the driver
use π/4=4 atan(1/5)−atan(1/239) and in the
checker π/4=atan(1/2)+atan(1/3). Bound the
errors by the first omitted term.

For tanh(x) use 1−2/(exp(2x)+1). In the
driver use the series on the full positive
argument with a geometric tail bounded using
the ratio of the first omitted term to the
last included term once that ratio is below
one. In the checker first divide the argument
by 64 and use twice the first omitted term
for the tail at arguments below 1/2. Square
back six times. At each T rounding verify
the grid inequalities by rational comparison.
Keep at least 160 fractional bits for series
enclosures before these rounding tests.
Tighten any uncertain comparison. For the
fourth-power primitive the checker may use
the factored difference

    (T₂−T₁)[1−(T₂²+T₂T₁+T₁²)/3]

on each relevant pair of endpoints, divided
by the same scale a. No finite comparisons
require a simulated wave or measured data.
