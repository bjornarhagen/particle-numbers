# 606 · A phase compass changes what one can measure

**Two known stationary references
recover both components of the carrier
and its velocity from launch derivatives
of intensity.** This result requires
a new coupling. The original radial
coupling of [601](../601-scatter/)
does not supply these projections.

One spinning reference gave a local
inverse at every point on the tested
grid. We found three off-grid states
with the same four derivatives. A
separate linear model even hides a
pair for the entire measurement.

## What changed

Treat complex numbers as real
two-vectors. Write v for the carrier
and rⱼ for the receivers. Add standard
wave kinetic and gradient energies to

    4(|v|²−1/16)²
    + Σ [(1−|rⱼ|²)²/4 + κ |v−rⱼ|²/2].

Use κ=4. The new positive coupling
penalizes a difference of complex
amplitudes, including relative phase.
The fields respond to each other
throughout.

    □v  = (1−16|v|²)v + κ Σ(rⱼ−v)
    □rⱼ = (1−|rⱼ|²)rⱼ + κ(v−rⱼ)

Here □ is the time second derivative
minus the space second derivative on
the ring. For smooth solutions,
differentiating total energy and
integrating by parts gives zero.
The total charge is the integral of

    Im(conj(v) v_t + Σ conj(rⱼ) rⱼ,t).

Its derivative also integrates to
zero. Spatial terms are divergences,
radial forces have zero torque and
the coupling torques cancel in pairs.
The two stationary receivers start
with zero total charge. Their initial
interaction energy can still be
positive and depend on the carrier.
Maintaining fixed couplings requires
no work during the measurement.
Preparing these known initial states
is a supplied resource.

## Exact two-reference reconstruction

Give each stationary receiver a
constant known unit direction eⱼ.
Initially its first time derivative
is zero, so is its spatial Laplacian.
The derivative of that Laplacian
also vanishes. At each point the
equations give rⱼ″=κ(v−eⱼ) and
rⱼ‴=κp where p=v_t. Write Uⱼ=|rⱼ|².
Then

    eⱼ·v = 1 + Uⱼ″/(2κ)
    eⱼ·p = Uⱼ‴/(2κ).

Invert the same 2×2 matrix of row
directions for v and p. This proves
pointwise identification even on a
nonuniform smooth launch. No finite
spatial array determines unrestricted
smooth functions everywhere. Also
a common unknown rotation of all
the references leaves an undetermined
global axis.

One stationary direction still hides
reflection across its axis. Reflect
v,p and the receiver about that axis.
The equations, reference launch and
intensities are unchanged for all
time, while the carrier data can
differ. The same obstruction holds
for any set of collinear stationary
references.

## How much precision?

Use e₁=(1,0) and e₂=(c,s) with

    c=(d²−1)/(d²+1),   s=2d/(d²+1).

For errors α,β in either derivative,
the reconstructed vector error is

    (α, (β−cα)/s) / 8.

When d≥1 and |α|,|β|≤η its largest
Euclidean norm is η√(1+d²)/8,
attained by opposite errors. The
[plan](PLAN.md) uses 1/d as its
angle parameter. Nearly parallel
references amplify uncertainty.

| d | η=10⁻⁶ | Raw noise into p at h=1/128 | At h=1/8192 |
|---:|---:|---:|---:|
| 1 | 1.77 × 10⁻⁷ | 2.97 × 10⁻⁶ | .777 |
| 4 | 5.15 × 10⁻⁷ | 8.65 × 10⁻⁶ | 2.27 |
| 32 | 4.00 × 10⁻⁶ | 6.71 × 10⁻⁵ | 17.6 |
| 256 | 3.20 × 10⁻⁵ | .000537 | 141 |

The last columns assume raw errors
of 10⁻¹² and ordinary forward
differences with step h. The sums
of absolute weights are 4/h² and
8/h³ for derivatives 2 and 3.
These entries quantify the worst
noise term alone. Finite h adds
truncation bias depending on higher
derivatives. Faster sampling by
itself cannot ensure reliable recovery.

## One rotating receiver

Launch r=1, r′=i. Its initial charge
density is 1. Write v=x+iy, p=a+ib.
Then U″=8x−6 and U‴=8(a+3y).
Two free coordinates remain.
For homogeneous launches higher
derivatives are polynomials in these
four numbers. Here are explicit
formulas with f=−3−16(x²+y²),
D=xa+yb.

    U⁽⁴⁾/2 = 48[(x−1)²+y²] + 16(b−1)
             +4fx+16−16(x−1)−U″
    U⁽⁵⁾/2 = 160[(x−1)a+y(b−1)] +20fy
             −80y+4fa−128Dx−16a−U‴.

These follow by differentiating the
two homogeneous wave equations.

The Jacobian determinant of the four
derivatives at the origin is 1081344.
Its zero set therefore has empty
interior. The inverse function theorem
gives local recovery on an open dense
set. For [all 81 grid points](tests.csv)
the Jacobian has rank four. Each
point had three candidates through
order 3 and one through order 5,
unchanged through order 10.

**An off-grid failure.** After seeing
this success we substituted

    x=0, a=−3y, b=−7/10−3y².

The first three derivatives in the
list are fixed at −6, 0, 588/5.
The last satisfies

    U⁽⁵⁾/2 = 152y−608y³.

Thus y=0, ±1/2 give identical lists.
The cubic has nonzero slope at each
of these three roots. Each solution
admits a local inverse since the first
three equations have already solved
uniquely for x,a,b given y. The four
derivatives cannot select the correct
branch globally. This example leaves
open recovery from the full nonlinear
time trace.

### A tuned linear ambiguity for all time

Change the model again. Replace the
individual potentials by
(|v|²+|r|²)/2, keeping the reciprocal
coupling κ=4. For homogeneous fields
the sum and difference now oscillate
at angular frequencies 1 and 3.
Let z=exp(it) and δ be real. Take

    r = z(1−4iδ sin²t)
    v = r−2iδ z³.

Indeed r−v is a pure third harmonic
and r+v=2(1−2iδ)z+2iδ/z contains
only frequency 1. Both signs of δ
start with r=1,r′=i but give

    v(0)=1−2iδ,   p(0)=i+6δ
    U(t)=1+16δ² sin⁴t.

The full U trace, total energy and
total charge coincide for δ and −δ.
Repeating these launches with the
quartic potentials already separates
the signs at derivative 5 for each
tested |δ|=1/8,1/4,1/2. The respective
positive-minus-negative differences
are −64, −80 and 224. The linear
counterexample relies on that tuned
spectrum.

## Independent arithmetic

Run `python compass.py` and
`python check.py --details` with
standard Python. The [plan](PLAN.md)
defines the integer tables.
The driver generates exact derivatives
by the product rule and differentiates
the degree-three polynomials with an
exact centered stencil. It audits
energy and charge derivatives, enumerates
error corners and checks the linear
trace. The checker convolves rational
power series and differentiates the
explicit formulas. It uses minors for
rank and the closed error formula for
the [precision table](controls.csv).
All grid values and ranks agreed.
The continuum claims use the identities
above, independently of the grid.
