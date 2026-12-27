# 493 · A continuum check of 492's five-turn failure

This case was **selected after seeing the numerical
search in [492](../492-break/)**. The question is
whether the same wrong count holds for the exact
nonlinear wave, including every omitted Fourier
mode and all possible extrema between samples.

## The proposed witness

Take n=5, R=5/2, θ=x/R and z=5θ=2x.
Use one repeating cell and the initial data

    u(0,x)=exp(i[z+δ sin z]),    uₜ(0,x)=−5u(0,x)/4,
    δ=3/10⁶.

Keep the same damped ring

    uₜₜ = uₓₓ−uₜ/2+u−|u|²u.

The launch has five turns. It satisfies [457's
derivative limits](../457-nodes/) by [492's estimate](../492-break/PLAN.md#where-a-small-perturbation-might-matter).
Take the camera x=0. Use the exact [one-marker
rule](../490-ripples/) with marker M=exp(−5π/2).
Skip the launch and stop at the first maximum of
the raw brightness at or below M. Count only
earlier postlaunch maxima. Return the ceiling
of half their number.

The search reported eight high peaks then a
low one near t=15.69561, giving **four instead
of five**. We'll try to certify that statement
for the PDE. In particular this would exclude
extending 490's large-count guarantee to all
the small pure counts of [489](../489-order/).

## A bound that includes every mode

Write u=Σₘ aₘ exp(imz). The coefficients are
real by conjugation combined with reflection,
and the initial data repeat exactly in z.
Uniqueness preserves both symmetries.
At the camera the field f=Σ aₘ is real.
In Fourier variables let B(a)=a*ā*a where
the star denotes convolution and āₘ=a₋ₘ.
Then

    aₘ″=−4m² aₘ−aₘ′/2+aₘ−B(a)ₘ.

Take weights wₘ=(1+|m|/K)², λₘ=max(1,2|m|).
Use K=12 or 16 and write

    ‖a‖=Σ wₘ |aₘ|.

These weights satisfy w_{m+j}≤wₘ wⱼ.
Thus the norm is submultiplicative for convolution
and unchanged by reflection. In particular B is
Lipschitz with constant 3D² on the ball of radius D.

Build piecewise polynomial approximations P,V
for a,a′. They are continuous across step ends.
Use the error

    E=Σ wₘ √[(aₘ−Pₘ)²+((aₘ′−Vₘ)/λₘ)²].

For m≠0 the first-order linear part in position
and scaled velocity is a rotation plus a term
feeding position into scaled velocity with
coefficient 1/λₘ and nonpositive damping.
The zero mode has linear matrix [[0,1],[1,−1/2]].
In either case Euclidean length grows at rate
at most one times length. These linear propagators
on all modes are therefore bounded by exp(t),
strongly continuous by finite-tail approximation.
With the locally Lipschitz cubic, the time-integral
equation gives local existence and uniqueness in
this state norm by contraction on a short interval.
Bounded norm allows continuation. Our weights
control the second spatial derivative and the
equations give continuous acceleration, so the
resulting solution is classical.

On a step of length H, use polynomials in
r∈[0,1] with physical time derivatives denoted
by primes. For the norm of a polynomial sum
the norms of its coefficients. Choose any
auxiliary polynomial W approximating P*P̄.
Compute the following upper bounds by full
polynomial arithmetic.

    A = ‖P‖,
    r₀ = ‖P′−V‖,
    r₁ = ‖V′+V/2+(4m²−1)P+P*W‖ + A ‖W−P*P̄‖.

In the linear term m denotes the index acting
on each mode. Include **all** powers and modes
in the products even beyond those retained
for evolution. This bounds both the step error
and the effect of spatial truncation.

Let ε=10⁻⁶ and take E₀ at step start. As long as
E≤ε, variation of constants and the preceding
Lipschitz bounds give throughout the step

    E ≤ exp(H[1+3(A+ε)²]) [E₀+H(r₀+r₁)].

Use the right side rounded up as the next bound.
Require it below ε, excluding a first exit.
Start with the Fourier polynomial of the degree
L−1 Taylor expansion of exp(iδ sin z), multiplied
by exp(iz), and zero elsewhere, using modes
−L to L. With η=δw₁, the omitted launch tail
costs at most 2w₁ηᴸ/L! in position norm
by the power series. Include the factor 5/4
also in velocity, and bound rounding of every
component in both starting arrays.

## No missed peaks

The following bounds apply at x=0. Write
p,v for the sums of P,V at that point. Then

    |f−p|≤E,   |f′−v|≤8E,   |f″−v′|≤1100E+r₁

provided A≤2. Indeed λₘ/wₘ≤K/2,
4m²/wₘ≤4K². Use the acceleration equation
for the last estimate. Errors on any individual
mode, and on any fixed subset of the signed
position sum, are bounded by E.

Cover 0≤t≤16 with full steps. Certify the
signs of f′ at every step endpoint. On each
step prove either that f′ keeps its sign, or
that f″ has constant strict sign. For example
bound a polynomial's deviation from its value
at zero by the sum of absolute values of all
remaining coefficients. Add the uniform error
above. Subdivide if needed. Every change of
sign at the endpoints then corresponds to one
stationary point of f, and no others occur.

Refine each bracket with opposite strict
derivative signs. Evaluate the field and its
components on that time interval by enclosing
the polynomials, including the PDE error.
Certify f≠0 at every such point and determine
the sign of f f″. A zero of f between consecutive
stationary points gives a strict minimum of
brightness, so cannot introduce another maximum.

In particular check whether the **signed field**
at peak nine is small because its spatial mean
a₀ cancels part of the carrier a₁. We also compare
(f−a₀)² to M right there. This subtracts the
mean in the readout only. It says nothing about
repeating the evolution with a mode removed.

## Two independent calculations

Use standard Python and integer polynomials with
a common power-of-two scale per integration.
Rounding during integration is allowed because
the actual resulting coefficients go into the
residual. The driver takes K=12 and constructs P
by the second-order equation with V=P′. For
each coefficient form W by multiplying P and
its reflection and projecting. Use exp(y)
≤(1−y/4)^(−4) for step growth. The checker
takes K=16 and evolves P,V,W by first-order
equations, with W′ approximated by V*P̄+P*V̄.
Use exp(y)≤1/(1−y) for 0≤y<1. Both routes
verify W directly against P*P̄. The checker uses
a different grid, precision and root bracketing.

For speed one can encode Fourier coefficient
lists as integers in a power-of-two base. Check
the base strictly exceeds twice a bound on
every resulting coefficient before unpacking
signed digits. Retain negative modes without
wraparound. Initial choices for the two routes
are L=9,10 and time steps 1/16,1/20 with
polynomial degrees 25,24. If needed record
and refine computational parameters only.
Keep the witness, physical bounds and requested
decisions fixed. Use Machin's formula and
direct exponential in the driver and π from
arctangents of 1/2 and 1/3 with reciprocal
exponential in the checker.

## Claims to check

In `tests.csv` save one row per stationary
point of f through 16 in time order

    j,time,field,mean,carrier,other,peak,high

Give t in units of 10⁻⁵, f,a₀,a₁ and the signed
remainder f−a₀−a₁ in units of 10⁻⁷, then I in
units of 10⁻⁸, all rounded down. For a brightness
maximum give high=1 if I>M and zero if below.
Use −1 for any other stationary point of f.
We expect exactly nine points, all brightness
maxima, with f alternating from negative. Check
the following claims using unrounded enclosures.

* The first eight are high, the ninth low, giving
  **four**. Peak eight is in (.00149,.00150),
  peak nine in (.000108,.000109) at a time in
  (15.695,15.696).
* At the ninth peak the mean is in (.010,.014),
  the carrier in (−.024,−.021), the remaining
  contribution has magnitude below .0001 and
  (f−a₀)²>M.

In `controls.csv` give five rows at integer times
1,4,8,12,16 in order

    time,field,mean,carrier,other

Use whole time units and the same field units
as above. Check |a₀| in (.00064,.00065) at
time 12 and (.0145,.0147) at time 16.

Finally compare the earlier rules using the
same peak bounds. Check whether [485](../485-lap/)
with the [.007 high gate](../487-small/#post-plan-deduction-about-the-high-gate)
gives five with calibrated raw brightness.
Expect the first five peaks above their thresholds
exp(−πR/2−πR/(4j)), and peak six above .007 but
below its threshold. Expect peak six below .01,
so the original high gate misses this peak.
We make no assertion about reentry after 16.

Keep any misses. Leave disagreement or bounds
that fail to resolve a claim open. Verify every
row by default with extra detail under `--details`.
No outputs of 492 enter either calculation.
