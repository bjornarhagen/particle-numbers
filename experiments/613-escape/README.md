# 613 · When the apparently permanent answer reverses

**The first average missed an unstable
component of order a.** It grows by
a factor close to exp(√6 τ/4). The
reversal time in slow coordinates
is logarithmic in 1/a, with a
predictable additive constant. The
effect comes from the equations
even with exact launch data and no
roundoff. Changing a launch by order
a² in physical units can cancel the
first component or change its direction.

This follows the failure of the
opposite-sign trajectory in
[610](../610-resonance/). The first
average there predicts a negative
third velocity forever at whole
laps. The full system had a positive
one by slow time 12 at N=4. The
[plan](PLAN.md) gives the new
predictions made before the tests.

## Launch and result

Keep the uniform triangle at k=−1/2.
Write y=1+a q with a positive and
use three real coordinates

    q = m (1,1,1) + r (1,−1,0) + p (1,1,−2).

Start at r=1, m=a μ, p=0 with
m′=r′=0 and p′=a ν. Primes denote
derivatives in ordinary time T.
The original opposite-sign launch
is μ=ν=0. Let τ=aT and rotate

    z = (m−i m′/2) exp(−2iT),
    W = (r−i r′) exp(−iT),
    P = (p−i p′) exp(−iT).

Use the constants

    γ = √6/4,
    C = γ (μ+5/32),    D = −ν/2,
    R = √(C²+3D²).

**Theorem.** Fix μ,ν with R>0 and
put τ₀=log(2/(aR))/γ. At τ=τ₀+s,
as a tends to zero,

    z → −i tanh(γs)/√6,
    (W,P) → i (C,D) sech(γs)/R.

The limits are uniform on any
bounded interval in s. At whole
laps T=2π times an integer we have

    m′ = −2 Im z,     q₃′ = −2 Im z + 2 Im P.

Starting the search at τ=1/2, the
first reversal of the sampled mean
velocity is at τ₀+o(1). The third
velocity reverses at

    τ₀ + asinh(−√6 D/R)/γ + o(1).

The two events can therefore differ
by order one in slow time. Both are
late failures of the nominal sign
readout with perturbed inputs. We
sample at fixed laps to separate
the slow evolution from fast phase.
There is no new clock in the system.

## Why the first average misses it

In slow time, the averaged amplitudes
of 610 solve

    ż = i (W²+3P²)/4,
    Ẇ = 3i z conjugate(W)/2,
    Ṗ = 3i z conjugate(P)/2.

Starting with (0,1,0) gives the
incoming solution

    Y₀ = (i h,u,0),
    h = tanh(γτ)/√6,   u = sech(γτ).

It approaches the equilibrium
Y₊=(i/√6,0,0). At that point the
linearized transverse equations are
Ẇ=−γ conjugate(W), Ṗ=−γ conjugate(P).
Real parts decay and imaginary parts
grow. A fixed slow time error bound
cannot predict the solution once
small errors have grown to order one.
We need both their size and direction.

## One more order of averaging

Write L for the matrix with diagonal
one and off-diagonal 1/2. The exact
normalized equations and energy are

    q″ = −(1+a q) L(2q+a q²),
    E = |q′|²/2 + (2q+a q²)ᵀ L(2q+a q²)/4.

Here multiplication outside matrix
products is componentwise. The
positive energy bounds the solution
uniformly for these small launches.
Indeed 2q+a q² stays bounded and
each coordinate starts on the branch
where 1+a q is positive. It cannot
cross zero for small a, so q stays
bounded too.

In the rotating coordinates the
quadratic energy 6|z|²+|W|²+3|P|²
generates the rotation already
removed. The remaining Hamiltonian
in ordinary time is a H+a² J where

    H = 6m³+6m r²+18m p²+3r²p−3p³,
    J = [Σ qⱼ⁴ + (Σ qⱼ²)²]/8.

In these polynomials use the real
parts of z exp(2iT), W exp(iT),
P exp(iT) for m,r,p. With coordinates
Y=(z,W,P) and weights b=(3,1,3)
define the bracket

    {f,g} = Σⱼ (i/bⱼ) [
       ∂Yⱼ f ∂conj(Yⱼ) g − ∂conj(Yⱼ) f ∂Yⱼ g ],
    X_g = {Y,g}.

Differentiate treating each complex
variable and conjugate as independent.
The weights follow from the masses
3,2,6 and frequencies 2,1,1 since
the bracket of a coordinate with
its conjugate is 2i/(mass·frequency).
Substitution gives exactly
Y′=a X_H+a² X_J in the rotating
coordinates. Write angle brackets
for averaging over T at fixed Y.
The first average above is generated
by

    H₀ = ⟨H⟩ = (3/2) Re[conjugate(z) (W²+3P²)].

Let g be the zero-mean periodic
primitive of H−H₀ in T. Make the
change of coordinates

    Y = X + a X_g(T,X) + a² V(T,X).

X denotes the corrected state. On
bounded sets this change is locally
invertible near the identity for
small a, uniformly in T. At order
a² the vector field in ordinary
time before removing its oscillation
is

    B = X_J + (D X_H) X_g − (D X_g) X_{H₀}.

Here D differentiates in state.
Choose V as the zero-mean primitive
of B−⟨B⟩. Then, in slow time,

    Ẋ = X_{H₀}(X) + a X_K(X) + O(a²),
    K = ⟨J⟩ + ⟨{H,g}⟩/2.

To verify K, the last term in B
has zero average. By integrating
the time derivative of (D X_g) X_g,
the mean of (D X_H) X_g is half
the mean of

    (D X_H) X_g − (D X_g) X_H = X_{ {H,g} }.

The last identity follows by the
constant bracket rule. All functions
before inversion are finite Fourier
polynomials with bounded derivatives
on bounded sets. Taylor expansion
and inversion therefore bound the
slow remainder uniformly, including
its rapid time dependence.

## The size of the growing component

Only two endpoint values of K are
needed. Write Hⱼ for the coefficient
of exp(i j T) in H. For j>0, a
coordinate y of weight b contributes
to K−⟨J⟩ the term

    (|∂conj(y) Hⱼ|² − |∂y Hⱼ|²)/(b j).

Indeed H₋ⱼ is the conjugate of Hⱼ
and the primitive divides by i j.
The table gives all nonzero derivative
pairs at two unit coordinate vectors
in the order (z,W,P). Here
uⱼ=∂y Hⱼ and vⱼ=∂conj(y) Hⱼ.

| Point | y | j | uⱼ | vⱼ |
|---|---|---|---:|---:|
| (0,1,0) | z | 2 | 3/2 | 0 |
| (0,1,0) | z | 4 | 3/4 | 0 |
| (0,1,0) | P | 1 | 3/4 | 3/8 |
| (0,1,0) | P | 3 | 3/8 | 0 |
| (1,0,0) | z | 2 | 9/2 | 9/4 |
| (1,0,0) | z | 6 | 9/4 | 0 |

For instance the first row comes
from differentiating 6m r² to give
3 exp(2iT) cos²T. The quartic averages
at those points are 9/32 and 9/16.
K is homogeneous of degree four
and invariant under shifting the
fast phase, which multiplies z by
exp(2iθ) and W,P by exp(iθ).
Thus the second point gives the
value at Y₊ by dividing by 36.
In total

    K(0,1,0) = −19/64,    K(Y₊) = −1/16.

At (0,1,0) and T=0, X_g has
entries (−5/16,0,−1/6) by summing
(vⱼ−uⱼ)/(b j). Thus the corrected
initial state has expansion

    X(0) = (0,1,0) + a (μ+5/16, 0, 1/6−iν) + O(a²).

**This launch correction matters.**
Using the averaged Hamiltonian
without changing the launch gives
the wrong answer.

### First variation

Let Y₁ solve

    Ẏ₁ = D X_{H₀}(Y₀) Y₁ + X_K(Y₀)

with the first order initial term
above. K is even in P. Indeed it
is invariant under exchanging the
first two physical sites, which
negates W, and under a phase shift
by π, which negates both W and P.
At P=0 the only possible quartic
terms by phase invariance are
|z|⁴, |z|²|W|² and |W|⁴. Thus the
variation has the form

    Y₁ = (α, i β, u/6 − iν/u)

with α,β real. The last component
solves Ṗ₁=−1.5 h conjugate(P₁).

The fundamental solution of the
linearization along Y₀ from r to τ
has norm at most K₁ exp(γ(τ−r))
for 0≤r≤τ. In real coordinates the
limiting matrix at Y₊ is diagonal
with largest entry γ. The difference
from it is O(exp(−γτ)), which is
integrable. The estimate follows
by differentiating the Euclidean
norm and integrating. Consequently
Y₁=O(exp(γτ)) by variation of
constants. Also α=O(1+τ) since
its derivative is −uβ/2 plus a
bounded forcing.

The first variation of the conserved
Hamiltonian H₀+a K of the truncated
system is constant,

    (3/2)(α u² + 2 h u β) + K(Y₀)
       = (3/2)(μ+5/16) − 19/64.

This follows also by differentiating
the displayed expression using the
variation equation. It is an identity
for Y₀,Y₁. Exact conservation for the
discarded remainder is unnecessary.
Taking τ large gives

    α u² + 2 h u β → μ+5/32,
    exp(−γτ) β → γ (μ+5/32) = C.

Here u exp(γτ)→2 and h→1/√6. The
last component of Y₁ multiplied by
exp(−γτ) tends to iD.

## Matching over the growing time interval

The preceding first variation is
useful only with an error estimate
that survives growing τ. We give
that estimate explicitly in orders
of a. All constants in this section
can depend on μ,ν.

Write X=Y₀+aY₁+e. Then e(0)=O(a²)
and after taking out the linear
term D X_{H₀}(Y₀)e the remaining
forcing in its equation is at most

    K₂ ( |aY₁+e|² + a |aY₁+e| + a² ).

For all times with a exp(γτ)≤c,
with c sufficiently small, we have

    |e(τ)| ≤ K₃ a² exp(2γτ).

Indeed assume this bound until
first exit and take K₃ c≤1. Then
|aY₁+e|≤(K₄+1)a exp(γτ), using
the bound on Y₁. Integrating the
forcing against K₁ exp(γ(τ−r))
gives the asserted bound with a
constant independent of K₃. Choose
K₃ larger and c smaller to obtain
a strict improvement. This argument
also keeps the states in the bounded
region of the averaging transformation.

For R>0 fix a large positive M and
evaluate at τ=τ₀−M. For a tending
to zero the state is

    X = Y₊ + (0, 2i C/R, 2i D/R) exp(−γM)
          + O(exp(−2γM)) + o(1).

The first remainder has a constant
independent of large M. The second
tends to zero for each fixed M.
The proposed outgoing solution
Y*(s) in the theorem solves the
first averaged equations directly
and has this same expansion at
s=−M up to O(exp(−2γM)).

For fixed M, on −M≤s≤S with S
fixed, removing the O(a) terms
of the corrected equation changes
the solution by o(1) by ordinary
continuous dependence. The remaining
error at −M is O(exp(−2γM)) in
the limit. Propagate it along Y*.
Its linearized propagator has norm
≤K_S exp(γ(s−r)) for r≤s≤S since
Y* approaches the same diagonal
linearization exponentially as
s tends to −∞. A perturbation of
initial size δ=O(exp(−2γM)) therefore
stays within 2 K_S δ exp(γ(s+M)).
To check this, the integral of its
quadratic remainder under this bound
is at most a constant times
δ² exp(2γ(s+M)), strictly smaller
than K_S δ exp(γ(s+M)) for large M.
The resulting limsup error on a
fixed window is O_S(exp(−γM)).
Sending M to infinity proves the
theorem, since the original and
corrected amplitudes differ by O(a).

Before τ₀−M, starting at 1/2, h
is bounded away from zero and the
incoming error is uniformly small
for large M. Both sampled velocities
are negative. In the outgoing window
the limiting velocities cross zero
strictly at the stated offsets and
have no earlier zeros. The lap mesh
in τ is 2πa, tending to zero. This
proves the first reversal claims,
also for linear interpolation.

### Canceling the first component

For μ=−5/32 and ν=0 the constant
in the variation identity is K(Y₊).
K(Y₀)−K(Y₊)=O(u²) by its quartic
form. Hence β=O((1+τ)u) for large
τ and Y₁=O(1+τ). In this case we
can improve the remainder bound to

    |e(τ)| ≤ K₅ a² exp(γτ)
    while a² exp(γτ)≤c.

Indeed the forcing bound becomes
O(a²(1+τ)²+|e|²). Its first term
integrates to O(a² exp(γτ)) and
the second under the proposed bound
costs O(K₅² a⁴ exp(2γτ)). Choosing
K₅ large and then c small closes
the estimate. Consequently neither
reversal can occur after 1/2 and
before 2 log(1/a)/γ−O(1). This
is only a lower bound.

## Tests of the full system

Use a=1/(4πN) and interpolate
between whole laps as specified in
the plan. The [first table](tests.csv)
has three mean preparations. Here
are the unmodified launches μ=ν=0.

| N | Predicted mean reversal | Measured mean | Third velocity |
|---:|---:|---:|---:|
| 4 | 11.36102 | 11.36417 | 11.35009 |
| 8 | 12.49293 | 12.49372 | 12.48688 |
| 16 | 13.62483 | 13.62503 | 13.62167 |
| 32 | 14.75674 | 14.75679 | 14.75512 |
| 64 | 15.88864 | 15.88866 | 15.88782 |

Thus the sign failure at τ=12 was
expected from the growing mode.
At N=64 changing μ from zero to
−10/32 gave nearly the same mean
reversal time but changed Im W at
that event from about +1 to −1.
The sign of the outgoing error
is predictable too.

For μ=−5/32 in the [controls](controls.csv)
the first component cancels. At
N=64 and ν=±1/32 the mean reversed
near 17.951 in both runs. The third
velocity reversed near 16.079 for
negative ν and 19.823 for positive
ν. For all five nonzero R tests at
N=64 the predicted mean time was
within .00002 and the maximum
amplitude error at the predicted
time was below .006.

**A stronger delay than the lower
bound suggested.** At cancellation
with ν=0 the measured mean times
were 23.290, 26.689, 30.085 and
33.481. At N=64 neither velocity
reversed by τ=36. The increments
look close to 3 log(2)/γ, which is
about 3.396, as N doubles. This
suggests a third order growing
component. These data alone do not
establish its size or exclude
sensitivity to integration precision.

## Reproduction

Run `python3 escape.py` and
`python3 check.py --details` with
NumPy. The [driver](escape.py)
integrates the full equations by
the wave integral with the exact
linear sine kernels on each lap,
iterating the nonlinear remainder
at Gauss points. With 36 and 44
points the largest relative energy
drifts were below 1.2 × 10⁻¹⁴.
The largest difference in reported
outputs was below 3.6 × 10⁻⁷.
The [checker](check.py) evolves the
three rotating modes with Chebyshev
polynomials on half laps. Its drift
was below 1.7 × 10⁻¹⁴ and maximum
discrepancy below 7.9 × 10⁻⁷.
The two numerical methods are
convergence tests. They supply no
rigorous roundoff enclosure.

For background see [periodic
averaging](https://www.scholarpedia.org/article/Averaging)
and [classical resonance Hamiltonians](https://www.sciencedirect.com/science/article/pii/0301010495003959).
The endpoint constants and growing
window argument above refer to this
particular triangle and launch.
