# 610 · A larger product signal after many laps

**Waiting can raise the product
signal from order a² to order a.**
One common observation time then
works for all four inputs, with a
fixed timing allowance as a tends
to zero. Waiting longer can reverse
the answer, even for arbitrarily
small launches.

This is a result for the uniform
three-wave system of
[609](../609-product/). It requires
an external observation time. The
waves themselves interact throughout
without switches, intermediate
interpretation or extra energy.

## Where the accumulation comes from

Let the time be T. Start y=1+a q
with q=(s,t,0), independent signs
s,t, and zero speed. Put
k=−1/2+a d and let A be the matrix
with zero diagonal and ones off
diagonal. With L=Id−kA the exact
equations of [596](../596-rhythm/)
in these coordinates are

    q″ = −(1+a q) L(2q+a q²).

Products outside matrix actions
are componentwise. At |d|≤1/4 and
0<a≤1, L is positive definite with
eigenvalues 1−2k and 1+k. The
conserved energy per length divided
by a² is

    |q′|²/2 + uᵀL u/4,   u=2q+a q².

We test the signed margin

    −st U₃′/(2a) = st (1+a q₃) q₃′,
    U₃=1−y₃².

Thus a positive margin means the
sign of −U₃′ gives the product.

Set m=mean(q), x=q−m and
L₀=Id+A/2. The linear frequencies
are 2 for the mean and 1 for each
transverse component. In

    q″+2L₀ q = a N(q) + a² R(q,a),
    N = 2d A q − L₀(q²) − 2q L₀ q,
    R = d A(q²)+2d q A q−q L₀(q²)+a d q A(q²),

the mean and transverse parts of N
are respectively

    4d m−6m²−3 mean(x²),
    −2d x−6m x−1.5[x²−mean(x²)].

Use rotating amplitudes

    z = (m−i m′/2) exp(−2iT),
    w = (x−i x′) exp(−iT).

Their derivatives use the mean and
transverse forces times −i exp(−2iT)/2
and −i exp(−iT), respectively. Write
m and x as the real parts of the
inverse rotations. Holding z,w fixed
and averaging over one lap keeps
only terms with matching frequencies.
In slow time τ=aT this gives

    ż = 3i mean(w²)/8 − i d z,
    ẇ = 3i z conjugate(w)/2 + i d w.

Here and below dots mean slow time
derivatives of the averaged motion.
The square of a transverse wave
supplies the mean frequency, while
mixing the mean with the conjugate
transverse wave feeds the lower
frequency back. Direct differentiation
shows that 4|z|²+mean|w|² stays
constant. This prevents unlimited
accumulation.

## Accuracy over many laps

For any fixed slow horizon S, the
rotating amplitudes differ from the
averaged ones by O(a) uniformly for
0≤T≤S/a, including |d|≤1/4. This is
the usual [periodic averaging](https://www.scholarpedia.org/article/Averaging)
argument. Here is an explicit, very
loose bound.

Use the maximum of the four complex
magnitudes as norm. The averaged
solution stays within radius 2.
Indeed its invariant is at most 2
and the three w components sum to
zero, so each |wᵢ|²≤2 mean|w|².
In the ball of radius 3 the exact
rotating system has form

    Y′ = a f(T,Y) + a² g(T,Y,a).

There |q|∞≤6 and the maximum row
sums of A,L₀ are 2. Thus |N|∞≤222,
|R|∞≤594 and N is Lipschitz in q
with constant 73. Recovering q
from Y costs a factor at most 2,
and taking the transverse part
costs at most 2. We can use

    |f|≤444,    |g|≤1188,    Lip(f)≤292.

The periodic time primitive of
f−mean_T(f) starting at zero is
bounded by 2π·888 with derivative
in Y bounded by 2π·584. Integrate
along Y and use |Y′|≤1632 a.
Grönwall's inequality bounds the
amplitude error by

    a [2π·888 + S (2π·584·1632+1188)] exp(292 S).

Whenever this is below one, the
exact solution cannot leave the ball
before S. This proves the asymptotic
claim. The bound is much too large
to certify the simulated amplitudes.

## Two input types

Initially take d=0. For opposite
signs the averaged solution is

    z = i tanh(√6 τ/4)/√6,
    w = (s,t,0) sech(√6 τ/4),

as direct substitution verifies.
At a whole lap the predicted q₃′
is −2 Im z−Im w₃. At τ=1/2 this
is below −.24.

For matching signs take (+,+).
The other case is obtained by
negating and conjugating z,w,
preserving this velocity at whole
laps. Write w for w₃ alone. The
remaining two components equal
−w/2, giving

    ż = 3i w²/16,     ẇ = 3i z conjugate(w)/2,
    z(0)=2/3,         w(0)=−2/3,
    4|z|²+|w|²/2 = 2.

For both sign types the predicted
velocity at a whole lap starts as
st τ/2+O(τ²). This coefficient
matches the secular term in 609.
We need a bound at finite τ.

### A common time with error allowance

Write z=A+iB, w=u+i v for (+,+).
On 0≤τ≤1/2, |z|≤1/√2 gives

    |w| ≤ (2/3) exp(c τ) < 1.14,   c=3/(2√2),
    |w−w(0)| ≤ (2/3)(exp(c τ)−1) < .47,
    |z−z(0)| ≤ (exp(2c τ)−1)/(24c) < .075.

Thus A>.59 and |B|≤.244τ.
We have

    u̇ = 1.5 (A v−B u),    v̇ = 1.5(A u+B v),
    Ḃ = 3(u²−v²)/16.

In fact u≤−2/3 and v≤−.59τ.
Under these inequalities B is
nonnegative since |v|<.47. Hence
v̇<−.59 and for positive τ

    u̇ ≤ 1.5 [−.59² + .244·1.14] τ < 0.

The inequalities start strictly
for small positive τ since v̇(0)=−2/3
and ü(0)=−7/12. Continuity gives
them throughout. At 1/2 the velocity
−2B−v therefore exceeds .145.

For detuning d, the extra terms
are pure rotations. The invariant
and exponential bound on |w| still
hold. For opposite signs use the
scalar w in (s,t,0)w with |w|≤1
and |z|≤1/√6. For either input
type let E=|Δz|+|Δw| relative to
the d=0 average. The two equations
give the upper derivative bound

    Ė ≤ 1.71 E + 1.85 |d|.

For matching signs the coefficient
of |Δz| is at most 1.5·1.14, and
that of |Δw| at most
3·1.14/8+1.5/√2. The opposite case
uses 1.5 and 1/2+1.5/√6. Thus
E(1/2)<1.5|d| for d≠0, and the
velocity cost is at most 3|d|.

A clock error h shifts the predicted
velocity to

    −2 Im(z exp(2ih)) − Im(w₃ exp(ih)).

The change at fixed τ=1/2 is at
most (4/√2+1.14)|h|≤4|h|. Choose
the nearest whole lap to 1/(4πa)
laps, with any fixed rule at ties.
At that time plus h the slow time
is 1/2+O(a), costing only O(a) more.
The full normalized margin also
includes the factor 1+a q₃. All
these O(a) terms are uniform by
the finite horizon argument.

Consequently for sufficiently small
a, **|d|≤1/128 and |h|≤1/64 give
normalized margin at least 1/32**.
Indeed .145−3/128−4/64 exceeds
1/32. Thus even an additive error
strictly below a/16 in U₃′ is
tolerable. This requires the initial
amplitude scale and the nominal lap
to be known. The coupling tolerance
itself shrinks with a.

## Why a later lap can fail

For matching signs (+,+) at d=0
the averaged system conserves

    Re(conjugate(z) w²) = 8/27.

Its derivative vanishes since the
derivative inside the real part is
purely imaginary. Neither factor
vanishes. Follow continuous angles
θ=arg z, ψ=arg w from 0 and π.
Then

    θ̇ = 1/(18 |z|²) ≥ 1/9,
    3π/2 < 2ψ−θ < 5π/2.

The second relation follows by
positivity of the cosine and
continuity. At θ=5π/2, reached by
τ=45π/2, ψ lies between 2π and
5π/2. Both imaginary parts are
positive. The whole-lap velocity
is strictly negative. The nearest
whole lap to this fixed slow time
therefore fails for sufficiently
small a by the same averaging
argument. This refutes indefinite
accumulation even in the weak limit.

## What the full equations did

Use a=1/(4πN) at T=2πN b+h,
so τ=b/2+a h. The [104 tests](tests.csv)
include zero-offset laps and longer
runs for N=4. With b=1, d=h=0 the
minimum full normalized margin and
maximum amplitude discrepancy over
the four signs were

| N | Margin | Discrepancy |
|---|---:|---:|
| 1 | .241250 | .028613 |
| 2 | .242854 | .012828 |
| 4 | .242564 | .006045 |
| 32 | .242471 | .000716 |

The full readout failed on 14 rows,
the average on eight. Matching signs
failed in both at N=4, b=16. More
surprisingly the full opposite pair
gave q₃′≈+.308 at b=24, where the
average predicted −.8165. At this
amplitude the long run has left the
nominal averaged trajectory. A clue
is the linearization at its limiting
point z=i/√6, w=0,

    ẇ = −(√6/4) conjugate(w).

Real transverse errors contract
but imaginary ones grow. Determining
what seeds that growth in the actual
equations needs a further test.

The [200 controls](controls.csv) at
N=4,16 shift the timing and coupling.
Both models missed eight rows each.
The minimum sampled full margin
within the target box was .221081.
At N=4, d=−1/4, h=1/64 the (+,+)
margin was about −.01285. The table
checks samples only. The guarantee
on the whole box is asymptotic.

Run `python3 resonance.py` with
NumPy and `python3 check.py --details`.
The [driver](resonance.py) extrapolates
modified midpoint steps through order
12 and refines the full trajectories
from at least 24 to at least 32 steps
per lap. The [checker](check.py)
uses scalar Taylor recurrences for
the full system and reduces the
averaged transverse motion to one
complex factor. The largest normalized
discrepancy was below 3.4 × 10⁻¹¹
on refinement and 5.0 × 10⁻¹⁰ on
replay. Normalized full energy drift
was below 3.1 × 10⁻¹¹ and averaged
invariant drift below 1.8 × 10⁻¹³.
These are convergence checks under
the [plan](PLAN.md), without rigorous
numerical error enclosures.
