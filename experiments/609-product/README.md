# 609 · A product at the common return

**At a fixed time one local velocity
gives the product of two input signs.**
All three waves start at rest. They
evolve under the same reciprocal
couplings until observation. No
subtraction of an earlier reading,
switch or feedback is required.

This uses the spatially uniform
[596 triangle](../596-rhythm/), with
**k=−1/2** on every link. The choice
makes the two linear frequencies
exactly 2 and 1. Their return removes
the leading linear signal. A quadratic
force oscillating at those frequencies
leaves a signed velocity behind.

## Return formula for general inputs

Write the real fields as 1+xᵢ,
the deficits as Uᵢ=1−(1+xᵢ)² and
G for the 3×3 matrix with diagonal
1 and off-diagonal −k. Then

    x″ = (1+x) ∘ (G U)
    E  = ‖x′‖²/2 + Uᵀ G U/4.

The symbol ∘ means componentwise
multiplication. The eigenvalues of G
are 2 in the mean direction and 1/2
on the sum-zero plane. The conserved
energy is nonnegative and controls
velocity and displacement magnitude,
so there is no finite-time escape.

Start with x(0)=aX, x′(0)=0.
Let M be the mean of X, yᵢ=Xᵢ−M
and V the mean of yᵢ². Use τ for
physical time. Separate the forces

    x″+2Gx = Q(x)+R(x)
    Q(x) = −G(x²)−2x ∘ (Gx)
    R(x) = −x ∘ G(x²).

The linear solution is aL with
Lᵢ=M cos(2τ)+yᵢ cos τ. Write
x=aL+a²W+O(a³) on a fixed interval.
Then W has zero launch data and
satisfies W″+2GW=Q(L). A direct
bound on the remainder follows below.

Taking the mean of Q(L) and then
subtracting it gives

    mean    −6M² cos²(2τ)−3V cos² τ
    residual component i
            −6Myᵢ cos(2τ) cos τ−(3/2)(yᵢ²−V)cos² τ.

For a zero-data oscillator of frequency
ω, the velocity at T=2π is the integral
of the force times cos(ω(T−τ)).
For ω=1,2 this equals cos(ωτ).
Orthogonality leaves only the matching
frequency. The mean contributes
−3πV/2 and component i adds −3πMyᵢ.
The linear velocity vanishes. Hence

    xᵢ′(2π)/a² = π(XⱼXₖ−Xᵢ²) + O(a)

where i,j,k are distinct. At m full
periods the same leading integral
is multiplied by m, for each fixed
m. This expansion alone gives no
uniform guarantee at growing m.

For X=(s,t,0), s,t=±1, the third
component isolates πst. Read
−sign U₃′ since U₃′=−2(1+x₃)x₃′.
The receiver starts blank. Giving
it a nonzero displacement could
introduce the negative square term.

The linearized velocity always
returns to zero at the common period.
At any fixed time an affine reading
of the linear state has form
A+Bs+Ct. Its sum on the two equal
pairs equals its sum on the opposite
pairs. One threshold therefore
cannot separate these labels.
Nonlinear postprocessing of linear
measurements would be a different
operation.

## A guaranteed interval for the sign

Use Euclidean norms. Let
0<a≤10⁻⁴ and 0≤τ≤6.29.
With X=(s,t,0), ‖L‖≤√2.
On an interval with ‖x‖≤1.5a,

    ‖Q(x)+R(x)‖ ≤ 6‖x‖²+2‖x‖³ < 14a².

The sine propagator divided by
frequency has norm at most one.
Duhamel's formula gives
‖x−aL‖≤14τa². This improves the
assumed bound, so continuity keeps
it valid throughout. The same
argument with a larger constant
works for fixed X on fixed intervals
by making a sufficiently small.

For the velocity remainder the
cosine propagator also costs at
most one. The remaining source
satisfies

    ‖Q(x)−Q(aL)‖
       ≤ 6(‖x‖+a‖L‖) ‖x−aL‖
       ≤ 252 τ a³
    ‖R(x)‖ ≤ 6.75 a³.

Integrating bounds the velocity
error by 5100a³. At the first return
this is at most .51a². Since
‖x″‖≤6a+14a²<6.01a, a time error
up to a/8 adds less than .752a².
Thus on that whole time window

    −st U₃′ ≥ 2(1−1.5a)(π−.51−.752)a²
             > 3.75a².

Even an additive error of magnitude
a² in U₃′ preserves the sign. Both
the allowed timing error and raw
signal shrink with a. This proof
uses exact alignment, exactly
uniform fields and nominal coupling.

## Why detuning matters

Perturb k to −1/2+αa and time to
2π+βa. The two linear frequencies
are now 2−αa+O(a²) and 1+αa+O(a²).
The perturbed linear velocity adds
a term of order a². The quadratic
coefficient tends continuously to
its nominal value by the same
integral formula. Hence

    x₃′/a² → πst+(s+t)(2πα−β).

Opposite inputs cancel the leading
detuning and timing errors. For equal
inputs one sign flips in the limit
if |2πα−β|>π/2. The equality case
needs higher terms.

## Numerical challenges

At a=10⁻⁴ and the first return the
values of x₃′/a² were 3.1411784
for (−,−), −3.1415925 for opposite
inputs and 3.1420075 for (+,+).
At 32 returns all four velocities
were still within .022 of the
predicted signed 32π, about 100.53
in magnitude.

| a | Correct at 1,2,4,8,16,32 returns | Failures |
|---:|---:|---|
| .0001 | 24/24 | None |
| .001 | 24/24 | None |
| .01 | 24/24 | None |
| .04 | 23/24 | (−,−) at 32 |
| .1 | 18/24 | All at 16 and both equal pairs at 32 |

Each correct nominal result had more
than a² of margin in U₃′ at the
sampled time. The late failures
disprove reliable repetition without
reset on this grid. They do not
erase the one-return guarantee.

The [detuning and timing controls](controls.csv)
gave 47/52 correct signs at each
tested amplitude and 46/52 with
margin above a². All misses were
equal pairs. As predicted, α=±1/2
and β=±2 each broke one equal pair.
For α=1/4 and inputs (−,−), the
leading prediction is zero. The
observed margin divided by a² at
a=10⁻⁴ was about −.000632. For
α=−1/4 and (+,+) it was +.000633.
Both are small compared to the
selected noise allowance.

## Independent checks and costs

Run `python product.py` and
`python check.py --details` with
standard Python. The [plan](PLAN.md)
defines the [return table](tests.csv)
and the controls. The driver evolves
the correction (x−aL)/a² by RK4 at
1024 and 2048 steps per period.
The replay evolves the full x/a
by degree-16 Taylor series at 64
and 128 steps per period. It
requires no subtraction of L.
The classification uses only the
final U₃′ in each implementation.

Relative energy drift in the driver
fell from 2.07 × 10⁻⁸ to
1.32 × 10⁻⁹ or below. Taylor drift
was below 10⁻¹⁴. The maximum scaled
refinement changes were 2.65 × 10⁻⁷
and 1.92 × 10⁻¹¹. Fine methods
agreed within 1.80 × 10⁻⁸. These
comparisons test the sampled values.
The small-amplitude guarantee follows
from the inequalities above.

The interaction computes a sign
product under a specific preparation.
The reader must know when to observe,
resolve a velocity and apply a sign
convention. In particular a scheduled
measurement at 2π needs an external
time reference. The triangle does
not supply a reset or a counter.
Since the launch is homogeneous
throughout the ring, no spatial
transport test is implied.
