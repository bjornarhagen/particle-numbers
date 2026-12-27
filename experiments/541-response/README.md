# 541 · The missing high mode changes the answer

**The full perturbation follows the scalar
model with coefficient 1/4. Omit the high
component at launch and the coefficient
changes to zero.** At n=4096 both numerical
tests were within .000075 of their predicted
response and over .054 from the alternative.
This checks [540's averaging](../540-tail/)
on a pure carrier at two finite times.

For example at physical time 6, low mode 2
and n=4096, the computed response with the
full perturbation was −.280301, close to
−.280272 from the scalar model. Removing
the high component at launch gave −.335089,
close to the changed prediction −.335092.

Here are the largest absolute discrepancies
over both times and all three low modes
at each count, rounded to millionths.

| Carrier n | Full perturbation | Changed launch |
| ---: | ---: | ---: |
| 64 | .004713 | .002943 |
| 256 | .001291 | .000654 |
| 1,024 | .000304 | .000167 |
| 4,096 | .000074 | .000011 |

An individual comparison need not improve
at every step. For example at time 2 and
mode −2 the full error went from .000056
to .000074 on the last step. Also the two
signs of the low mode have the same scalar
prediction but distinct finite responses.
Their high partner frequencies differ.
Indeed with k=n/R and ω=l/R the free
frequencies alone give

    2Ωₙ−Ω₂ₙ₋ₗ = ω−51/(64k)+O(1/k²).

Changing the sign of l therefore does not
just negate this frequency difference at
finite n. The nonlinear terms and the
remaining rapid oscillations can also
affect these finite-time errors.

## Why three modes suffice

Use the scaled field U=exp(t/4)u of
[540](../540-tail/) and write a=exp(−t/2),
R=5/2. With no ripple or tuning,

    U(θ,t)=exp(inθ)Y(t),     Y″+Ωₙ²Y=−aY³,

where Ωⱼ²=j²/R²−17/16, Y(0)=1 and Y′(0)=−1.
Y stays real. Differentiating the unit-phase
launch in direction αₗ gives

    V(θ,0)=exp(ilθ)−exp(i(2n−l)θ),     V′(θ,0)=−V(θ,0).

The derivative of the cubic at U applied
to V is 2|U|²V+U² conjugate(V). The second
term pairs mode l with 2n−l and vice versa.
With real coefficients A and B the two-mode
form of V is therefore preserved exactly.
Writing ω=l/R and λ=√(17/16−ω²) gives

    A″−λ²A=−aY²(2A+B),       A(0)=1,    A′(0)=−1,
    B″+Ω₂ₙ₋ₗ²B=−aY²(2B+A),   B(0)=−1,   B′(0)=1.

The control starts B and B′ at zero.
It still evolves the full second equation.
This is a different direction in the
linearized data. The mode from the actual
phase correction in 540 has B(0)=−1.

## Why the high mode contributes

For a fixed time interval and large n, put
k=n/R. The leading terms from [540's
averaging argument](../540-tail/README.md#verify-the-average)
are Y≈cos(kt) and B≈−cos((2k−ω)t). In the
first low-mode equation, the slowly varying
part of 2Y²A is A. But the high component
also leaves a slowly varying term because

    cos²(kt) cos((2k−ω)t)
      = cos((2k−ω)t)/2 + cos(ωt)/4 + cos((4k−ω)t)/4.

The middle term keeps the low frequency
even as n increases. Its sign in the
forcing is positive because B starts with
the opposite sign. This gives the scalar
equation

    w″−λ²w=−a w+ρ a cos(ωt),   w(0)=1,   w′(0)=−1

with ρ=1/4. The changed launch lacks the
order-one high oscillation. The generated
B is small on a fixed interval by the
high-frequency propagator in 540, so that
control predicts ρ=0.

We compare the values

    exp(−λT)[A′(T)+λA(T)],    exp(−λT)[w′(T)+λw(T)]

at identical finite T. This removes the
dominant exponential growth in the low
mode. The scalar here has not been taken
to its later limit in 540.

## Independent numerical checks

The [driver](response.py) uses fourth-order
Runge–Kutta. For an oscillator at frequency ν
it evolves the coefficients of cos(νt) and
sin(νt) by variation of constants. For A it
evolves exp(−λt)(A′+λA) and exp(λt)(λA−A′).
The scalar equation uses ordinary physical
position and velocity.

The [replay](check.py) uses two-stage Gauss
integration. It restarts the high-frequency
rotations at each step. At Gauss nodes cᵢ,
the stage positions for a high oscillator
of frequency ν are its free positions plus

    (h/ν) Σ Gᵢⱼ sin[(cᵢ−cⱼ)hν] fⱼ,

with step h, Gauss coefficient matrix G
and stage forces fⱼ. For the low position
it uses A+cᵢhA′ plus h² times row i of G²
applied to the stage accelerations. Four
successive substitutions starting from
the free high positions and the linear
low prediction approximate the implicit
stages. Both programs pack two independent
real variations into complex arithmetic
after deriving the real system above.

For a separate scalar check use the growing
and decaying homogeneous solutions with
exponents μ−j/2 for μ=λ,−λ. Start with
coefficient one at j=0. Each subsequent
coefficient is the negative of the previous
one divided by (μ−j/2)²−λ². For the unit
cosine forcing use μ=iω and the real part,
starting at j=1 with the reciprocal of
that denominator. The checked modes have
no zero denominator in these recursions.
The checker sums through j=44 and solves
for the homogeneous weights from the two
initial conditions.

### Resolution and scope

Take **carrier phase** to mean Ωₙ t. The
driver uses at least 24 and 48 steps per π
of this phase. The checker uses at least
30 and 60, based on the slightly faster kt.
Both reach each required time exactly in
the step schedule. The driver's scalar
check uses 256 and 512 steps per unit time.

Doubling resolution changed the responses
by at most 7.57·10⁻⁹ in the driver and
1.77·10⁻⁹ in the checker. The finer runs
agreed in all displayed columns in the 24
[tests](tests.csv) and 24 [controls](controls.csv).
The smallest distance to a rounding boundary
in the replay was over 1.79·10⁻⁹. Each
column, including the absolute error, rounds
independently to millionths. A printed zero
can be a small nonzero value.

All planned numerical comparisons passed.
These checks supply no rigorous error bars.
They test a pure carrier and its first
variation at fixed times. They do not
compute the tuning coefficients or establish
uniform invertibility for rippled carriers.
Those arguments are in [540](../540-tail/).

    python -B response.py
    python -B check.py --details
