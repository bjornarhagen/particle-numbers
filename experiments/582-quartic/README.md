# 582 · Can a fresh receiver keep a record in its energy?

**Yes.** On the rectangle below a short
interaction leaves more receiver energy
for matching signs, even at the exact
collision of three carrier integrals.
The record survives any finite wait in
the isolated model. This computer-assisted
result uses the arithmetic assumptions
of 575. The energies are small and the
switch supplies their leading term.

[575](../575-enclosure/) found an exact
collision. Two sign products can give
the same carrier energy E, momentum P
and charge Q at a common release q.
At least one local reading still tells
them apart. Here we ask whether a
second field C can keep that information
in a **conserved total** even if we wait
before reading it.

## The experiment

Use the [575 equations and launch](../575-enclosure/README.md#what-must-be-equal)
on the periodic line of length 96.
Keep b=11/96, zero shift, β=.66,
σ=1, and ρ=±1. Test every point of

    α=.7336+.002x,   −1≤x≤1,
    919/64 ≤ q ≤ 921/64.

The product equals ρ. Reversing both
signs conjugates the signal without
changing v. At q break the coupling
between u and v. Let v travel freely
for τ. Take C initially 1 at rest and
couple it to v everywhere for a duration h.
During contact the equations are

    C_tt − C_ss = (1−C²−2|v|²) C,
    v_tt − v_ss = (1−2C²−16|v|²) v.

Here s is position. C stays real by
uniqueness. After contact set C and v
free again. All switches keep the fields
and velocities continuous and change
only the forces. The same schedule can
be used for both signs. We allow

    0 < h ≤ 1/1024,    0 ≤ τ ≤ h.

The free receiver equation removes
the term −2|v|²C. Multiplying by C_t
and integrating by parts on the ring
shows that its energy

    E_C = ∫ [(C_t²+C_s²)/2 + (1−C²)²/4] ds

is constant thereafter. The positive
energy controls the gradient and the
deviation of |C| from one, so the
[continuation argument of 569](../569-certificate/README.md#the-continuous-model)
applies at every finite later time.

### Work and the fourth moment

The signal-carrier interaction energy
at q is ∫(|u|²−1)|v|² ds. Removing it
changes the total by its negative. We
can leave u to evolve separately. If
it is discarded its isolated energy
also leaves the system. At this stage
[575's collision](../575-enclosure/README.md#the-collision)
gives identical E,P,Q for v before
the second coupling, including the free
flight. Other data of v can differ.

Turning on the interaction with C costs
zero energy because C=1. Turning it off
adds work

    W = ∫(1−C²)|v|² ds

evaluated at the end of contact. In
particular

    E_C + E_v,after = E_v,before + W.

Write I₀(s)=|v(s,q)|² for the release
intensity and X=∫I₀² ds. We will show
that **both** E_C/(2h²) and W/(2h²)
approach X. The external switch can
supply different amounts of energy to
the two inputs even with an identical
timing rule. At leading order it pays
for the receiver record.

## A finite contact estimate

The following argument is analytical
given the field bounds of 575. Use
spatial L² norms and measure elapsed
time from q.

### Keeping both fields bounded

First, E_v,before < .2 throughout
the rectangle. At either fixed q edge
of 575 the true E/|Q| is below 2.5
for every x. The measured values were
below 2.49, and the vector and amplitude
chord errors together were below .001.
While still coupled to u,
[566](../566-invariants/README.md#how-much-can-the-curves-bend)
gives |E′|≤9E. The nearer q edge is at
most 1/64 away. Thus with |Q|<.066,

    E ≤ 2.5·.066 exp(9/64) < .2.

This energy remains constant during
free flight. During contact the combined
energy is the same number. Indeed with
z=1−C² its potential beyond |v|²/2 is

    z²/4 − z|v|² + 4|v|⁴ = (z/2−|v|²)² + 3|v|⁴.

Consequently throughout both stages

    ‖(v,v_s,v_t)‖₂ ≤ √.4 < .64.

The change from the release field by
elapsed time t has L² norm at most
.64t and gradient norm at most 1.28.
By the [periodic variation inequality](../566-invariants/README.md#how-much-can-the-curves-bend)
its supremum squared is at most
(.64t)²/96+1.28·.64t. This is below
.05² for t≤2h. At release |v|<.2
by 575, so |v|<.25 until separation.

As long as |C|≤2 its wave source has
magnitude below 8. The one-dimensional
wave integral over the past cone gives
|C−1|≤4h²<10⁻⁵. This rules out a first
exit. Using |C|<1.00001 in the source
now gives magnitude below .14, hence

    |C−1| ≤ .07 h².

### Two traveling derivatives

Write the source for C as −2J with

    J = C|v|² + (C²−1)C/2,
    η = .6h + h².

For 0≤t≤h and any spatial translation
|r|≤h−t, the translated v at elapsed
time τ+t differs from the release v
in L² by at most .64(τ+t+|r|). Use
the velocity bound for elapsed time
and the release gradient bound for
translation. For intensity multiply
by the sum of the suprema, below .45.
The result is less than .6h. The two
remaining terms of J−|v|² cost at most

    √96 · .07 h² (.25² + 2.01·1.00001/2) < h².

Thus every such translated J differs
from I₀ in L² by at most η.

At the end of contact define

    Z± = −(C_t ± C_s)/(2h),    D = (1−C)/h².

Integrate along characteristics. Each
Z± is the average of J at positions
s±(h−t) and elapsed times τ+t over
the contact. D is the average of J
over the cone 0≤t≤h, |r|≤h−t, with
measure dr dt/h². These formulas follow
from the zero initial displacement
and velocity of C−1. By the preceding
bound and the triangle inequality,

    ‖Z±−I₀‖₂ ≤ η,    ‖D−I₀‖₂ ≤ η.

### Energy and work

The kinetic and gradient energies
together divided by 2h² equal the
average of ‖Z+‖₂² and ‖Z−‖₂². Each
differs from X by at most 2√X η+η².
The normalized potential is bounded
by 96(2.01·.07)² h²/8 < h²/4. Thus

    |E_C/(2h²) − X| ≤ 2√X η + η² + h²/4.

Write I₁ for the last carrier intensity.
We have ‖I₁−I₀‖₂≤η. The normalized
work is ∫[(1+C)/2] D I₁ ds. Replacing
the prefactor by one costs at most
.035h²(√X+η)²<h²/4, since √X≤.2·.64.
The remaining inner product differs
from X by at most 2√X η+η². The same
bound therefore holds for W/(2h²).
Both limits follow uniformly. The
carrier energy change divided by 2h²
tends to zero.

## Enclosing the release integral

Use the [575 energy certificate](../575-enclosure/README.md#six-approximate-waves-per-sign)
with its numerical assumptions and
the same candidate generator. In each
of two time slabs let

    q=(919+j+θ)/64,   j=0,1,    0≤θ≤1.

The six time polynomials at different
amplitudes are interpolated in x.
The energy method checks the equation
on continuous space, time and amplitude.
We require energy norm error r<4·10⁻⁸
in each final slab, and |v|<.2 as in
575. The [driver](quartic.py) replays
this part of the certificate.

### A polynomial for the measurement

Use a second polynomial z solely for
evaluating X. Its coefficients are
the stored results of multiplying the
six high-part detector arrays by
575's interpolation matrix. Write

    z = Σᵢⱼ aᵢⱼ xⁱ θʲ,   0≤i≤5,   0≤j≤12.

Each aᵢⱼ is a trigonometric interpolant
on N=3073 sites, so its spatial L²
norm equals the grid norm with weight
96/N. Its supremum is below 6 times
that norm. In the following bounds
write S for the sum of all coefficient
norms. The driver checks S<.30.

The [575 interpolation matrix](../575-enclosure/README.md#bounding-the-coefficients)
has absolute row sums below 500. At
each of the six nodes the sum of time
coefficient norms is below 30. With
ε=1.12·10⁻¹⁶, ten roundings per term
cover conversion of the rational weights,
products and sums in each row. Omission
of the small initial arrays costs at
most 3.2·10⁻¹² by the bound on the
absolute interpolation weights. Thus
the L² distance from the 575 candidate
is below

    10ε·6·500·30 + 3.2·10⁻¹² < 2·10⁻¹⁰.

### Spatial quadrature

For each x,θ the part of z above N/4
in absolute turn count has norm below
10⁻⁸. The code checks this uniformly
using the normalized centered second
difference Dₛ of [569](../569-certificate/README.md#cubic-aliasing),
whose symbol there is at least 1/2.
For k=1,…,11 bound this norm by

    2ᵏ ( Σᵢⱼ ‖Dₛᵏ aᵢⱼ‖₂ + 3kε S ).

Use the smallest bound. The additive
term pays for each Dₛ implemented by
two contractive half differences. Norm
and positive sums carry 10⁻⁷ relative
guards as in 569. Each coefficient
norm uses at most 6146 squares. Even
10⁶ roundings per term cost less than
10⁻⁹ relatively under those assumptions.

Removing these high modes makes the
grid quadrature exact for the quartic
since 4⌊N/4⌋<N. The removed norm has
the same bound on the grid and on the
ring. The supremum change from this
removal and from forming z is at most
6(10⁻⁸+2·10⁻¹⁰). Thus along all the
segments used for comparison we may
use |v|≤.21 and ‖v‖₂≤.31, including
the true-to-candidate comparison by
the energy bound.

For the quartic integral or its grid
sum the gradient norm in these norms
is at most 4·.21²·.31<.055. Charge
the high-mode cost twice, to restore
the continuous and grid quartics.
The total error before interpolating
the parameter grid is below

    .055 (4·10⁻⁸ + 2·10⁻¹⁰ + 2·10⁻⁸) + 10⁻¹⁰ < 7·10⁻⁹.

The 10⁻¹⁰ covers evaluating z at the
dyadic arguments, forming the grid
quartic, table rounding and replay
tolerances. There are fewer than 100
operations on any coefficient path
through the powers and the two sums
for z. Use 100ε S in L² for this
evaluation. Fewer than 10,000 roundings
then suffice on each term of the
positive quartic sum, whose value is
below .21²·.31². The table rounds to
10⁻¹² and the replays allow one final
unit per entry.

### Both parameter directions

Sample x in steps of 1/32 and θ in
steps of 1/64. For the x direction put

    L₁=Σᵢⱼ i ‖aᵢⱼ‖₂,    L₂=Σᵢⱼ i(i−1) ‖aᵢⱼ‖₂.

For θ use j in place of i. These bound
the first and second derivatives of z
in spatial L². The Hessian norm of the
grid quartic is at most 12·.21²<.54.
By the chain rule its scalar second
derivative in the chosen direction is
bounded by .54 L₁²+.055 L₂. Multiply
by the squared parameter step divided
by eight for the deviation from the
chord. The two allowances add since
interpolation in either coordinate
preserves a uniform bound in the other.

The [first table](tests.csv) records
the minimum and maximum over sampled
θ at each x node. Use the extrema over
all rows of one sign, including the
row paddings, to cover the full rectangle.
The [second table](controls.csv) expands
these intervals by the analytical
error for each contact duration. For
√X use the square root of the upper
bound rounded strictly up to 10⁻¹²
by integer arithmetic. All subsequent
rounding is outward.

### What the checks do

The [checker](check.py) reruns the
shared residual bound. At each time
and amplitude node it also evaluates
the time polynomials first by Horner's
rule and then interpolates the six
values directly with Lagrange weights.
It checks the reported energy and
work bounds separately using decimal
square roots bracketed by integer
squares and exact rational arithmetic.

An independent numerical test evolves
the scaled carrier in [566's spatial
finite differences](../566-invariants/check.py)
at 24 sites per unit length and 512
steps per time unit. It checks x=−1,0,1
at q=919/64,920/64,921/64 on both
products. Return v to physical units
and use C−1 for receiver displacement
to avoid subtracting nearly equal
values. Take one RK4 step per short
free or coupled interval at h=2⁻¹⁰
and 2⁻¹⁶ with τ=0,h. This gives 72
finite contact cases. A free step
without coupling must leave C exactly
in its vacuum. The checker measures
both E_C and W at separation. It then
tracks E_C for one additional free
time unit for each sign at x=0,
q=920/64 and τ=h=2⁻¹⁶. These are
numerical challenges. The proof uses
the analytical receiver bound.

The two orders of evaluating the same
polynomials agreed within 10⁻¹². The
finite difference values of X differed
by less than 2.65·10⁻¹⁴. All 72 pairs
of normalized contact energy and work
were inside the predicted intervals.
The normalized energy drift after one
more free time unit was below 5.2·10⁻¹⁹
in the two central cases.

## What the bounds decide

The [planned](PLAN.md) fourth-moment
and energy separations both passed.
Rows below show intervals in units of
10⁻⁶. The first is X at release. The
rest apply to both E_C/(2h²) and
W/(2h²). Omitted powers are in
[controls.csv](controls.csv).

| h | Matching interval | Opposite interval | Guaranteed raw energy gap |
| --- | ---: | ---: | ---: |
| Release | 194.015318 to 195.129529 | 181.119144 to 182.311214 | — |
| 1/1024 | 177.036036 to 212.108811 | 164.687561 to 198.742797 | Inconclusive |
| 1/2048 | 185.678193 to 203.466654 | 173.055645 to 190.374713 | Inconclusive |
| 1/4096 | 189.884832 to 199.260015 | 177.125415 to 186.304943 | >4.26·10⁻¹³ |
| 1/8192 | 191.959587 to 197.185260 | 179.131778 to 184.298580 | >2.28·10⁻¹³ |
| 1/65536 | 193.759391 to 195.385456 | 180.871761 to 182.558597 | >5.21·10⁻¹⁵ |

The normalized error allowance increases
with h. The disjoint ranges at 1/4096
therefore work for every 0<h≤1/4096,
including delays anywhere in [0,h].
This is uniform even if the two input
settings vary independently inside the
rectangle. In particular it holds at
the common exact collision of 575.
The longer two durations give overlapping
enclosures. They do not establish a
failure of discrimination.

One calibrated rule is to report
matching signs for

    E_C > 2h² · .000188.

At h=1/4096 the threshold is about
2.24·10⁻¹¹. The guaranteed absolute
margin exceeds 2·10⁻¹³. Shorter contact
improves the normalized approximation,
but the raw signal vanishes quadratically.
This readout needs a sufficiently accurate
measurement of energy over the whole
ring, including velocity and gradient.

There is some tolerance to contact
duration error. For example let the
nominal duration be h₀=1/8192, with
actual h within .4% of h₀. Use h₀
in the threshold. Since h<1/4096,
the corresponding table row gives

    .996² · 189.884832 > 188,
    1.004² · 186.304943 < 188.

Thus the calibration still works for
τ≤h with exact readout. This timing
condition is about the interaction.
Conservation removes any need to
measure how long C has been free.

### The order can depend on flight time

In [581's numerical table](../581-output/tests.csv)
the column M is twice the fourth moment
at the **start of contact**. That study
uses the rounded estimate from 574
and a much longer free flight. At each
T=18,19,20,21,22 the observed ordering
is reversed. For example at T=18,
M was .0003005567564 for matching
and .0003150625801 for opposite signs.
Here at release our intervals imply
M≥.000388030636 for matching and
M≤.000364622428 for opposite signs.
The two leading coefficients need
not use the same intensity profile.

The later calculations suggest looking
for a reversal during free flight.
They provide no certified crossing
time for that rounded pair or for the
unknown exact collision. Our proof
only covers the short delays specified
above.

    python run.py 582
    python -B experiments/582-quartic/check.py --details
