# 605 · A certified 512-cycle phase record

**One instantaneous marker reading
can identify any of the first 512
peaks in this nonlinear launch.**
The result includes the specified
measurement and timing errors. It
is a computer-assisted proof for the
spatially uniform ODE, with exact
integer and rational checks. The
observer still supplies a phase
reference, the range of possible
counts and a decoder.

## Claim

Use [600's triangle and marker](../600-beats/),
all couplings 1/4, A=10⁻⁴, and
initial fields

    y = 1 + A u,   u=(X+Y, X+Y, X−2Y),
    X(0)=Y(0)=1,   X′(0)=Y′(0)=0.

Let ω=√(5/2), M=A(Y−iY′/ω). The
decoder selects the nearest of the
512 angles 2πnω modulo 2π, n=0,…,511.
There are exactly 512 maxima of X
on 0≤t<3212 including launch. At the
nth one accept a sample up to 10⁻⁵
early or late, with a further complex
measurement error of magnitude at
most 10⁻⁷ on M. This decoder returns
n. At launch use a nonnegative time
or the time-reversed continuation.

The label n is verified against the
ordered peaks, never supplied to the
decoder. This certifies the nominal
launch. [600's detuning experiments](../600-beats/README.md#nonlinear-test)
show why that qualification matters.

## A check on the whole time interval

Use primes on u for time derivatives,
Euclidean norms on triples and
componentwise squares. With G having
diagonal one and off-diagonal −1/4,

    u″ = F(u) = −diag(1+A u) G (2u+A u²).

The eigenvalues of G are .5,1.25,1.25.
The solution exists for all finite
times by positive conserved energy.
The approximate path below starts at
exactly the same position and velocity.

### Constructing the path

In step i use z=4t−i on [0,1] and
degree 32 integer polynomials x,w.
The candidate displacement is
ũ=(x,x,w)/S with S=10⁵⁶. Write
D=10000S. Thus the first physical
field is (D+x)/D and the last is
(D+w)/D. Let

    B = −2D x−x²,       C = −2D w−w²,
    L = (D+x)(3B−C),    N = (D+w)(4C−2B).

These are polynomials. The candidate
force on u is (L,L,N)/(4D²S). For
j=0,…,30 the [driver](counter.py)
forms x_{j+2} by rounding

    L_j / [64 D²(j+1)(j+2)]

to the nearest integer, ties upward.
Use N_j for w. This follows from
d²/dt²=16 d²/dz². Coefficients through
j suffice to compute these two terms.
On the first step take x₀=2S,w₀=−S
and both slopes zero. At a step
boundary copy the sum of each
polynomial's coefficients and the
sum of its derivative coefficients
to the next constant and linear terms.
Position and velocity are continuous
without any rounding or jump.

What matters for the proof is the
path actually obtained. Bound ‖ũ″−F(ũ)‖
throughout a step by

    [2 |L−64D² x_zz|₁ + |N−64D² w_zz|₁]/(4D²S),

where |·|₁ sums absolute coefficients
through degree 96. This covers the
Taylor truncation and all integer
rounding in one residual. The
[controls](controls.csv) give maxima
over blocks of 176 steps, with defect
in units of 10⁻³⁶ rounded up. Require
defect <10⁻²² in physical time for u
on every step and |x|₁,|w|₁≤5S.

### The linear oscillations do not amplify the error

For e=u−ũ use

    R² = ‖e′‖² + 2 eᵀ G e ≥ ‖e′‖² + ‖e‖².

Assume R≤1 up to a possible first
exit. Along each intervening segment
the largest component magnitude is
at most 6. With B₀=6 the nonlinear
derivative satisfies

    ‖DF + 2G‖ ≤ 4(2A B₀ + A² B₀²) = L₀.

Indeed differentiating the leading
diagonal factor costs at most
1.5(2A B₀+A²B₀²) by absolute row
sums of G. The other term is
−2 diag(1+A u) G diag(1+A u).
Subtracting −2G costs at most
2·1.25(2A B₀+A²B₀²) in operator norm.

In the derivative of R², −2Ge
cancels exactly. Since
‖e′‖ ‖e‖≤R²/2,

    R′ ≤ (L₀/2) R + 10⁻²².

At zero use the upper right derivative.
Continuity passes this estimate between
steps. The whole exponent is below
eight. Consequently

    R ≤ 3⁸ · 3212 · 10⁻²² < 10⁻¹².

This rules out first exit. The
piecewise acceleration error is below
4·10⁻¹² by ‖DF‖≤2.5+L₀<3 and the
residual bound. Projecting to X or Y
cannot increase these errors since
X is the mean and Y=(u₁−u₃)/3.

### Certifying every event

Let V be the z derivative of 2x+w.
Then the candidate X′=4V/(3S).
Check both endpoint signs with
|V|>10⁻¹¹ S except for the known
launch zero. Two tests cover whole
steps.

1. If |V₀| exceeds the sum of other
   absolute coefficients by more
   than 10⁻¹¹ S, X′ keeps this sign.
2. Otherwise require that the same
   dominance test on the derivative
   of V passes with margin S/100.
   The candidate X″ then has magnitude
   greater than 16/300 with fixed
   sign. The true X′ is strictly
   monotone. The endpoint signs tell
   whether there is exactly one
   maximum, one minimum or neither.

The [table of peaks](tests.csv)
copies t,Y,Y′ from the nominal
[600 simulation](../600-beats/tests.csv),
all scaled by 10⁹. For each interior
maximum take the saved time and
check the candidate V exactly at
that time ±10⁻⁸. Require both points
inside its step and a crossing from
positive to negative with the same
10⁻¹¹ S sign margin. This proves
the timestamp accuracy without
assuming any error model for 600.
At the saved time verify that the
two marker coordinates Y,Y′ each
agree with the polynomial values
within 10⁻⁸.

## Marker distances

All [planned checks](PLAN.md) passed.
Of 12848 steps, 10757 were certified
by velocity sign and 2091 by curvature.
There were 512 maxima and 511 minima.
The largest reported defect was
10⁻³⁶, below the requirement. The
coefficient norm bound on position
was at most 4. No precision increase
was needed.

For peak n let θ=2πnω. The last two
reference columns c12,v12 before the
deviation approximate cos θ and
−ω sin θ, in units of 10⁻¹².
Measure distance between (Y,Y′)
pairs by

    d² = (δY)² + (2/5)(δY′)².

This is the squared complex distance
on M/A. Use the distance from the
stored readings to the stored
references rounded strictly up to
the next 10⁻⁹, then add 72·10⁻⁹ to
get deviation9 in those units.
The extra covers

* 20·10⁻⁹ for interpolation and
  measurement-table discrepancies.
  Each coordinate differs at the
  timestamp by ≤10⁻⁸+10⁻¹².
* 50·10⁻⁹ for the timestamp error,
  since |M′|/A<5 by [600's energy
  estimate](../600-beats/README.md#noise-and-picking-a-peak).
* 2·10⁻⁹ for reference errors, which
  are below 2·10⁻¹² per coordinate
  by the checks below.

The maximum deviation was bounded
by .000231225 at n=485. For all
lags d=1,…,511 the checker verifies
by squaring rational endpoints that
dω lies farther than .000693 from
every integer. Thus half the minimum
distance between ideal unit markers
is greater than

    sin(π·.000693) > .00217,

using sin x≥x−x³/6 at x=3.141·.000693.
At the actual sampling time the
normalized error, including noise,
is at most

    .000231225 + 5·10⁻⁵ + 10⁻⁷/A = .001281225.

This is strictly inside the disk
where the ideal marker is closest.
Nearest Euclidean distance to points
on the unit circle is equivalent to
nearest angle. The disk proof works
even if the two coordinates are
perturbed adversarially within the
error budget. At the same timing
tolerance it also permits 1.88·10⁻⁷
absolute error since
.000231225+.00005+.00188<.00217.

## A gate based only on the present state

An analytical extension replaces a
clock telling us when to sample by
a test on the measured state. Accept
if measured |X′|≤2·10⁻⁷ and measured
X″≤−.045. Allow absolute errors
10⁻⁷ and .005 respectively. These
are scaled quantities. The velocity
requirement costs precision 10⁻¹¹
in the actual mean velocity.

The gate is open at every maximum
since X″<−.0533 there by the curvature
test. Conversely at any accepted time
we have |X′|≤3·10⁻⁷ and X″≤−.040.
By the energy estimate of 600,
‖u′‖≤√24. Since ‖DF‖<3 we have
|X‴|<15. Over the next or previous
10⁻⁵ time units the curvature thus
stays below −.0398. It forces X′ to
cross zero within this window, giving
a peak of the certified interval if
the window is entirely inside it.

Near time zero a sample in the first
10⁻⁵ units already lies near launch.
At the other end the gate cannot open.
For the last 10⁻⁵ units, including
3212, the delay s from the last
[certified peak](tests.csv) is in
[1.29,1.30]. The equation for X has
the form X″+X=b with

    |b| ≤ 1.5 (3A·6² + A²·6³) < .0163

by expanding F about its linear
part. Hence the last peak has
X>.0533−.0163=.037. The forced
oscillator formula yields

    X′ ≤ −.037 sin s + 1.30·.0163 < −.01,

using sin s>.9 on this interval,
for instance by the cubic lower bound.

This gate requires no stored running
count. It can admit many readings
near the same peak. It assumes access
to the velocity and acceleration or
the fields needed to calculate them.
It supplies neither a physical trigger
nor a guarantee against sensor loading.

## Independent checks

The [checker](check.py) regenerates
the path as polynomials a=D+x, b=D+w
of the physical fields times D. For
example its first force numerator
is a(2D²−3a²+b²). It computes the
residual independently by evaluating
each whole polynomial at 2⁶⁴⁰ and
extracting centered base-2⁶⁴⁰ digits.
No coefficient can carry into another
place, since the sum of absolute
residual coefficients per component
before division is bounded by

    64D²·32·31·5S + (D+5S)[2D²+6(D+5S)²] < 2⁶³⁹.

The checker evaluates the event
polynomials by direct powers. The
driver uses nested multiplication.
Both methods agree on every event
and block.

The driver generates nominal directions
by repeating one rounded rotation.
The checker bounds each target directly.
Use 48 alternating terms for each
arctangent in π=4[atan(1/2)+atan(1/3)]
and round to 10⁻²⁴. The first omitted
terms and rounding give total error
below 10⁻²⁴. Integer square root gives
ω to the same tolerance. Subtract an
integer number of turns from nω before
multiplying by 2π. At n≤511 the angle
error is below 10⁻¹⁹, and the argument
has magnitude below four. Evaluate
both degree-30 Taylor polynomials
with exact fractions. The coordinate
errors, including the factor ω in the
second one, are at most

    2·4³¹/31! + 10⁻¹⁸ < 10⁻¹².

The checker requires each stored
reference to differ from its rational
estimate by less than another 10⁻¹².
The displayed diagnostic of about
5·10⁻¹³ uses floating point only for
printing. No acceptance test uses
floating point. The estimates assume
ordinary correctness of integer and
rational operations and the programs.

This verifies one specified finite
trajectory. It does not remove the
packing bound, lookup costs or
preparation requirements of [600](../600-beats/).

    python run.py 605
    python -B experiments/605-counter/check.py --details
