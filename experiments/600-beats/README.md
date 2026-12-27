# 600 · Can a second rhythm count cycles?

**A second phase can label hundreds
of cycles without an accumulated
count.** In the exact linear limit
every label is different. For the
nonlinear triangle we found a launch
with all 512 labels correct, even
allowing the indicated noise and
timing budget in the numerical test.
A coupling change of 10⁻⁶ spoiled
hundreds of readings. At fixed nonzero
noise the capacity must be finite.

This is an autonomous phase record.
We supply a decoder, a shared phase
origin and a choice of how many
cycles to distinguish. No integer
register appears inside the equations.

## A clock and a marker

Use the homogeneous triangle of
[596](../596-rhythm/), with equal
couplings k=.25 except in detuning
tests. The three real fields are

    1+A(X+Y),   1+A(X+Y),   1+A(X−2Y).

The first two stay equal by symmetry.
Prepare X=Y=1 at rest. At successive
maxima of X, beginning at launch,
read a complex marker assembled from
positions and velocities,

    M = A(Y−iY′/ω),    ω=√(5/2).

We observe the state passively.
Neither repeated peaks nor later
readings reset the marker. A physical
sensor that changes the dynamics
would need a disturbance budget.

### Linear limit

At the all-one equilibrium, uniform
and transverse displacements have
frequencies √[2(1−2k)] and √[2(1+k)].
At nominal k the normalized linear
coordinates are X=cos t, Y=cos(ωt).
At the nth clock peak,

    t=2πn,     M=A exp(2πi nω).

The phase ambiguity of each oscillator
alone is familiar in [multi-wavelength
interferometry](https://pmc.ncbi.nlm.nih.gov/articles/PMC11767278/).
Here we use the marker at events of
the other oscillator. An irrational
ratio precludes an exact repeat, and
also precludes an exact automatic
reset of both oscillators after any
positive number of cycles.

For n=0,…,N−1 the smallest circular
gap in turns is

    g_N = min |dω−p|,   1≤d<N, p integer.

It is at most 1/N by ordering the N
phases. For the nearest integer p
the nonzero integer |5d²−2p²| is at
least one. Thus

    |dω−p| ≥ 1/[2(dω+p)] > 1/[(4ω+1)d].

The spacing is of order 1/N. Two
phases d cycles apart are separated
in the marker plane by the chord
2A|sin(πdω)|. A worst-case sensing
error disk of radius A sin(πg_N)
can just make two labels coincide.
Any smaller error allows nearest-angle
decoding of the linear marker.

The [control table](controls.csv)
encloses g_N in units of 10⁻¹⁵. The
last column is a sufficient phase
precision when the only error is
rounding to the nearest uniform bin.
It is the least b with 2⁻ᵇ<g_N.

| N | Closest lag d | Nearest p | Gap in turns, approximately | Bits |
| ---: | ---: | ---: | ---: | ---: |
| 16 | 12 | 19 | .02633404 | 6 |
| 128 | 74 | 117 | .00427343 | 8 |
| 512 | 456 | 721 | .00069348 | 11 |
| 1024 | 456 | 721 | .00069348 | 11 |
| 65536 | 62011 | 98048 | .0000076493 | 17 |

For example 721²−(5/2)456²=1.
The unusually close return after
456 cycles follows from this identity.
The [driver](beats.py) uses the
continued fraction [1; repeating
1,1,2], obtained by taking integer
parts and reciprocals. Its convergents
give successive best approximations
in the [second-kind sense](https://pi.math.cornell.edu/~gautam/ContinuedFractions.pdf#page=20).
The [checker](check.py) scans every
lag directly with integer square roots
at 10⁻²⁴ scale. All 15 records agree.

## Nonlinear test

In [tests.csv](tests.csv) use
A=a6·10⁻⁶ and k=.25+dk7·10⁻⁷.
All noninteger columns are scaled
by 10⁹. The last column gives the
smaller signed distance of M/A from
the two oriented lines bounding the
correct nominal angular sector. A
positive margin means the marker is
inside. Multiplying it by A gives
the sensing radius up to the nearer
decision boundary.

Keep the same nominal 512-angle
lookup for every trial. The table
below gives errors with perfect
sampling and a separate robustness
test including errors. The final
column uses a different reader,
calibrated to the **actual 512 complex
markers** for that trajectory. It
gives half the minimum pair distance,
the error radius where two sensing
disks first touch, rounded for display.

| a6 | dk7 | Wrong nominal labels | Nominal noise test passes | Calibrated half-distance |
| ---: | ---: | ---: | :---: | ---: |
| 1 | 0 | 0 | no | 2.18·10⁻⁹ |
| 10 | 0 | 0 | no | 2.18·10⁻⁸ |
| 100 | −10 | 247 | no | 2.47·10⁻⁷ |
| 100 | −1 | 0 | yes | 2.70·10⁻⁷ |
| 100 | 0 | 0 | yes | 2.16·10⁻⁷ |
| 100 | 1 | 0 | no | 1.62·10⁻⁷ |
| 100 | 10 | 197 | no | 3.27·10⁻⁷ |
| 300 | 0 | 0 | yes | 6.07·10⁻⁷ |
| 1000 | 0 | 48 | no | 4.81·10⁻⁷ |
| 3000 | 0 | 434 | no | 4.24·10⁻⁶ |
| 10000 | 0 | 505 | no | 2.84·10⁻⁵ |
| 30000 | 0 | 511 | no | 5.96·10⁻⁵ |

Small launches follow the nominal
angles closely but give weak signals.
At A=.03 the nominal decoder fails
at every peak after launch. The
trajectory's markers are still well
separated in this test. Calibration
could retain information lost by a
linear phase assumption. This uses
the entire labeled trajectory, both
marker coordinates and the correct
coupling. We did not verify transfer
of that calibration to perturbed
preparations.

The sensitivity to detuning has a
linear precursor. The frequency
ratio √[(1+k)/(1−2k)] has derivative
2.4ω at nominal k. A change of 10⁻⁶
shifts the underlying phase by about
.00194 turns after 511 cycles, larger
than the minimum gap. This estimate
does not predict the exact error
count in the nonlinear test.

### Noise and picking a peak

Use an error of at most 10⁻⁷ in
absolute marker distance and a time
offset at most 10⁻⁵ around each
correctly selected maximum. To bound
the latter cost let E be the total
energy **per unit length**, let y
collect the three fields and write
U_i=1−y_i². Then

    E = |y′|²/2 + Uᵀ G U/4

with G having diagonal 1 and all
off-diagonal entries −k. Its
eigenvalues lie in [.499,1.251].
Initially |U|²/A²≤2·4.12²+4.
Hence E<12A² and for all times

    |U|≤10A,  max |y_i|≤1.15,  |Y′|≤2.

For the last bound use
|y′|²/A²=3X′²+6Y′². Likewise
|Y″|≤1.15·1.251·10/√6 by projecting
the force diag(y) G U. Thus |M′|<5A.
The noise test requires

    A · minimum signed margin > 10⁻⁷ + 5A·10⁻⁵.

This is a sufficient bound given the
peak states. It does not cover missed
peaks or noisy peak detection without
the timing assumption. At a6=1,10
even the calibrated half-distance is
below the sensor allowance. Here the
numerical markers admit an actual
ambiguity even with perfect timing.

### A general limit

At bounded energy the possible marker
values lie in a finite disk, since
both amplitudes and velocities are
bounded by E and the lower eigenvalue
of G. In a disk of radius R at most
(1+R/η)² states can be distinguished
robustly under arbitrary marker errors
of radius η>0. Their radius-η disks
must be disjoint and fit in a disk
of radius R+η. Even reading all six
homogeneous coordinates leaves a
finite packing at any fixed Euclidean
noise radius by the same volume
argument in six dimensions. Unlimited
robust counting from this instantaneous
state is impossible under that noise
model. This does not bound a growing
external memory or readings with
unlimited precision.

## Numerical checks and decoding costs

The driver evolves scaled displacements
x=X+Y, z=X−2Y. For a scaled field u
its deficit divided by A is −2u−Au².
Use the [596 force](../596-rhythm/)
with these deficits to generate time
Taylor coefficients through order
18 by polynomial multiplication and
double integration. Advance in steps
of 1/4. Bisect each downward velocity
crossing of X in the step polynomial.

The checker uses X,Y directly. With

    u=(1−2k)[−2X−A(X²+2Y²)],
    v=(1+k)[−2Y−A(2XY−Y²)],

the equations become

    X″=(1+AX)u+2AYv,    Y″=AYu+[1+A(X−Y)]v.

Use steps of 1/8. Extrapolate symmetric
drift-kick-drift steps with one
through six subdivisions to cancel
the first five powers of the squared
substep size. Bisect events by fresh
partial steps. Consecutive observed
peaks were between 5 and 8 units apart
with X″ below −.4. Relative energy
drift at peaks stayed below 1.72·10⁻¹².
The largest discrepancy in continuous
table values was below 5.16·10⁻¹⁰.
Both readers agreed on all labels
with no near-ties in the checker's
comparison. These are numerical
cross-checks, without a proof of
global trajectory accuracy or of
locating every peak.

The driver sorts a table of N angles
and labels, costing O(N log N) work
and O(N) entries. Binary search then
uses O(log N) comparisons per read.
The checker instead compares with
every reference direction and tests
all pairs for trajectory-specific
calibration. Reading the marker
requires a phase convention, velocity
as well as position and precision to
subtract nearly equal fields. The
cycle numbers used in verification
are ground truth from following the
trajectory, unavailable to the
instantaneous reader.

All [predictions](PLAN.md) passed.

    python run.py 600
    python -B experiments/600-beats/check.py --details
