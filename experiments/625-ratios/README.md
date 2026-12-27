# 625 · Golden for which counting task?

**The golden angle has a real
advantage across unknown large
ranges. At exactly 512 labels,
two rational choices win.** They
space the linear phases perfectly.
Add one more label and both repeat.
Even another irrational choice, √3,
beats the golden angle at 512.

We choose these ratios through
the coupling. Nothing in this
test selects a golden angle by
itself. The question came from
patterns in plants and the two rhythms
of [600](../600-beats/).

## The linear problem

Read the second phase at each
maximum of the first oscillator.
In the linear limit the labels
0 through N−1 have phases nρ
in turns modulo one. The nearest
pair differs by

    g_N = min dist(dρ, integers),   1≤d<N.

For φ=(1+√5)/2 the phase increment
modulo one is φ−1. Reading in the
opposite direction gives 2−φ,
the golden angle in turns. All
gaps are unchanged by that reversal.
See also [the golden angle in
phyllotaxis](https://onlinelibrary.wiley.com/doi/10.1111/j.1365-3040.2004.01185.x).

The gaps around a circle sum to
one. Thus g_N≤1/N, and equality
holds precisely when ρ modulo
one has reduced denominator N.
Indeed equality gives N equally
spaced points including zero and
ρ. Conversely a numerator coprime
to N visits each grid point once.
This optimum depends on knowing
the horizon.

| id | Ratio | Gap at 128 | Gap at 512 | Closest lag at 512 | Gap at 1024 |
|---:|---|---:|---:|---:|---:|
| 0 | √(5/2) | .00427343 | .00069348 | 456 | .00069348 |
| 1 | φ | .00502500 | .00118624 | 377 | .00045310 |
| 2 | √2 | .00505063 | .00086655 | 408 | .00035894 |
| 3 | √3 | .00515478 | .00138122 | 209 | .00037010 |
| 4 | π/2 | .00442571 | .00003014 | 226 | .00003014 |
| 5 | 829/512 | .00195313 | .00195313 | 21 | 0 |
| 6 | 809/512 | .00390625 | .00195313 | 231 | 0 |
| 7 | 13/8 | 0 | 0 | 8 | 0 |

The closeness of 226·π/2 to 355
is the familiar 355/113 approximation
to π. It hurts identification here.
The golden ratio's closest returns
include consecutive Fibonacci pairs
such as 377 and 610.

## Unknown horizons

A precise way to score a fixed
irrational ratio is the lower limit
of N g_N as N grows. This measures
its worst recurring fraction of
the optimal spacing at that size.
Writing ‖x‖ for distance to the
nearest integer,

    liminf N g_N = liminf d ‖dρ‖.

Indeed N=d+1 gives the upper bound
along any sequence approaching the
second lower limit. Conversely each
minimizing lag d is smaller than N
and tends to infinity since g_N→0
and no fixed lag gives zero.

By [Hurwitz's theorem](https://www.math.uci.edu/~ndonalds/math180b/1contfrac.pdf#page=17)
there are infinitely many d with
d ‖dρ‖≤1/√5. The golden ratio attains
this upper bound on the lower limit.
For p nearest dφ,

    1 ≤ |p²−pd−d²|
      = |p−dφ| |p−d(1−φ)|
      ≤ ‖dφ‖ (√5 d+1/2).

Thus the lower limit equals 1/√5.
This is one particular objective.
It gives neither a unique design
nor a bound for a noisy nonlinear
experiment. For example even
√(5/2) has a larger gap than φ
at 1024.

## Charging for the actual motion

Use the real spatially uniform
triangle of 600 with both X,Y
starting at one at rest. A design
ratio fixes

    k=(ρ²−1)/(2ρ²+1),
    α=√(2−4k),   β=√(2+2k),   β/α=ρ.

Use the full nonlinear dynamics.
For the stated preparation the
energy per unit length is

    E=A²[9+(15−12k)A+(33/4−12k)A²].

The coefficients are positive over
this range. Choose the unique positive
A giving E=9·10⁻⁸ at the design k.
Values range from about .0000999930
to .0000999936. For h=−4,0,4 set
the actual coupling by the ratio
ρ+h·10⁻⁶, keeping A unchanged. The
energy change is below 2·10⁻¹⁷
since |dk/dρ|=6ρ/(2ρ²+1)²<.35 here
and |∂E/∂k|=12A³(1+A).

Use the same number of peaks and
the same phase test. At each peak
read A(Y−iY′/β) with **nominal** β.
This assumes access to both position
and velocity. An equal error in the
two components of this complex
marker corresponds to a velocity
error β times as large in the
physical difference coordinate.
The clock frequencies also change.
Holding the number of labels fixed
leaves unequal elapsed times.

| Ratio | Time to peak 511 | Nominal misses | Absolute radius |
|---|---:|---:|---:|
| √(5/2) | 3210.7 | 0 | 1.95 × 10⁻⁷ |
| φ | 3273.3 | 0 | 3.49 × 10⁻⁷ |
| √2 | 2931.0 | 0 | 2.54 × 10⁻⁷ |
| √3 | 3468.0 | 0 | 4.07 × 10⁻⁷ |
| π/2 | 3193.2 | 120 | 0 |
| 829/512 | 3275.1 | 0 | 5.90 × 10⁻⁷ |
| 809/512 | 3208.9 | 0 | 5.91 × 10⁻⁷ |
| 13/8 | 3285.1 | 512 | 0 |

These [numerical tests](controls.csv)
use h=0, no calibration and 512
nominal labels. For 13/8 every
nominal direction has multiple
labels. We count all such ties
as failures. This says nothing
about whether an instrument with
additional information could detect
the nonlinear departures.

## What if the instrument needs calibration?

For m=8 and 32 we spend the first
m peaks on the anchored angle fit
of [622](../622-calibration/). The
test then covers peaks m to 511
against all 512 labels. Include
independent angular errors at every
peak including calibration, using
the exact pairwise thresholds from
622 for the given numerical angles.
For m=0 the table stays fixed and
only the late-reading threshold
applies.

Convert an angular radius r to the
conservative absolute allowance

    R=A min |Y−iY′/β| sin(r).

Use the minimum across sampled
peaks. The distance from a point
to a ray at angular offset r is
its modulus times sin(r) for the
small angles here. For time error
t and additional marker error e
require e+5A t<R.

To check the speed factor note
that in these trials the coupling
matrix has eigenvalues between
.42 and 1.29. With E≤9.01 A²,
the argument of 600 gives

    ‖1−y²‖≤2√(E/.42)<9.27 A,
    max |yᵢ|<1.001,   |Y′|<1.74,
    |Y″|≤1.001·1.29·9.27/√6.

Thus |Y′−iY″/β|<5 since β>1.54.
This controls a time offset **about
the correct peak**. Finding the
peak and measuring a small physical
displacement are separate costs.

The table counts passing designs
out of 24 coupling and ratio pairs
for each calibration length.

| m | Clean | e=10⁻⁹ | e=10⁻⁹, t=10⁻⁵ | e=10⁻⁷ | e=10⁻⁷, t=10⁻⁵ |
|---:|---:|---:|---:|---:|---:|
| 0 | 6 | 6 | 6 | 6 | 6 |
| 8 | 18 | 15 | 1 | 0 | 0 |
| 32 | 19 | 19 | 18 | 0 | 0 |

The six uncalibrated successes all
had h=0. Learning the angle helped
on many detuned launches while
making early sensing errors more
costly. These counts use a
sufficient test. A missing guarantee
alone does not prove ambiguity.

At h=4 the two linearly optimal
designs diverged. With 32 calibration
peaks the 809/512 reader remained
correct. The 829/512 reader missed
18, despite its ideal nominal grid.
One clue is the label difference
491. At 829/512 its phase is
−1/512 turns modulo one. The
detuning adds 491·.000004 turns,
leaving only .000010875. Also,
√3 at h=4 lost 196 labels with
eight training peaks whereas the
golden design lost none. Increasing
the training length to 32 fixed the
√3 case. None of the tested 13/8
calibrations got all labels right.

The [predictions](PLAN.md) held.
The comparisons support different
choices for a known range, an
unknown range and uncertain
equipment. They give no universal
ranking for a nonlinear clock.

## Verification

Run `python3 ratios.py` and
`python3 check.py --details` with
standard Python and the 600 and 622
folders. The [linear table](tests.csv)
gives the first minimizing lag d,
nearest integer p and bounds on
the gap in units of 10⁻¹⁵ turns.
The [driver](ratios.py) bounds
irrational ratios to 10⁻²⁸ and
checks every lag through 65535.
The [checker](check.py) uses
10⁻³⁰ intervals and orders the
points on the circle. It checks
neighbor distances including the
closing gap and verifies rounding
cannot change their minimum. Both
use exact integer arithmetic,
with separate square-root methods
and alternating bounds from

    π/2=8 atan(1/5)−2 atan(1/239)
       =2[atan(1/2)+atan(1/3)].

For nonlinear rows the columns
after id,h,M are amplitude in
10⁻¹² units, energy in 10⁻¹⁵,
time in 10⁻⁶, misses, angular
radius in 10⁻¹² radians and
absolute radius in 10⁻¹⁵.
The driver bisects the energy
equation. The checker iterates
the expanded expression for A.
The two integration methods from
622 agreed on all error counts.
The largest angular discrepancy
was below 2.9 × 10⁻¹² rad and the
checker's largest relative energy
drift below 2.1 × 10⁻¹². These are
numerical cross-checks of the full
motion, separate from the exact
linear results.
