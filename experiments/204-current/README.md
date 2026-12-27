# 204 · A winding certificate from three imperfect images

**Three density profiles can certify the initial winding near
either [201 example](../201-movies/), even if each profile has
errors.** The calculation recovers a current and bounds a turn
directly. It never needs the full list of complex amplitudes.

This result requires a pure wave on the ideal free ring of 201.
Only the four modes −3,−1,1,3 may be present. Any subset is
allowed. The density has mean one. The example at which we apply
the test must also be specified. There is no uniform positive
tolerance over all possible four-mode waves.

## Why current can give the wrong integer

Walk around the ring following the phase of the wave. The local
phase slope counts how fast the phase turns as you walk. Its
average gives the winding. To obtain the mean current instead,
weight the same phase slope by the local density. A region of high
density then matters more. Write J for the density times the
phase slope. Its average gives the mean angular momentum per
particle in units of ℏ. In the scaled continuity equation the
probability flux is twice the local J.

| Amplitudes on −3,−1,1,3, each divided by √50 | Mean current | Winding |
| --- | ---: | ---: |
| A · 6,3,2,1 | −2.2 | −3 |
| B · 2,1,6,3 | +1 | +1 |

Rounding the current for A gives the wrong winding. These two
preparations agree in density at every multiple of π/8 in the
dimensionless time of 201. Instead measure at **0, π/16 and
3π/16**. The wave can be prepared repeatedly. We suppose
the density profiles are estimated with the stated errors.
This study uses exact mathematical bounds, without experimental
images.

## How the three profiles help

1. Look at angular frequencies 2,4,6 of the density. These are
   all the nonconstant positive frequencies that can occur.
   Their variation in time can contain only a constant and
   frequencies ±8, since 9 and 1 are the only squared modes.
   The three profiles therefore determine the first two time
   derivatives exactly when read without error.
2. The first derivative shows where density is moving. It gives
   the current J apart from its average. The second derivative
   gives the squared magnitude K of the spatial derivative of
   the wave, again apart from its average.
3. These two unknown means are linked. In the initial image with
   density I and angular derivative I′,

       I K = J² + I′²/4.

   This is the squared length of the complex product of the
   conjugated wave and its derivative. At angular frequencies
   6 and 2 it gives two equations for the means. Near both
   reference states these equations have a unique solution.
4. Finally the winding is the angular average of J/I. Both
   reference densities stay at or above .32 at time zero. Thus
   the errors in this ratio can be bounded near the references.

The [proof](PLAN.md) turns this exact recipe into a tolerance
test. Each positive-frequency coefficient in each image may differ
from the chosen reference by up to **1/400** in complex magnitude.
The resulting wave must have the same initial winding. The
respective winding error bounds are below .737 and .644. Since
both windings are integers, the error must be zero.

## Testing a camera model

Use 13 equal angular bins, averaging intensity inside each. The
[specified measurements](PLAN.md#acquisition-controls) allow
all of these errors together.

* Each bin average may be wrong by 1/4,096 on the scale with
  mean one.
* The entire array in each image may rotate by up to 1/32,768
  radians.
* Uniform exposure lasts up to 1/100 of a scaled time unit.
  The center can move by 1/65,536 plus 1/32,768 of the nominal
  time.

Form the discrete Fourier coefficients of the bin means and
correct for bin width as in the plan. Let E be the maximum
coefficient error allowed by these camera bounds, about .001204.
If a corrected image sequence is within E of A, every compatible
underlying state lies within 2E of A's ideal coefficients and
must wind −3 times. The same test at B gives +1. Here 2E<1/400.

All allowed waves satisfy ψ(θ+π)=−ψ(θ), so their nonvanishing
windings must also be **odd**. This allows an error bound below
two even when an error below one cannot be guaranteed.

| Largest tolerance in millionths passing the indicated bound | A | B |
| --- | ---: | ---: |
| Below one, using the density minimum alone | 1,943 | 2,209 |
| Below one, using the mean inverse density | 3,317 | 3,755 |
| Below two, using the mean inverse density | 6,124 | 6,874 |

These are [limits of sufficient estimates](margins.csv), each
checked on a grid of steps of one millionth. They do not locate
the true onset of ambiguity. Doubling all camera errors together
still passes for both references with the oddness check. Multiplying
the bin error alone by eight, or the exposure alone by eight, defeats
that guarantee.

## Where the method fails

The two-mode ambiguity of 201 persists. Also, the wave with
amplitudes (1,4,1,0) before normalization has phase slope −1
everywhere initially. Its current is proportional to its
density. Those two equations no longer determine the means by
this procedure. With (5,3,1,15), frequency 2 fails but substituting
frequency 4 works. These checks distinguish a failure of the
chosen equations from a failure of the measurement itself.

The [control table](controls.csv) records nine states in test
order, their mean J and K, the usable second frequency (0 when
absent) and the real and imaginary parts of current frequencies
2 and 4. Camera rows give the five contributions to E, then 2E.
The four digits encode passage below one and two for A, then B,
using the mean inverse density. One denotes a pass.

[current.py](current.py) multiplies the Fourier series and
computes rational error bounds. [check.py](check.py) recomputes
the mode pairs in integer coordinates, verifies the derivative
identities at every frequency and checks the cutoffs using
expanded polynomials. Run `python run.py 204` to regenerate and
`python -B experiments/204-current/check.py --details` to verify.

All bounds here assume a known angular band and free evolution.
A different dynamical law, extra frequencies, incoherent mixtures
or unbounded errors can defeat this inference.
