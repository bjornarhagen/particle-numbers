# 149 · How far apart should the measuring circles be?

**At n=8, eight meridians suffice for exact reconstruction. But their
spacing can change the sensitivity to error by a factor of more than
600 billion.** All readings here are complex amplitudes with a common
phase convention. We use the ideal angular model of [141](../141-atoms/)
at a radius where the radial functions do not vanish.

The quantity M compares the largest magnitude anywhere on the sphere
with the largest seen on the chosen great circles. Take the worst
ratio over all nonzero fields in the shell. It bounds the difference
between two model fields given the maximum difference in their readings.
It describes information in ideal data. Errors in a particular instrument
or reconstruction algorithm would need a separate analysis.

## A field that hides almost completely

Let d=n−1. Place the n meridians in planes y=(j/p)x for j=0,…,d. A
large p squeezes them near the same plane. Form the polynomial

    F = (1/d!) Σ_{j=0}^d binom(d,j) ∏_{h≠j} (p y − h x),

where h ranges from 0 through d. As a degree-d polynomial restricted
to the sphere, F belongs to the angular model. On plane j only the
j-th term survives. That term equals (−1)^(d−j) x^d. So the maximum
measured magnitude is one. At (0,1,0) **all terms add with the same
sign**, giving (2p)^d/d!.

For n=8 and p=100 the slopes run from 0 to .07. A difference of one
at the hidden point is compatible with a maximum difference below
4×10⁻¹³ on all eight circles. This is an exact construction. We can
also [bound the worst possible ratio](PLAN.md#upper-bound) by separating
the two opposite azimuths on each meridian into their even and odd
parts and interpolating each part at a fixed height. For fixed n,

    M / ((2p)^d/d!) → 1 as p → ∞.

## Spread the meridians evenly

Now place k planes at angles πj/k for j=0,…,k−1. Each height has 2k
equally spaced azimuths. The field there contains only frequencies
−d through d. For k≥n the differences of distinct frequencies have
magnitude strictly below 2k. Their complex exponentials average to
zero over the sample. The mean squared magnitude therefore agrees
exactly with the full angular mean at that height. Averaging uniformly
in height gives the mean square on the whole sphere.

This has an additional consequence for the maximum-error measure M.
We derived this comparison after the [plan](PLAN.md). By Cauchy–Schwarz
the magnitude at any one azimuth is at most √(2n−1) times the square
root of the sum of squared Fourier coefficients. That sum equals the
sampled mean square just computed. Hence

    M ≤ √(2n−1) for equally spaced meridians with k≥n.

At n=8 this is below four. Both estimates now refer to the same norm.
One fewer plane can fail completely. The field Im((x+i y)^d) vanishes
on every one of the k=d evenly spaced meridians.

## Can intensity tell clockwise from counterclockwise?

On a latitude where the mode is nonzero, normalize its amplitude to one.
All pure modes exp(i m θ) then give the same individual intensities.
For two neighboring values v and w in a known direction on an N-point
grid, coherent combinations reveal more.

| Measurement | What it reveals |
|---|---|
| R = \|v+w\|² | The cosine of the phase step. Opposite directions still tie. |
| Q = \|v+i w\|² | The sine of the phase step, from Q=2−2 sin(2πm/N). |
| Both | The signed step modulo a full turn. |

With N=2n samples, Q alone tells the direction of every nonzero m in
the band. It can miss the magnitude. For n=3 and N=6, m=1 and m=2
give the same sine. At N=4n all possible angles lie strictly between
−π/2 and π/2, so Q determines m. Both measurements together suffice
at N=2n. At N=2n−2 the two extremes m=±(n−1) give identical samples,
even if amplitudes are read directly.

The pair measurements require a known relative phase operation. They
cannot be computed by adding two separate intensity readings. At a
node both amplitudes vanish, so normalization and this phase test fail.
These statements concern pure modes. They do not establish recovery
of an arbitrary superposition from intensity measurements.

## Results and checks

* All [40 pairs of bounds](stability.csv) matched the exact interpolation
  tests. At n=8 and p=100 the lower and upper bounds are approximately
  2.54 and 2.72 trillion. Among all tested shells at p≥1,000 the largest
  ratio of bounds was below 1.007. The `coeffs` column gives d! times
  the coefficients of F in ascending powers of y.
* The [55 uniform designs](uniform.csv) lost exactly two ordered frequency
  distinctions at k=n−1 and none at k≥n. With fewer planes, the example
  Im((x+i y)^d) missed some failures. At n=4, k=2 it retained the
  correct mean square although other frequency pairs coincided.
* The [300 phase tests](phase.csv) include both signs of the equatorial
  node in the available shells. The columns `intensity`, `real`,
  `quarter` and `both` count candidate m values for each measurement.
  The last three columns flag agreement with −m, including m=0.
  At N=2n, Q alone left magnitude ambiguities in every tested shell
  above n=2. R and Q together removed them at all nonzero amplitudes.

Run `python run.py 149` to repeat the measurements. The independent
checker `python -B experiments/149-views/check.py --details` solves the
interpolation matrices over the rationals, groups frequencies by their
sampled phases and compares unsigned phase differences directly.
