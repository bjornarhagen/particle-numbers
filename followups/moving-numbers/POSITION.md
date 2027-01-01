# A receiver that reports a false third answer

Experimental · [Three coefficients](TRIPLES.md) · [Certified coupling](SIXTH.md) · [Unknown shift](position_error.py) · [Sixth-order check](position_check.py)

**Move a single sensor by one hundred-millionth of a pulse width without recalibration.** The last reading of (1,0,0) times (1,0,0) should be zero. At the sufficient coupling ε=1/8 the shifted reading lies between 3.47 and 3.75 in the continuum model. Even a noiseless measurement gives a wrong integer.

Only the first point changed. We increased s from 1/4, moving x to the left at the same time t=2. All five weights, the pulse shapes and the other four positions stayed fixed. These are spatial errors in units of a pulse width.

| Increase in s at the first point | Guaranteed interval for the third reading at ε=1/8 |
|---:|---:|
| None | −0.155 to 0.112 |
| 10⁻⁹ | 0.208 to 0.476 |
| 10⁻⁸ | 3.476 to 3.744 |

## Reason

The first signal has size proportional to ε². The receiver for the weaker readings has weights proportional to ε⁻⁴ chosen to cancel the first shape. When the position is wrong by h, the strong signal leaks through with a leading change proportional to h/ε² whenever the relevant slope and weight are nonzero.

The [exact polynomial check](position_check.py) evaluates every sixth-order term at the changed positions on the diagonal, with the nominal weights. The [tail certificate](MARGIN.md) bounds the remaining terms at every position, so the uncertainty is the eighth-order uniform bound times the row norm. It needs no estimate of the derivative of the remainder.

## An alternative control

At ε=1/512 the fourth-order formula and its simpler uniform remainder already exclude zero after rounding for an unknown shift of 10⁻¹². If the new location is known, rebuilding the five by five inverse at that position removes this leakage from the retained shapes. Even a known shift of 0.01 leaves the absolute error below 0.073 in this test at 1/512. This recalibration uses sensor coordinates alone. It does not grant robustness to changes between measurements.

The arithmetic theorem assumes exact preparation and observation. Counting velocity resolution alone understates what it takes to use the device.
