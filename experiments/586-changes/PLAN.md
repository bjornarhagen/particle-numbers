# 586 · Can a change of energy reveal a hidden sign?

A preliminary calculation suggested
21 consecutive contact starts from
15.078125 to 15.390625 where shifting
the receiver start by 1/8 makes its
energy fall for matching signs and
rise for opposite signs. Verify this
from [585's saved bounds](../585-reversal/controls.csv).
Keep its small launch rectangle and
fixed h=2⁻¹⁶ contact duration.

## Before the scan

* Interpret a start as the **earlier**
  reading. Predict the maximal run of
  the reported orientation is exactly
  ticks 965 through 985 inclusive at
  64 ticks per unit of model time.
  Check both adjacent starts, the
  opposite orientation and the entire
  available time range. Also describe
  midpoint and later-end indexing and
  the distinct ±1/8 centered test.
* Reconstruct both products' bounds
  for Z=E_C/(2h²) at all 233 times.
  Check the stored X and Z separations.
  Price independent absolute measurement
  errors, a common offset and an unknown
  common positive gain. Separate a
  finite difference of outcomes on
  separate trials from a derivative
  of the isolated receiver.
* Challenge separate preparation by
  bounding the effect of earlier contacts
  on a single carrier. Try to allow all
  233 contacts using fresh receivers
  on a fixed schedule. Predict widening
  each Z interval by 2·10⁻¹² per side
  suffices and preserves the run. State
  what this design still supplies
  externally.
* Explore forward differences of orders
  1 through 6 at strides 1 through 32
  ticks. Expect at least one second
  difference with strictly opposite
  signs and at least one failure to
  certify the sign test at short stride.
  Check for separable difference ranges
  even if their signs agree. Distinguish
  inconclusive enclosures from genuine
  failure and retain missed forecasts.

## Tables and verification

All real entries are integers in units
of 10⁻¹² on the Z scale. Use unscaled
forward differences including binomial
weights. Keep intervals closed. Touching
zero is inconclusive.

* tests.csv has 233 rows in tick order,
  tick,plus_low,plus_high,minus_low,
  minus_high,dp_low,dp_high,dm_low,
  dm_high,margin. Use separate trials
  and stride 8. The last five fields
  give first differences for the two
  signs and min(−dp_high,dm_low). Fill
  these five fields with zeros on the
  final eight rows lacking an endpoint.
* controls.csv has 384 rows sorted by
  mode,order,stride, with additional
  columns eligible,negpos,posneg,
  separated,first,last,worst,best_tick,
  best_sign,best_margin. Mode 0 is
  separate trials, mode 1 the widened
  intervals. Count eligible starts,
  opposite sign decisions in the two
  orientations (matching first), and
  strict disjointness. Give the longest
  consecutive negpos run and its worst
  margin, zeros if absent. Then give
  the start and matching orientation
  with the largest minimum signed
  margin. Break ties by earliest start
  then sign −1.

Regenerate the energy padding from
the formula of 582 using exact integer
or rational arithmetic. Independently
check via a second construction and
repeated interval subtraction. Replay
both tables by default. This does not
repeat the PDE solve. Any continuous
claim inherits the 585 assumptions.
