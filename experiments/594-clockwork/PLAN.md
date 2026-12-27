# 594 · Can the clock pay for two contacts?

Test autonomous comparison with a
massive clock and position windows.
Build a time-independent Hamiltonian
extension of [586](../586-changes/)
and [589](../589-slope/). Use a single
carrier, two blank receivers, a unit
mass clock and a canonical pointer.
Supply these at T₀=920/64 after the
common release. No intervention later.
Keep the original launch rectangle.

The clock runs through two identical
smooth pulses of coordinate length
2h and area h, h=2⁻¹⁶. Nominal first
start T can be any real value from
965/64 through 985/64. Place the second
pulse 1/8 later in the clock coordinate.
Beyond both pulses a third window
couples the difference of the receiver
energies to a bounded function of
pointer momentum. This explicitly
installs a global comparator. Account
for changing speed, energy exchange
and backreaction on the carrier.

## Predictions and stress tests

* Expect a bounded-below Hamiltonian
  with no explicit time dependence,
  conserved energy and ring momentum.
  Expect a negative pointer shift for
  matching signs and positive for
  opposite signs, even with initial
  clock position error ≤1/64 and speed
  error ≤1/32 about rate one. Try to
  leave a model-unit pointer margin
  with momentum uncertainty 10⁻¹⁸,
  position uncertainty one and no
  reset. Price the amplification.
* Use the [589 continuous X′ bounds](../589-slope/tests.csv)
  and [585 X bounds](../585-reversal/controls.csv).
  Enclose all actual start pairs
  including rate change. Bound the
  smooth response using the wave
  integral and opposite translations.
  Do not assume the square-pulse
  answer applies unchanged.
* For phase errors 0, 1/64 and speed
  errors 0, 1/64, 1/32, 1/16 test
  independent relative pulse width
  errors 0, .0001, .001, .01. Predict
  at least one inconclusive wide-error
  bound. Separately predict a second
  pulse shortened by 10% will make
  **both** products give a negative
  shift, including the primary clock
  errors. Distinguish false readings
  from unresolved estimates. Retain
  failures.

## Tables and verification

Use exact rational arithmetic on
saved limits. No PDE rerun. Evaluate
extrema of integrated slope bounds
over the timing region and check by a
second geometric construction. Verify
energy, motion, contact and pointer
inequalities.

* tests.csv has 20 rows in nominal tick
  order, each covering [k/64,(k+1)/64]
  with primary clock errors and equal
  widths. Columns tick,plus_low,plus_high,
  minus_low,minus_high bound the two
  actual changes (E₂−E₁)/(2h²). Then
  shift gives a lower bound on absolute
  pointer movement in millionths,
  zero for inconclusive orientation.
* controls.csv has phase64,speed64,
  error_ppm,late_ppm followed by the
  five result columns above. Aggregate
  over all T. The first two entries
  count error units of 1/64, then
  independent width errors in parts
  per million and nominal late pulse
  width in the same units relative
  to the early pulse. Sort by the
  first four columns, including one
  extra case for the 10% falsifier.

All energy entries use units of 10⁻¹²
on the normalized scale.
