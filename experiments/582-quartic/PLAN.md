# 582 · A lasting energy record at the common collision

In [575](../575-enclosure/) two sign
products can have identical E,P,Q at
exactly the same release q. There is
still a local distinction. Does a
second interaction transfer it into
the **total energy** of a fresh field?

Use the entire 575 rectangle with the
same launch, notation, continuous model
and arithmetic assumptions. At q isolate
the detector v. Let it fly freely for
0≤τ≤h. Couple it over the entire ring
to a new C=1 at rest for duration h,
using 575's equations. Then separate
the fields. Target the free energy

    E_C = ∫ [ (|C_t|²+|C_s|²)/2
              + (1−|C|²)²/4 ] ds.

After separation it stays constant.
Account for interaction work at the
switches. A result here would concern
a calibrated switched experiment.

## Predictions and bounds

* Expect E_C/(2h²) to approach the
  release integral X=∫|v(s,q)|⁴ ds as
  h decreases. Derive a uniform finite
  bound using both traveling derivatives
  C_t±C_s and the detector energy bound.
* Predict disjoint X ranges for opposite
  products even with q and α allowed
  to vary independently inside the
  rectangle. The orientation is open.
  Predict disjoint normalized C energy
  ranges at h=2⁻¹⁶. Test h=2⁻ᵖ for
  p=10,…,24. Report inconclusive bounds,
  raw energy gaps and precision costs.
* Enclose X using 575's six trajectories
  per sign and two final time polynomials.
  Evaluate a 65×65 grid in amplitude
  parameter x and local step time θ.
  Bound the interpolation error using
  second derivatives of the approximate
  quartic. Bound high-frequency tails,
  roundoff and the true field error.
  Seek a 7·10⁻⁹ allowance before the
  chord errors. Retain missed forecasts.

## Tables and checks

* tests.csv has 260 rows in sign order
  +1,−1, slab 0,1, x_tick from −32 to
  32. Use rho,slab,x_tick,minimum,maximum,
  padding. Give x=x_tick/32. Store the
  minimum and maximum of the approximate
  integral over the 65 θ nodes rounded
  to 10⁻¹². Round the combined allowance
  including chord errors upward.
* controls.csv has 16 rows. Use power,
  plus_low,plus_high,minus_low,minus_high,
  gap,raw. Power 0 gives the release
  X bounds. Powers 10,…,24 give the
  normalized E_C bounds, h=2⁻ᵖ with
  p=power. Use outward rounding to
  10⁻¹². The gap is the larger of the
  two signed lower-minus-other-upper
  distances. Give the corresponding
  unnormalized signed energy bound
  rounded down to 10⁻³⁰ in raw, zero
  at power 0.

Replay the shared residual certificate.
Check the grid by a second evaluation
order and recompute the energy bounds
independently. Use the 566 spatial
finite difference scheme at selected
releases to test X and the finite contact
response, including a blocked control
and later free propagation. Expect X
agreement within 10⁻⁸ and normalized
receiver energies inside their enclosures.
The numerical comparisons are auxiliary.
