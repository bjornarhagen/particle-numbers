# 589 · Are the ties at different times?

Look for a change that can
expose an otherwise hidden sign. Study
586 compared pairs of contact starts.
Now vary the start T continuously in
the [585 rectangle](../585-reversal/README.md).
Each T uses a fresh, real receiver at
rest, C=1, with the same incoming free
trajectory and a fixed duration h.
Write X=∫|v(T)|⁴, Z=E_C/(2h²) and
Y=W/(2h²) for normalized receiver
energy and switching work. Deltas
compare matching minus opposite signs.

## Predictions and ways to break them

* Enclose the actual derivative X′ on
  every 1/64 slab from T=15 to 15.625
  for both signs throughout the small
  rectangle. Expect X′ positive for
  opposite signs and negative for
  matching signs throughout the tie
  bracket [974/64,977/64]. Predict
  ΔX′ below −.00002 throughout that
  bracket. Check where these signs can
  be proved across the wider span,
  including all the starts and later
  ends in 586's reported run. Do not
  assume monotonicity from a secant.
* Try to transfer the derivative signs
  to both contact outputs by proving
  |Z′−X′| and |Y′−X′| at most .22h
  for every 0<h≤2⁻¹⁶. Primes refer to
  the start time, keeping h fixed.
  Include disturbance of v by C.
* Predict |Z−X−hX′/2|≤.10h² and
  |Y−Z−hX′/6|≤.025h². Use the signed
  differences and 585 endpoint checks
  to test for unique local ties in
  strictly increasing order Y, Z, X.
  Distinguish the hierarchy for positive
  h from their common h→0 limit.
  Retain any failed predictions and
  inconclusive bounds.

## Method and tables

Rebuild 585 trajectories through the
required slabs. Differentiate the
quartic polynomial in time on the
spatial grid. Enclose both pieces of
each absolute-time slab using each
cell's release offset. Pay for spectral
tails, arithmetic, discretization,
continuum stability and launch range.
Use the 585 assumptions throughout.

Both tables use ticks 960 through 999.
Each row includes the entire closed
interval from tick/64 to (tick+1)/64.
Bounds are integers in units of 10⁻¹²
per unit model time.

* tests.csv has tick,plus_low,plus_high,
  minus_low,minus_high for X′.
* controls.csv has the same first five
  fields for intervals covering both
  Z′ and Y′ at every allowed h, then
  delta_low,delta_high for their sign
  differences, XE and EY for lower
  bounds on (ΔX−ΔZ)/h and (ΔZ−ΔY)/h.

The checker will reuse the 585 wave
construction, check the derivative
polynomial independently through a
different product rule, compare both
tables and challenge the bounds with
an independent spatial finite difference
trajectory. Use the recorded 585 values
to check endpoints. Keep the independent
numerical challenge separate from any
proved bound.
