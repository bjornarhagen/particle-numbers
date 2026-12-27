# 608 · Can three permanent couplings take a majority?

Apply the autonomous computation
question to the [596 triangle](../596-rhythm/).
Set every reciprocal edge k=3/22.
Prepare three spatially uniform real
fields 1+a sᵢ with sᵢ=±1 and zero
velocities. Read the sign of each
intensity minus one.

## Predictions and controls

* Expect all three readings to equal
  the majority at T=π√11/2 since the
  mean and transverse frequencies are
  4/√11 and 5/√11. Try to prove this
  at a=.001 even with timing error
  .05 and absolute intensity error
  .00008. Include smooth spatial
  position and velocity errors up to
  1.5·10⁻⁶ per field. Track where
  dissent survives in the velocities.
* With ideal initial data and no
  fourth field, predict that split
  votes give the reverse majority at
  2T, a new majority reading at 3T
  and recovery of original signs at 4T.
  Challenge irreversible correction
  and direct cascading. Check the
  constant-vote AND/OR interpretation
  and supplied energy.
* Attach a fourth field D at 1 at
  rest to **only site one** by the
  same reciprocal interaction with
  strength ℓ=.001 throughout. Predict
  that its intensity reports the
  original first vote at T, even when
  dissenting, then the majority at
  T*=6π/(5/√11+√2). At T* the leading
  transverse contribution should cancel.
  Seek rigorous signs with .01 time
  and 5·10⁻⁷ intensity error for
  a=.001, homogeneous preparation.
  Include D's effect on the first
  three waves.
* Predict at least one failure at
  larger amplitudes or stronger load.
  Preserve missed forecasts. Distinguish
  linear theory, finite-amplitude
  bounds and nonlinear simulations.

## Tables

Use sign order −1 then +1 in the
first three columns s1,s2,s3. Take
amplitude codes a1000 in 0,1,10,50,
100,250. Zero is the linear limit.
Load codes l1000 count thousandths.
Round normalized positions (y−1)/a,
normalized velocities and relative
energy drift to 10⁻¹⁰. The limit rows
use unit scaled input and quadratic
energy.

* tests.csv, 192 rows ordered by signs,
  a1000,j for no load and j=1,2,3,4
  at jT. Append x1,x2,x3,v1,v2,v3,drift.
* controls.csv, 288 rows ordered by
  signs,a1000,l1000,j with loads 1,
  10,100 and j=1,2 at T,T*. Append
  x1,x2,x3,D,velocity,drift where
  velocity refers to D.

Check both tables by a second integrator
and verify analytical constants with
rational inequalities. Aim at 10⁻⁶
agreement or report a loss of numerical
precision explicitly.
