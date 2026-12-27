# 605 · Are all 512 peak labels reliable?

Try to promote the nominal a6=100,
dk7=0 run of [600](../600-beats/)
from numerical evidence to an ODE
certificate. Use the same normalized
displacements, launch, k=.25 and
A=10⁻⁴ throughout. Keep the external
nominal nearest-angle reader.

## Predictions

* Before time 3212 there are exactly
  512 maxima of X counting the one
  at launch. Every [600 timestamp](../600-beats/tests.csv)
  in this run is within 10⁻⁸ of its
  true peak. Check the entire time
  span for missed or spurious maxima.
* A single sample of A(Y−iY′/ω) at
  any of these events can be decoded
  correctly with timing error ≤10⁻⁵
  about the correct event and total
  absolute complex error ≤10⁻⁷.
  Try a disk around each nominal
  linear marker before relying on
  directional sector bounds. Retain
  any failure of this stronger test.
* Account for exact launch, timing,
  calibration and the scope of the
  reader. This is a finite-horizon
  statement. Do not infer indefinite
  counting or nonlinear reset.

## Method and checks

Build a piecewise polynomial with
integer coefficients after scaling.
Use normalized steps of 1/4 through
3212 and degree 32. Require exact
position and velocity continuity.
Bound the residual of the full cubic
equations over every step by sums of
absolute coefficients. Cancel the
linear forces in the error energy and
pay only the nonlinear derivative in
the growth bound. Aim at state error
below 10⁻¹². Verify signs or strict
monotonicity of X′ throughout each
step, then isolate the maxima. Use
exact rational bounds on nominal
directions and minimum phase spacing.

* tests.csv in order n=0,…,511 has
  n,t9,Y9,V9,c12,v12,deviation9.
  Copy peak times and Y,Y′ from the
  selected 600 rows, in units 10⁻⁹.
  Give approximations to cos(2πnω)
  and −ω sin(2πnω) at 10⁻¹² scale.
  Bound the normalized complex marker
  deviation from the nominal linear
  value at the true peak, rounding up
  at 10⁻⁹ scale.
* controls.csv in order block=0,…,72
  with 176 time steps per block has
  block,defect,amplitude,sign,curved,
  maxima,minima. Defect is the largest
  sum of absolute residual coefficients
  across the three fields and any one
  step, rounded up to 10⁻³⁶ units.
  Amplitude is the ceiling of the
  largest sum of absolute normalized
  position coefficients for one field.
  Count steps certified by velocity
  sign or by curvature and the events.

Check via independent integer force
construction, polynomial evaluation
and trig comparisons. Retain any
changes of working precision and
differentiate analytical implications
from the checks of specific integers.
