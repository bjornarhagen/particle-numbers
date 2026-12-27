# 622 · Can eight peaks repair a detuned counter?

## Prior observation

A preliminary analysis tried
several calibration lengths on
[600's stored trajectories](../600-beats/).
At a6=100, dk7=−10,−1,0,1,10,
calibrating on peaks 0 through 7
reportedly removed all 247 and
197 outer-case misses. Rotating
just readings 1 through 7 by +.0001
radian gave 242,86,68,57,168 misses
over the five sets of 504 later
readings. Reproduce on that file
separately. This is exploratory.

## Fresh full dynamics

Use 600's triangle, A=a6·10⁻⁶,
k=.25+dk7·10⁻⁷. Set X=1,X′=0,
Y=cos θ,Y′=−ω₀ sin θ, ω₀=√(5/2).
Record peaks 0 to 511 of X.
Read φ=arg(Y−iY′/ω₀) in radians.

Use the following 16 runs in order.

* 0–4 repeat the above five settings,
  θ=0.
* 5–8 take a6=100, θ=0, with
  dk7=−37,−6,4,23.
* 9–11 use a6=300,1000,3000,
  dk7=0 and θ=0.
* 12–13 use a6=100, dk7=4 and
  θ=−.8,+.8 respectively.
* 14–15 start at a6=100, dk7=0,
  θ=0 then change dk7 to −10,+10
  at physical time 1280. Preserve
  position and velocity and charge
  the resulting energy change to
  an external intervention.

At calibration index i take

    rᵢ=wrap(φᵢ−2πiω₀) in [−π,π).

Fit rᵢ≈b+ci by ordinary least
squares. Use b=0 except in runs
12–13 where both coefficients are
free. Calibrate M=8 and M=32 on
0 through M−1. Subsequent readings
receive only the fitted parameters
and a single observed angle. Return
the nearest angle b+n(2πω₀+c)
modulo 2π among all 512 labels.
Compare nominal b=c=0. Recheck
with later peak order reversed.

## Outputs and predictions

tests.csv in run then M order,
32 rows, integer columns

    run M nominal misses intercept slope margin radius

Count errors on M through 511.
Scale b,c and the two radii in
radians by 10¹². Margin is the
largest uniform error of later angles
alone before an ambiguous reading
becomes possible. Radius also allows
independent errors of that size in
each calibration angle. Use zero
if already wrong. Seek the exact
criterion for this reader up to
wrapping in the fit. Compare it to
direct perturbations.

controls.csv in the same order,
32 rows with miss counts

    run M rotated timed late dropped missed forced

* rotated adds .0001 rad to all
  calibration readings except 0.
* timed delays those same readings
  by .00001 in physical time, using
  the equations of motion.
* late delays only later readings
  by the same amount.
* dropped omits later n divisible
  by 7. On the rest the predictions
  should be unchanged individually.
* missed silently skips peak 3 during
  calibration. Fit indices 0 through
  M−1 to actual peaks 0,1,2,4,…,M.
  Score M+1 through 511.
* forced always uses b=0.

Expect replication of the exploratory
counts. For the new fixed couplings
predict fewer total errors after
either calibration than nominal.
Predict at least one failure at
a6=3000, after the step in k and
after a missed calibration peak.
Expect fitting b to help at unknown
origin. Predict at least one timed
calibration failure with M=8 among
the first five runs, fewer with
M=32, and none from late timing
alone on the cleanly decoded subset.
Try to break these predictions.

Reuse the two independent integration
kernels from 600, with fresh event
searches and independent decoding.
Seek agreement in miss counts and
within 10⁻⁷ rad in continuous
quantities, drift below 10⁻⁷ on
constant-coupling segments. Keep
ambiguous and failed cases. Only
the decoder geometry for fixed
inputs is a mathematical claim.
