# 629 · Can the input calibrate its own comparison?

Use one run of [624](../624-aperture/)
with unknown pulse heights qⱼ/n,
1/2≤qⱼ≤1 independently. Keep
the pulse, center and shape family,
but take wⱼ=qⱼuⱼ for unit vectors
within ζ of the signed alternating
axes. Try to recover every encoded
word modulo the two axis flips.

## Predictions

* A single synchronized array near
  t=3ℓ/2 can be exactly ambiguous
  for unknown heights. Test one
  translated aperture per cell at
  identical local coordinates, same
  averaging weights and noiseless
  analog readings. Compare the
  uniform sign list to ++−− repeated
  for n a multiple of four. Seek a
  tie by tuning a single common
  height in just one word.
* Try to restore the guarantee with
  another exposure at t=5ℓ/8 in the
  same run. Use windows of spatial
  radius ℓ/32 and time radius ρℓ.
  Near launch take one reference
  reading within 0≤t≤ℓ/128 to
  remove unknown sensor offsets.
  Subtract a weighted sum of three
  early deficits from the later one.
  Use K=436/219 as weight per cell.
  Challenge this choice analytically.
* For every even n≥2048 aim to
  handle ρ=1/512, ζ=.001 and
  independent additive errors
  ≤.0005(ℓ/n)² per raw reading.
  Allow stable sensor gains g(1+eⱼ)
  with unknown common g≥1 and
  |eⱼ|≤γ=.0005. Include preparation,
  calibration, precision and storage
  costs. Distinguish the fixed rule
  applied to new observations from
  autonomous learning.

## Tests

In tests.csv use n=1024,1536,2048,
3072,4096,8192 then r=0,1,2,4 for
ρ=r/1024, p=0,1,4 for γ=p/2000
and z=0,1,5 for ζ=z/1000.
Record 216 rows

    n r p z margin12

Normalize deficits by (ℓ/n)² and
by common gain. From the ideal
product term 1/32 subtract bounds
for shape, timing, vector error,
wave remainder, near-launch bias,
gain mismatch and additive noise.
Use 624's .72 wave coefficient
and three unit-height pulses for
absolute costs. Round the sufficient
margin down to 10⁻¹².

In controls.csv use the same n,r
and 24 rows

    n r higher12 lower12

for the lower bounds on normalized
separation between the two synchronized
single-exposure readings at matched
height one and after halving the
uniform word height. Use common shape
and common translated windows.
Orient both margins to be positive
for an ordering reversal and round
down to 10⁻¹². Seek all reversals.
Use exact rational bounds, independent
checks and separate proofs. Report
inconclusive rows and failed predictions.
