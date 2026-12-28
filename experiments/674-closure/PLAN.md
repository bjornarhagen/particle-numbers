# 674 · When is winding enough?

## Before running

[58](../58-multiplication/) distinguishes multiplication,
composition and a sum. [93](../93-shadows/) varies the view.
[156](../156-persist/) already gives distinct lasting outcomes
from one initial winding in a damped model. [201](../201-movies/)
and [208](../208-leak/) use intensity images to infer winding.
Here **winding itself** is both the input label and the output
measurement. Fix the same view, partner and clock for both inputs.

Use finite Fourier sums on a continuous circle and 201's free
motion U(t). Mode j gets the factor exp(−ij²t). Let P be signed
winding about zero, undefined at a zero. Mix by pointwise
multiplication with a partner B and wait t. No projection or
choice of pulse depends on the output. Only compare defined
inputs and outputs. Zeros between observations are allowed.

Predict from the phase law, before new numerical tests,

* The result is always P(A)+P(B) at integer multiples of π.
  No other fixed wait admits any rule of the two numbers
  on the full domain, even for a common single-mode partner.
* For a product with at most two modes the sum holds at
  **every** wait. Three modes suffice for failure. Multiplication
  at launch is a chosen operation. It is also possible to use
  free motion alone.
* Write z=exp(ix). Take the family

      A = zⁿ [c + exp(−is)(1.5z + .5/z)],   B = zᵐ
      c² = 8/5.

  Expect P after mixing and waiting to be n+m plus one when
  cos(2s+2t)>0, and n+m otherwise, excluding equality.
  At s=±π/8 both start at n+1. At t=π/4 the positive phase
  should give n+m, the negative phase n+m+1. Their mode
  powers, mean density, kinetic energy and integrated current
  should agree even without a change of normalization.
  Challenge the split with independently perturbed c, time,
  a common angular shift and a common phase.

## Frozen comparisons

In tests.csv use integer columns

    n m phase radius jitter tick initial partner result

Loop in this order over n=−2,0,3, m=−1,0,2, phase=−1,1,
radius=−1,0,1, jitter=−1,0,1 and tick=0…4. Set s=phase·π/8,
c=√(8/5)+radius/40, t=tick·π/4+jitter/32. Allow a small
negative wait as inverse free propagation. Evaluate A at x+.37
with overall phase .23. Use partner angle mx−.61. Require the
same integers as for zero offsets of radius and time, and
minimum sampled modulus above .1 for these 810 cases.
Check the initial powers and the equal magnitudes of the two
inputs after spatial reflection.

In controls.csv use integer columns

    kind index n m wait initial partner result

Use n=−1,2 and m=0,1 for every listed setting, offsets as above.
Use wait as an integer multiple of π/24. In order

* kind 0, index=0,1, wait=0…24. Use zⁿ or zⁿ(1+.8z³)
  respectively against the same plane partner. Predict addition.
* kind 1, index=−1,1 and wait=1…23. Let t=wait·π/24 and use
  the three modes with s=−t/2+index·π/4. The two inputs in
  this construction **start on opposite sides**. For a test
  of the same initial number compare each with a plane of its
  own initial winding. Expect both three-mode readings to flip
  their bonus bit while the corresponding plane stays fixed.
* kind 2, index=0,1 with wait=0,24. Use a many-mode product.
  A=zⁿ(1+.6z⁴+.2z⁻³) and B=zᵐ(1+.4z²) for index 0.
  Conjugate A for index 1. Expect addition.

Independently compute winding by angle increments and ray
crossings at different resolutions and offsets. No rounding
tolerance on integers. Use a derivative times mesh bound to
exclude missed zeros at the readouts. Check that a deliberately
wrong propagation using j in place of j² fails to split the
main pair. Also detect an exact zero by construction at
s+t=π/4 and c²=8/5. A proof is required for the continuum,
minimal mode count, admissible times and finite error margins.
Record failures before any revision.
