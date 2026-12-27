# 624 · A finite array and one exposure

Can a single receiver distinguish
an exponentially large set of new
inputs from one noisy exposure with
finite spatial and temporal windows?
Use the length 96 ring of
[604](../604-resolution/) with a
complex carrier v and real receiver
C=1 at rest. Observe U=C². No
time derivatives or repeated trials.

## Predictions

Use even n≥1024, ℓ=96/n. The n
cells each hold one smooth pulse
of height 1/n at rest. The arrows
are independently signed, pointing
along alternating orthogonal axes.
Up to a common orthogonal change
this leaves n−2 bits. Bound the
launch energy and its sensitivity.

* Every sufficiently early movie
  should be exactly blind for the
  ideal geometry. Seek a lower time
  bound using finite propagation.
* Predict recovery of every sign
  list up to the two global axis
  flips from n−2 one-bit readings
  at nominal time 3ℓ/2. Each cone
  contains three pulses. Use the
  difference between squared vector
  sums 1 and 5 to decode products
  of signs two cells apart. Bound
  the effects of backreaction.
* Allow arbitrary normalized
  nonnegative averaging in each
  aperture. Relative to cell width
  allow spatial radius 1/8, time
  radius 1/32, pulse center errors
  1/16 and a vector error of 1/500
  in each signed unit vector.
  Include a family of different
  shapes. Expect tolerance of
  absolute intensity error
  (ℓ/n)²/50, threshold deficit
  (23/18)(ℓ/n)² from one.
* Challenge the guarantee at ten
  times the noise, with erasures,
  and on a subfamily with the
  bounded primitive of 604. Ask
  if the n⁻⁴ precision requirement
  survives allowing any fixed
  energy budget and time interval.

## Tests

Convolve the indicator on [1/4,3/4]
with any smooth probability density
supported in [−1/64,1/64] of height
at most 64. The pulse has integral
1/2 and squared integral norm
between 15/32 and 1/2.

For n=1024,1536,2048,4096,8192
take time radius r/64 for
r=0,1,2,3 and vector error h/1000
for h=0,1,2,10. In tests.csv write
80 integer rows

    n r h smaller12 larger12 adc

Here smaller and larger refer to
the squared sums in the ideal
geometry. Bound margins on each
side after subtracting the stated
noise, scaled in units (ℓ/n)² and
rounded down to 10⁻¹². Use wave
integral error .72 t⁴ (1+h/1000)²/n²
and squared vector sum error at
most 18h/1000+9(h/1000)². Record
the minimum ADC bits on [0,2) for
rounding alone to fit the noise.
Expect primary margins positive
for r=h=2. Retain missed forecasts.

Test the graph of sign products on
n=6,8,10,12,14,16. In controls.csv
write 42 rows

    n mask classes distance

Use bit masks 0,1,3,5,7,15 then
all even bits set. Erase outputs
at the mask positions. Count the
distinct remaining records and
the minimum Hamming distance
between records of different input
classes, including zero for ties.
Expect recovery after one erasure
in each parity but ambiguity for
two in the same parity. Use standard
Python rational bounds and exact
finite combinatorics with independent
checks. These algebraic tests depend
on a separate continuum proof.
