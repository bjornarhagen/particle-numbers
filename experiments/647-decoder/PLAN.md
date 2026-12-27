# 647 · Break the decoder by changing the noise

Follow up the odd/even rule found
after [644](../644-examples/). Test
new inputs and a different noise law
with the same mean and variance.
Compare information in complete inputs
to that left after averaging.

## Exact finite task

Take all labels s=−1,0,1 equally.
The test Y is common to every
label. Set μ=Y−s and Xᵢ=μ+qᵢ.
There are n=1,3,5,7 examples.
Test two equally weighted alphabets

    a=0   qᵢ ∈ {−1,+1}
    a=1   qᵢ ∈ {−1.4,−.2,.2,1.4}.

Each draw has mean 0 and variance 1.
Take independent draws (c=0), then
one common draw repeated n times
(c=1). Enumerate all possibilities.

For exact D=Y−mean(Xᵢ) compare

* ordinary cuts ±.5 as in 644,
* the 644 rule unchanged for both
  alphabets. Round nD to nearest
  integer. Odd means unchanged.
  Even means use its sign, choosing
  −1 at zero,
* the best possible correct count
  using complete inputs (Y and
  ordered Xᵢ), exact D or D rounded
  to .1, .2, .5. For each observed
  value take the largest label count.
  The rule knows the distribution.

Round half ties toward +∞. Keep
the smallest maximizing label for
the exact D decoder. Give all
readers n. In controls.csv write
16 integer rows sorted by a,c,n

    a c n total cuts parity allInputs exact tenth fifth half

Use one Y here. Translation drops
out of every equality test. Compare
to ideal Gaussian noise analytically
as a check of what generalizes.

## Physical response

Use [644](../644-examples/) timings
and rotating launches with h=1/32.
Only the examples carry noise.
Test independent draws in two
settings, a=0 with n=7 and a=1
with n=3. Hold out

    Y=5.31,6.31,7.31,8.31

with every s and noise word.
Read D from velocity as in 644
and compare cuts, parity and a
decoder given the correct alphabet.
For this last reader, round D to
the lattice 1/n for a=0 or 1/(5n)
for a=1 and apply the exact D rule.
Count a rounded value outside its
support as a miss (code 9).
Each reader uses the same released
state. Test additive uncertainty
of .02 on D for lattice recovery.

In tests.csv write 2,304 rows
sorted by the first four integers

    a y s word n target wave cuts parity tuned

Use y=100Y. Digits of word in
base 2 or 4 select the alphabet
in increasing order, least
significant digit first. Save
target=5n times exact D and wave
as the velocity score in units of
10⁻¹². Other columns are integers.

## Predictions and checks

* For a=0 independent, expect
  parity and exact D to attain
  the full upper bound on accuracy
  1−1/(3·2ⁿ). Shared noise caps
  this at 5/6. Test for information
  loss at a coarse .5 resolution.
* For a=1 expect perfect prediction
  from one complete pair (X₁,Y),
  even with common noise. Predict
  a strict loss using exact D for
  n=3 independent, and another loss
  using unchanged parity. Report
  any reversals against simple cuts.
* On both wave grids predict exact
  recovery of the target lattice
  even with .02 uncertainty and
  therefore optimal exact D counts
  for the tuned reader. Expect the
  two untuned methods to reproduce
  their arithmetic decisions without
  added error. A single difference
  falsifies the respective prediction.

Use direct enumeration and independent
counting by convolution and support
tests. Check exact matches. Use the
two solvers of 632 at two resolutions,
absolute refinement and replay errors
below 10⁻⁷ in D, balance below 10⁻⁸,
and matching decisions. Report all
failures or necessary adjustments.
