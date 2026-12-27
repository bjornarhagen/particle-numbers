# 626 · Why does a deliberate error sometimes help?

## Earlier observations

In [622](../622-calibration/) the
first eight angles fit a slope.
The same small bias on seven of
them destroyed many later readings.
During the audit of 600 the lead
agent also tried fitting just peak 7
with known zero origin. For a6=100
and dk7=−10,−1,0,1,10 this gave
247,158,140,123,127 misses at peaks
8–511. Adding .0001 rad at peak 7
reportedly repaired every row.
Recheck separately on the saved
600 table. That comparison is
exploratory.

## Prediction before new trajectories

Use 600's X,Y, both 1 at rest.
For fixed n put θ=2πn√(5/2).
At nominal coupling predict the
first variation of the marker angle
at the nth clock maximum is

    D(θ) = −sin(2θ)−9 sin(θ)/8−sin(3θ)/8

per unit launch scale A. Include
the change of peak time. At n=7
this is about −1.34 radians per
unit A. A positive read error can
therefore cancel much of it. This
formula should be independently
checked. It need not describe
the leading error at large n.

In controls.csv use A=±a6·10⁻⁶,
a6=300,1000 in order at k=.25.
For n=1,…,32 let r± be the wrapped
angular residual relative to θ
for each sign. Write 64 rows

    a6 n predicted measured even

for D, (r+−r−)/(2|A|) and
(r++r−)/(2A²), scaled by 10⁸.
Seek first variation error under
.001 at a6=300. Compare the even
component across the two sizes.
Use scaled displacement variables
for both signs throughout.

## Tests

Use full positive launches with
a6=25,100,300,1000,3000, each
with dk7=−10,−2,0,2,4,10. Take
the calibration label l=1,2,4,7
then 0. For l>0 estimate the angular
step correction from the wrapped
phase residual at l divided by l.
For l=0 fit the anchored slope on
0,…,7 as in 622. All methods score
each individual peak 8,…,511 by
nearest phase among all 512 labels.
No later label is shared with the
reader. Assume known A and zero
origin. Use only nominal coupling
in all corrections.

In tests.csv write 150 rows in
a6,dk7,l order with miss counts

    a6 dk7 l raw bias train both reverse

* raw fits the original angles.
* bias adds .0001 rad at each
  fitted index above zero.
* train applies the inverse of
  θ↦θ+A D(θ) to calibration data.
* both uses that inverse on the
  calibration and later readings.
* reverse uses the wrong sign of
  A in both corrections.

Predict lower total error with both
than raw and reverse at a6≤300.
Predict bias worsens some other
anchor and that at least one
corrected test at a6≥1000 fails.
Challenge the correction close to
the return at 456 peaks and look
for designs it spoils. No claim
of uniform robustness. Reuse both
integrators of 600 and 622 with
relative energy drift <10⁻⁷, seek
identical counts and agreement in
continuous outputs within 10⁻⁴.
Keep any misses or near-ties.
