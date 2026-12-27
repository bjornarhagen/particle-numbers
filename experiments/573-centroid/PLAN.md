# 573 · Can one extra bit break the two-release ambiguity?

Use the launch of [566's hidden-release
example](../566-invariants/README.md#could-even-a-nonlinear-reader-fail),
with n=30, a=−5, amplitudes .68,.71 and
σ=1. The detector has energy density e,
momentum P and charge Q. Use the same
A=E/|Q|, B=P/|Q| and add

    K = [∫ x e(x,t) dx − t P]/|Q|.

The x origin and clock start are known.
The reader does not know the release
time q. Read at t=16 in both cases,
or later before the disturbance reaches
the periodic cut. Predict K is conserved
after release on this interval. Therefore
we can evaluate it at the release time
just as in 566.

## Cases

* Restricted. For matching signs release
  anywhere in [14.5,15.5]. For opposite
  signs release anywhere in [12.875,13.75].
  Include the reported collision and
  the p=16 quantized tie of 566.
* Full. Let either sign product use
  [12.875,15.5]. This challenges a
  decoder that uses the different
  release windows as a timing clue.

Measure both trajectories through the
whole interval at a spacing of 1/2048.
For each case try the following.

1. Look for a single threshold in K
   across all releases.
2. Retain only panels where an exact
   collision in (A,B) is possible.
   Can one threshold in K resolve
   all these remaining alternatives?
3. Use every second grid point, as
   in 566's 1024-step experiment.
   Round A,B to 16 fractional bits,
   ties toward positive infinity.
   Test K on the releases that give
   overlapping two-integer codes.

In each comparison use the threshold
halfway between the closer facing ends
of the two K ranges, choosing the better
orientation. Give a negative margin for
overlap and flag a zero margin. A failed
range test for possible collisions
can be inconclusive if the ranges are
overestimates. This is an existence
test calibrated on the calculated
trajectories. It is not held-out.

## Predictions and enclosure

Predict a positive margin in the
restricted case for tests 2 and 3 with
the smaller error assumption below.
In the full case predict overlap for
K alone. Seek a positive margin on the
remaining comparisons. Also show the
settled answer under a change in the
space or time origin and bound the
reader's calibration requirements.

For tests 1 and 2 assume the nodal
A,B,K errors, including table rounding,
are ≤10⁻⁶ or .002 per coordinate. Seek
between-node second derivative bounds
of 250 for A,B and 12600 for K. Use a
box per panel, expanding endpoint ranges
by the assumed error and an extra .000008
for A,B or .000376 for K. In test 2
retain a panel when its A,B box intersects
at least one opposite box, including
touching. In test 3 use the numerical
nodes only, without a claimed rounding
guarantee. Check the K change by free
propagation to times 16,20 for both
launches of 566's explicit tie, then
compare both to K at release. Predict
drifts below 10⁻⁶.

## Tables and independent verification

Use the 566 Fourier and scaled
finite-difference methods at their two
spatial resolutions. Use 128 then 256
time steps per unit up to 12.875 and
then 2048 per unit along the coupled
history. Check relative energy and
charge drift below 10⁻⁵, including work
at switches, and edge errors below 10⁻⁷
at |x|≥40. Compare nodal readings to
10⁻⁶. Report any missed forecasts.
Compute the enclosure table using
displayed integers, independently
checking all box and threshold operations.

In tests.csv give 5377 rows in ascending
order with t=2048q. Use k for the new
quantity in the column names

    t,Aplus,Bplus,kplus,Aminus,Bminus,kminus

Round to 10⁻¹⁰. In controls.csv give 10
rows sorted by case 0,1 (restricted,
full), test 1,2,3 and error (zero for
test 3). Use

    case,test,error,plus,minus,pmin,pmax,mmin,mmax,direction,sum,twice

Give error and K values in the same
units as tests.csv. Record surviving
panel or node counts and outer K ranges.
Set direction=1 if matching should have
the larger values, −1 otherwise, using
+1 for tied margins. Give twice the
threshold and twice the signed margin
in sum and twice. If there are no
survivors fill ranges and comparison
columns with zeros. Replay every row
by default with optional --details.
