# 634 · Does the comparison persist?

Return to [631](../631-balance/)
without changing interactions, fields
or initial data. Can the first
comparison fail later for **every**
input? In □+2 the retarded kernel
oscillates. Try to bound its sign
and the nonlinear corrections rather
than extrapolate a short-time error.

## Predictions

Use h=1/m, m=128, gain errors
≤1%, both independent launch shifts
≤h/4 and all A∈[.1,.2] with
B=A+σ/40, σ=±1. For C²−1 at
x∈[11h,13h], use time windows
of radius h/2 with these centers.

* 31.5h. Expect the original sign σ.
* 9/5. Expect positive readings for
  **both** classes. The older impulse
  should already have changed sign
  relative to the younger one.
* 14/5. Expect the opposite sign −σ.

Aim at raw additive intensity error
10⁻⁸ in the first and last windows
and a positive bound in the middle.
Keep the same spatial averaging,
window widths and launch uncertainties.
Distinguish a wrong sign at a late
reading from erasure of information.
Include energy, sensitivity, finite
precision and a clock cost.

## Tables

For m=96,104,112,120,128,136,144,
152,160,192,224,256,384,512 then
p=0,1,5 percent gain tolerance and
σ=−1,+1, put 84 rows in tests.csv

    m p sign early15 reversed15 pass

Use lower bounds on σ(C²−1) at
the early exposure and −σ(C²−1)
at the last, rounded down to
10⁻¹⁵. Pass requires both rounded
bounds strictly above the target.

At m=128 and 1% gain tolerance
scan centers i/100, i=140,…,300
then σ=−1,+1. In controls.csv put
322 rows

    i sign lo15 hi15

with outward bounds on C²−1 over
the full windows and amplitude
intervals at resolution 10⁻¹⁵.

Use the series of J₀(2√y) around
the midpoint of the arguments for
each source, with a derivative
bound on the residual over the
whole window. Seek |v−V|≤.42 A h t
for the left-moving free pulse V,
and similarly for w. Verify by
independent rational calculations.
Report misses and unresolved cases.
The field argument must stand
separately from these finite checks.
