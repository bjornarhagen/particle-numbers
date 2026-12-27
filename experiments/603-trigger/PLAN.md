# 603 · Can the receiver supply its own timing?

[601](../601-scatter/) found that
timing uncertainty can defeat any
instantaneous measurement of one
scalar. Keep both launches at ε=1
and both widths. Ask how many extra
local data suffice. Assume the
direction and width of the pulses,
the spatial center, gain, initial
receiver state and nominal profiles
are known.

## Tests before inspection

Let U=C² at the center, V=∂τU,
F=C² at ξ=6, τ=t/w and ξ=x/w.
F is homogeneous throughout this
experiment by finite propagation.
It shares the initial receiver
clock. It has no sign information
in the continuum.

1. Give the observer just one
   simultaneous reading at an
   unknown time in [1.875,2.125].
   Compare the two signs' sets of
   possible U, U−F, (U,V), (U,F)
   in the max norm. Minimize over
   two independently varying times.
   Expect zero clearance for U,
   positive for both pairs. Test
   the simpler subtraction too.
   A strict gap greater than twice
   the absolute error in each
   component suffices. Try errors
   10⁻¹⁰, 10⁻⁹ and 10⁻⁶. Predict
   both pairs survive 10⁻¹⁰ at both
   widths and 10⁻⁶ only for w=1.
2. Instead follow U from launch and
   use the first crossing of its
   [601 midpoint](../601-scatter/controls.csv)
   in the nominal direction. Use
   rising for w=1, falling for w=1/8.
   Count earlier crossings in the
   opposite direction. Predict one
   earlier descending crossing for
   the wide case. Record V and F
   separately at the trigger.
   Predict that either distinguishes
   the signs when the threshold is
   exact. Calibrate each scalar at
   the midpoint of the two nominal
   event readings. Shift the trigger
   level by an arbitrary constant
   offset up to the same errors
   listed above, independently for
   each launch. Find the worst signed
   margin for each event rule, after
   allowing that error also in the
   output. Seek a failure. These are
   fixed calibration biases, with
   ideal detection and no latency.
3. Audit the trajectory before the
   events. Check strict monotonicity
   of U and F on the uncertain window
   numerically and zero sign response
   in F. Include common gain errors
   as a stress by multiplying U,V,F
   by 1±.001 using the original
   trigger and decision levels.
   A missed event or one outside
   the window fails that trial.

## Measurement and verification

Use NumPy. Solve through τ=2.125 on
601's domain. Save polygonal traces
implicitly by the algorithm, using
each RK4 step at 256 and 512 steps
per τ with 64 and 128 cells per
width respectively. Measure exact
segment distances on these polygons.
Check all possible trigger readings
along each clipped polyline. Compare
to an independent physical replay
and distance algorithm. Mesh checks
do not certify continuum clearances.

Save tests.csv with 8 rows in
ascending den,kind for den=1/w and
kind=0,1,2,3 for U,U−F,(U,V),(U,F).
Append gap, the minimum distance,
then bits ok10,ok9,ok6 for positive
clearance under each error budget.
For U−F allow twice the input error
per reading. Save controls.csv with
16 rows in ascending den,code,sign.
Use code=0,1,2,3 for nominal and
the three additive error sizes.
Append nominal event τ,V,F, count
of earlier reverse crossings, two
signed worst margins including the
error allowance and the numbers of
successful gain stresses out of two
for V and F at zero additive error.
Round all real outputs to 10⁻¹⁴.

Require far sign differences below
10⁻¹⁰ and agreement of U with 601's
overlapping rows to 10⁻⁹. Compare
gaps and signed margins to 10⁻⁶
absolute for w=1, 10⁻¹¹ for w=1/8.
Compare nominal times and readings
to 10⁻⁵. Check all discrete decisions
on both fine grids. Document failures
and sensitivity. Runtime observation
of V costs a derivative. A distant F
requires synchronized data or later
comparison. No causal real-time use
at the center is presumed for F.
