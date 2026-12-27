# 585 · Can free flight reverse a certified receiver record?

Keep [575's](../575-enclosure/) launch
and equations. [582](../582-quartic/)
shows that at release matching signs
have larger X=∫|v|⁴ ds, even at an
exact collision of E,P,Q. In [581's](../581-output/)
numerical table a rounded pair showed
the reverse order at T=18. Test this
on a smaller continuous rectangle and
prove an exact incoming collision there.

## Select a smaller rectangle

Use 575's first final time slab. Set

    q = 919/64 + θ/16384,  226 ≤ θ ≤ 234,
    α = .7336 + .002 x,   −80 ≤ 512x ≤ 48.

This includes [574's](../574-coincidence/)
numerical estimate. Here θ counts
ticks of 1/256 in the slab. Evaluate
the boundary in increasing orientation
of (q,x) with integer θ,512x. Predict
winding +1 and clearance above .0000043
in the difference of the normalized
energy and momentum vectors. Repeat
575's continuous error test.

## Propagate a set of waves

Divide the new rectangle into 4×4
equal cells. Use the midpoint in x
and the latest q of each cell to
start a free carrier candidate.
Enclose earlier releases by charging
the missing coupling force until the
cell's last release. Use the amplitude
derivative of 575's interpolant for
the spread at the common time.

Track the energy error of free evolution
with the method of [569](../569-certificate/),
using the free force −v−16|v|²v and
its own Jacobian. Sample X at T=k/64,
k=920,…,1152. At each T consider a
fresh experiment placing the carrier
in contact with C for h=2⁻¹⁶. Bound
E_C/(2h²) by 582 at that contact time.

Predict both quantities have a uniform
matching advantage at the first T
and a uniform opposite advantage at
the last T, including all errors. If
so, use continuity to prove a tie in
each at a common launch with matched
incoming integrals. The two additional
ties may occur at different delays.
Seek narrower time brackets. No
uniqueness or simultaneous four-way
match is assumed. Retain any misses.

## Reproducible checks

* tests.csv contains 272 rows in
  counterclockwise order from lower
  left. Columns are theta,x_tick,
  Aplus,Bplus,Aminus,Bminus, where
  x_tick=512x. Round each component
  to 10⁻¹⁰ before taking differences.
* controls.csv contains 233 rows with
  tick,plus_low,plus_high,minus_low,
  minus_high,Xgap,Egap. Give tick=64T,
  X bounds rounded outward to 10⁻¹²
  over all cells and signed gaps for
  X and normalized receiver energy
  in the same units. Positive means
  matching larger, negative opposite
  larger, zero means inconclusive.

Replay the shared residual estimate
and independently check geometry
and interval calculations. Test a
central release with the separate
scaled finite difference and receiver
steps of 566 and 582. Predict its X
and normalized receiver energies lie
within the enclosures. This numerical
control is outside the proof.
