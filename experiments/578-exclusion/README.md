# 578 · No simultaneous match at the six original settings

**At each of the six launches in
[568](../568-shared/), the two sign
products stay separated in energy and
momentum together for every common
release q in [14,16].** The smallest
proved lower bound on the distance in
the normalized readings exceeds .00368.
This is a computer-assisted conclusion
under the [arithmetic assumptions of
569](../569-certificate/README.md#what-the-computation-assumes).

Each comparison fixes the input pulse
amplitudes, the shift a/8, the probe
strength b=1/n and q. The first sign
is positive and the second varies.
Use R=(E,P)/|Q| for detector energy,
momentum and charge after release.
These persist to a common readout at
time 16. The two charges are identical
by construction.

| n | a | Pulse amplitudes | Polygon minimum | Lower bound |
| ---: | ---: | --- | ---: | ---: |
| 30 | −5 | .68, .71 | .004668717 | .004422808 |
| 30 | 0 | .73, .66 | .003928070 | .003681978 |
| 30 | 3 | .66, .73 | .005160958 | .004914703 |
| 54 | −5 | .68, .71 | .005228279 | .004972219 |
| 54 | 0 | .73, .66 | .004549328 | .004292558 |
| 54 | 3 | .66, .73 | .005749044 | .005491791 |

The last column is rounded down. The
[exact integer calculations](controls.csv)
use 10⁻¹² units. All six exceed the
[predicted](PLAN.md) .003.

If the launch and q are known, a
nearest-value comparison to the true
R at that setting tolerates a vector
measurement error below .00184. Any
calibration error also counts against
that budget. The estimate allows a
different comparison at each setting.
It does not exclude the different-time
collision of [569](../569-certificate/)
or collisions for other pulse and probe
strengths as in [574](../574-coincidence/).
It does not certify the counts of the
individual coordinate roots in 568.

## What changes in the wave bound?

Use [569's continuous wave and
polynomial estimate](../569-certificate/)
with N=3073 sites starting at −2.
Continue the coupled equations through
16. At each candidate release the
values of v and v_t are unchanged at
the switch, so evaluating R on this
history suffices. For each launch use
the split high and low arrays for the
initial value at every step, degree
12 polynomials and step size 1/64.
The [driver](exclusion.py) imports
569's slab, endpoint and detector
readout functions directly.

The total launch energy is below .71
at all six settings by [566](../566-invariants/README.md#how-much-can-the-curves-bend).
Every pair of bump interiors is disjoint,
so the translated launch uses the same
piecewise formulas. The displacement
bound on each complex disk in [569's
launch estimate](../569-certificate/README.md#interpolating-the-launch)
still holds. Indeed the pulse amplitudes
are at most .73, giving

    |u−1| ≤ 1+exp(.73·3.5) < 14.

As b≤1/30, the same detector bound 7
also suffices. Thus the derivative
bounds, launch interpolation error,
decimal evaluation and total initial
error budget 10⁻¹⁵ carry over.

Use [569's energy error r](../569-certificate/README.md#how-the-residual-bounds-the-true-wave).
Sum the defect contributions before
the update. Include the previous
endpoint jump, the step's mass ratio,
and the guarded exponential majorant.
The maximum r over all steps was below
1.92·10⁻⁸. This stays inside the tube
of radius .00005 throughout.

The imported readout divides E,P by
√5 J₁₆/900. Here |Q|=√5 J₁₆/n²,
so multiply by n²/900. The [569
readout bound](../569-certificate/README.md#from-the-tube-to-energy-and-momentum)
for the vector is 60r+10⁻⁶ before
this change. Keep that for n=30.
For n=54 we have 54²/900=3.24.
Use 200r+4·10⁻⁶ since 3.24·60<200
and the extra arithmetic and table
rounding cost less than 10⁻⁹, well
inside the slack. The program checks
the same norm bounds for both probes
and rounds each radius outward with
an additional relative guard of 10⁻⁷.
The largest saved allowance over all
12,300 vectors was .000007680781.

## Why the gaps persist between samples

There are [1,025 paired readings](tests.csv)
per setting at spacing h=1/512.
Both signs satisfy A=E/|Q|<2.5 at
the nodes, including error. Between
nodes use |A′|≤9A from the nearer
node and ‖R″‖≤100A, as in 566.

    ‖R″‖ h²/8 ≤ 250 exp(9/1024) h²/8 < .000121.

This is the linear interpolation
allowance per sign. Unlike the
independent time coordinates on the
sides of 569's rectangle, **both**
releases advance along each segment.

Take the polygon joining the displayed
R₊−R₋. Its distance to the true curve
at each time is bounded by twice
.000121 plus the two largest nodal
error bounds for the respective signs.
Subtract this from the polygon minimum.

For each segment with endpoints x,y
compute squared distances to the
endpoints. When the perpendicular
projection of the origin is inside
the segment, include the squared
distance det(x,y)²/‖x−y‖² as well.
The [checker](check.py) instead clips
the minimizing parameter on the line
to [0,1]. Both use rational arithmetic
and integer square roots to round down.

## Cross-checks

The replay tests all launch values
against the separate 551 bump and
detector formulas. It tracks separate
error contributions with the same
569 polynomial and defect functions.
This part shares 569's implementation.
The saved allowances use the generating
run. In checking a local recomputation,
we allow 2·10⁻¹² per radius and 2·10⁻¹⁰
per vector for platform differences.
The checker also verifies that paying
both extra costs at both signs still
leaves the gap positive.

For an independent numerical comparison,
the replay runs [568's scaled finite
difference method](../568-shared/check.py)
with 24 sites per spatial unit, 256
steps per time unit until 14 and 512
steps thereafter. The largest vector
discrepancy was below 5.13·10⁻¹⁰.
All polygon minima agree to 10⁻⁶
with 568's finer polygons.
These checks do not enter the proof.

    python run.py 578
    python -B experiments/578-exclusion/check.py --details
