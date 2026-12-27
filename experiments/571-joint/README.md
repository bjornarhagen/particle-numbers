# 571 · The roots approach, then move apart

**Changing the probe amplitude nearly
aligned the two zeros, but the predicted
reversal failed.** A linear extrapolation
in squared probe amplitude from
[568](../568-shared/) suggested a
crossing near b=.079. At all 37 probe
strengths tested here, on the sampled
curves the momentum match still came
before the energy match.

## A common release

Keep the unshifted input pulses with
amplitudes .73 and .66. Leave the first
pulse positive. Change only the sign of
the second between the two launches.
The probe is the single moving packet
of [565](../565-release/) with amplitude
b. Use the same b and release q for
both launches. At release read

    R=(A,B)=(E,P)/|Q|,   G(q,b)=R₊−R₋,

with detector energy E, momentum P and
charge Q as in [566](../566-invariants/).
Reading later at 16 gives the same R.
We seek a common zero G=0 anywhere in
[14,16] × [1/32,1/8]. Since charge is
the same, equality would match all
three integrals even if the observer
knows the exact release time.

## How close?

Use linear interpolation in q between
readings spaced 1/512 apart. Each trace
had one crossing per coordinate on its
polygon. Sampled strengths are j/384.
The last column is the minimum norm over
the segments of the polygon, with q the
same for both products. Here are selected
rows of the [full table](tests.csv).

| j | q_A | q_B | q_A−q_B | min ‖G‖ |
| ---: | ---: | ---: | ---: | ---: |
| 12 | 14.53292 | 14.45866 | .074252 | .00403267 |
| 30 | 14.43769 | 14.41472 | .022968 | .00118443 |
| 40 | 14.38941 | 14.38548 | .003928 | .00019469 |
| 43 | 14.37947 | 14.37733 | .002144 | .00010483 |
| 44 | 14.37673 | 14.37472 | .002007 | .00009770 |
| 45 | 14.37428 | 14.37218 | .002103 | .00010184 |
| 48 | 14.36874 | 14.36497 | .003767 | .00017969 |

Near the apparent minimum both zeros
move earlier. From j=43 to 44 the
energy zero moves by about .00274,
more than momentum's .00261. From
44 to 45 it moves by .00245, less
than momentum's .00254. The first
extrapolation missed this change in
relative speed. The dependence on b²
in the equations after dividing v by b
does not force linear motion of a root.

The closest point **on the sampled
grid** occurred instead at j=45 and
q=14.373046875, giving distance near
.000104. See the last line of
[controls.csv](controls.csv). The
interpolated minimum for j=44 is near
q=14.37537, between two grid times.

## What the winding test says

Follow the [rectangle boundary](controls.csv)
counterclockwise in (q,b) and join the
G readings by line segments. Winding
counts how many net turns the image
makes around zero. The [driver](joint.py)
counts crossings of the positive
horizontal ray. The [checker](check.py)
uses the positive vertical ray. Both
use exact integer or rational geometry
after rounding R at 10⁻¹⁰. Distance
includes the interiors of the segments.

| Boundary spacing multiplier | Winding | Clearance |
| ---: | ---: | ---: |
| 4 | 0 | .0001797778 |
| 2 | 0 | .0001797171 |
| 1 | 0 | .0001796868 |

The [predicted](PLAN.md) nonzero winding
and .0005 clearance both failed. The
planned subdivision was therefore
skipped. A loop with winding zero can
still hide zeros of opposite orientation.
No exclusion for the rectangle follows.

For clarity, here is the sufficient
test we would need if the winding were
nonzero. Apply the [energy calculation
of 566](../566-invariants/README.md#how-much-can-the-curves-bend)
at α=.73, β=.66, b≤1/8. It gives

    H ≤ (.73²+.66²)·.714
         + (.9·.714+5·2.24)/64 + 4·2.24/4096 < 1.

Hence |A′|≤9A and ‖∂²R/∂q²‖≤100A.
Every sampled A is below 2.41. Assume
a Euclidean error ε≤.001 per vector
at the nodes before rounding. Any point
on the q edges is within 1/1024 of a
node, so A≤2.411 exp(9/1024)<2.44.
For G this gives ‖G_qq‖≤488.

If ‖G_bb‖≤C on the other two edges,
the straight deformation to the true
boundary is safe whenever

    2ε + 2·10⁻¹⁰ + max(488/(8·512²), C/(8·384²))

is less than the measured clearance.
This uses the interpolation remainder
on each edge and the Euclidean rounding
error at both signs. Then a nonzero
winding would imply a common zero, by
[566's deformation argument](../566-invariants/README.md#why-a-turn-around-zero-implies-a-collision).
Here even the q term alone is about
.000233. Neither C nor ε is certified.

## Checks

Both [568 solvers](../568-shared/)
reproduced the result on their two
grids. Refining changed the readings by
less than 3.6·10⁻¹⁰ for the Fourier
calculation and 5.4·10⁻⁹ for finite
differences. On the fine Fourier grid
the largest relative drifts were below
5·10⁻¹¹ in total energy and 8·10⁻¹³ in
charge, and edge errors below 1.2·10⁻¹².
The replay checks all 37 traces and
2,121 controls. Table units and the
fallback rule are in the [plan](PLAN.md).

The near approach at j=44 suggests
holding b=11/96 and varying the input
pulse amplitude jointly with q. That
is the test in [574](../574-coincidence/).

    python run.py 571
    python -B experiments/571-joint/check.py --details
