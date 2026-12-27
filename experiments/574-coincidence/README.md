# 574 · One release, two matching integrals

**The two sign products gave the same
displayed energy, momentum and charge
at a single common release.** The
stored detector waves were still easy
to tell apart in a full-state comparison.

This is numerical evidence. Zero in
the [distance column](tests.csv) means
the value rounded to zero at 10⁻¹².
The winding test gives a separate,
conditional argument for exact equality
somewhere in the rectangle. See
[575](../575-enclosure/) for a narrower
test of the continuous equations.

## How we chose the case

Use [571's](../571-joint/) unshifted
setup. Keep b=11/96, the probe amplitude
that had given the smallest interpolated
gap in that study. Use one moving probe.
Keep the second input amplitude β=.66.
Change the **first** amplitude α. For a
given comparison the only difference
between launches is the second sign,
ρ=+1 or −1. Both have first sign +1
and release at the same q.

We first ran a pilot with the coarse
Fourier solver. The estimated gap
q_A−q_B between the energy and momentum
matches was about .012882, .002008 and
−.009572 for α=.71, .73 and .75. The
same search at b=1/30 for α=.75,.80,
.85,.90,.95,1 did not reveal a reversal.
To repeat these exploratory probes,
run this from the 574 directory.

```python
import coincidence as c

for n, pulses in [(96/11, [.71, .73, .75]),
                  (30, [.75, .80, .85, .90, .95, 1.])]:
    c.N = n
    for alpha in pulses:
        print(n, alpha, c.joint.tests(c.Run(1).trace(alpha)))
```

The tuple gives both counts, both
crossing times, signed gap and the
time and distance of closest approach
on the polygon. The [plan](PLAN.md)
froze a new rectangle around the
promising region. The choice of case
therefore depends on the pilot.

## Locating the near equality

For R=(E,P)/|Q| define
G(q,α)=R₊(q,α)−R₋(q,α). We simulated
25 amplitudes at spacing .0025 over
[.705,.765], each with 1,025 readings
at spacing 1/512 over [14,16]. The
closest sampled point was α=.735 and
q=14.373046875, with distance .0000664.

Starting at that point, the [driver](coincidence.py)
estimated a Newton step. It used the
coupled exchange rates in [566](../566-invariants/)
for the q derivative. A nearby launch
with α changed by 10⁻⁵ gave the other
column. New trials were direct simulations,
with a fractional final step as needed.
The [replay](check.py) used a different
field solver and finite differences
in both variables. It recomputed its own
root and also checked the reported pair.

The fine Fourier pair, rounded to
10⁻¹² **before** the last simulation, was

    α = .733545590307
    q = 14.373377415985

Both signs then gave

    R = (2.376105857214, −2.105412961971)

to the displayed precision. The charge
is exactly the same by construction,
Q=−√5 b² J₁₆. The fine finite difference
search found α≈.733545589619 and
q≈14.373377414828. Differences between
methods exceed the final Fourier residual,
so the extra digits identify the saved
test, without certifying its accuracy.

| Fine method at saved pair | ‖G‖ | Scaled detector distance |
| --- | ---: | ---: |
| Fourier | 3.08·10⁻¹⁴ | .681454422668 |
| Finite difference | 1.63·10⁻¹⁰ | .681454423216 |

The last column compares v/b and v_t/b
at release in [565's](../565-release/)
sampled L² norm, using the shared grid
spacing 1/8. It measures a difference
in the fields hidden by these integrals.
It does not by itself give a local
reader. All three integrals persist
to a common observation time 16.

## A second test of the match

Go counterclockwise around the rectangle
in (q,α), starting at the lower left.
At each [boundary node](controls.csv)
round both R vectors separately to
10⁻¹⁰, form G and connect successive
points. Winding counts net turns of
this loop about zero. We used [571's
two exact geometry checks](../571-joint/),
with different rays and different
segment-distance calculations.

| Spacing multiplier | Winding | Clearance |
| ---: | ---: | ---: |
| 4 | +1 | .0007340815 |
| 2 | +1 | .0007339434 |
| 1 | +1 | .0007339164 |

For a **conditional** continuous result,
suppose that the simulated R vectors
have Euclidean errors ≤10⁻⁵ before
rounding at the boundary nodes.
There A<2.41 in the table. The
[566 energy argument](../566-invariants/README.md#how-much-can-the-curves-bend)
applies because

    H ≤ (.765²+.66²)·.714
         + b²(.9·.714+5·2.24) + 4b⁴·2.24 < 1.

Thus on the two edges at fixed α,
A≤2.411 exp(9/1024)<2.44 and
‖G_qq‖≤488. Along the other two edges
at fixed q **also suppose** ‖G_αα‖≤800.
The uniform interpolation error bound
for the loop, including both signs, is

    2·10⁻⁵ + 2·10⁻¹⁰
    + max(488/(8·512²), 800·.0025²/8) < .000646.

This is less than the clearance. The
[straight deformation argument](../566-invariants/README.md#why-a-turn-around-zero-implies-a-collision)
then forces a zero of G in the interior.
This study does not establish the nodal
error or the second derivative bound
in α. It also does not establish
uniqueness or an exact zero at the
stored decimal values.

## Checks and reproduction

All numerical predictions passed.
The largest change with refinement
of the 25 traces was below 3.4·10⁻¹⁰
for Fourier and 5.3·10⁻⁹ for finite
differences. Fine-grid energy and
charge drift stayed below 6·10⁻¹¹
and boundary errors below 1.4·10⁻¹².
We corrected a path in the first replay
that pointed to 571's tables. Repeating
the driver gave identical tables.
The checker compares all 26 test rows
and 2,096 boundary nodes.

    python run.py 574
    python -B experiments/574-coincidence/check.py --details
