# 501 · The opposite pair sees four, a different pair sees five

**Two opposite probes can lose exactly the
same turn as one probe.** In the wave selected
by [498](../498-sidebands/), changing the probe
separation and adjusting their relative phase
restores the correct answer. Both claims include
error bounds for the full nonlinear wave.

## What hides the turn

Start with angle 5θ+.000003 sin(4θ). The
disturbance adds no net turns. Its interaction
with the five-turn launch seeds components with
one and nine cycles around the ring. The first
of these can grow while the main wave fades.

At θ=0 the field remains real. Here is what
each part contributes at the original ninth
peak near time 15.765.

| Component | Approximate signed contribution |
| --- | ---: |
| Five cycles | −.022389 |
| One cycle | +.005916 |
| All others together | Below .0000001 in magnitude |
| Total | −.016472 |

Squaring gives about **.00027134**, below the
marker of .00038820. With the one-cycle component
removed this same instant clears the marker.

The spatial mean is exactly zero. Both the
five-cycle and one-cycle components change sign
half a lap away. Every other component does
too. Taking half the difference of opposite
probes gives the original field at all times.

## A pair that separates the two components

Move the second probe to **one eighth of a lap**
from the first. Rotate its field back by 45
degrees. Now the one-cycle parts align, while
the five-cycle parts point in opposite directions.
Half the difference cancels the former and keeps
the latter.

We located the [peaks](tests.csv) again on
each signal. The table rounds heights down
to eight decimal places.

| Reading | Ninth peak | Tenth peak | High peaks before stop | Answer |
| --- | ---: | ---: | ---: | ---: |
| Original or opposite pair | .00027133 | Already stopped | 8 | 4 |
| Remove one-cycle term | .00050685 | .00020270 | 9 | 5 |
| Shift and rotate second probe | .00050685 | .00020270 | 9 | 5 |

The last two ninth peaks have slightly different
times, near 15.82547 and 15.82544. The rotated
pair cancels additional frequencies. The earlier
rule with a .007 gate also gave five on every
reading. It needs more calibrated levels but
works at the original camera alone here.

This probe choice uses the known relation
between the winding and the ripple. It needs
simultaneous measurements with a shared phase
and scale. Both the one-cycle and five-cycle
components still influence the nonlinear wave
throughout the calculation.

## Verification

The [argument](PLAN.md) shifts the equations in
[493](../493-witness/) to represent spatial
frequencies 1+4r. Index r=0 now represents the
one-cycle term. We keep the full equation,
including the effect of omitted frequencies,
in bounds for the field and its derivatives.

The two calculations gave uniform field error
bounds through time 18 below 1.26×10⁻¹⁸ and
4.49×10⁻²¹. The difference between removing
the one-cycle term and using the rotated pair
was below .00000166 in the signed field over
that interval. Both methods agreed on all
29 stationary points and six [control rows](controls.csv).
Every forecast passed. These are computer-assisted
bounds without formal proof-assistant verification.

Run here with standard Python.

    python3 -B slow.py
    python3 -B check.py --details

The first command regenerates the tables. The
second verifies all rows independently. Omit
`--details` for the short report.
