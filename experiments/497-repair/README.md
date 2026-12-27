# 497 · Two probes recover the missed fifth turn

**On the five-turn wave that fooled one camera,
two synchronized probes give five.** Subtracting
the spatial mean also gives five. Both results
include error bounds for the continuous nonlinear
wave and checks for missed peaks.

This is one specific launch, selected from
[492's search](../492-break/). It carries the
angle ripple .000003 sin(5θ). At θ=0 the growing
mean cancels part of the ninth return, as
[493](../493-witness/) showed. Here we check
the entire decision again after changing what
we measure.

## What changed at the camera

Keep the wave itself unchanged. Let f be the
field at θ=0 and g the field opposite it at θ=π.
The two probes read the fields at the same time
on the same phase and amplitude scale. Take
half their difference and **then square its
magnitude**. A pair recording only brightness
would lose the sign needed for this operation.

The rule skips launch and counts peaks until the
first at or below the marker, about .00038820.
It halves the number strictly above and rounds
up. Here are the [peak heights](tests.csv) in
each trace, rounded down to eight decimal places.

| Field measured before squaring | Ninth peak | Tenth peak | High peaks before stop | Count |
| --- | ---: | ---: | ---: | ---: |
| f | .00010858 | Already stopped | 8 | 4 |
| f minus the spatial mean | .00050685 | .00020252 | 9 | 5 |
| (f−g)/2 | .00050682 | .00020254 | 9 | 5 |

The ninth peak itself moves. It occurs near
time 15.69561 in the original reading and
15.82540 in the paired one. We found the peaks
of each new trace independently. The rule
uses their order and heights alone.

## Why the pair helped here

Moving halfway around this ring crosses two
and a half of its five repeating cells. That
reverses the sign of the five-turn component
but leaves the spatial mean unchanged. Half
the difference keeps the five-turn component
and cancels the mean exactly.

The pair also removes the other even harmonics
of the repeating cell. This extra removal changed
the signed field by **less than .00000167**
compared with subtracting the mean alone, at
every time from launch through 18. By time 18
the [mean itself](controls.csv) exceeded .0695.
See [496](../496-subtract/#why-the-pair-can-help)
for how pairing affects the first-order response
to this family of ripples.

The result applies to this launch, these sites
and these measurements. A different number of
cells could put the opposite probe at the same
point in a repeating pattern. A general ripple
need not repeat in this way.

## Verification

The two programs reuse the independent
[493 integrations](../493-witness/PLAN.md).
Both keep the mean and all nonlinear interactions
in the error analysis. They select the measured
components only when reading the wave. The
[argument](PLAN.md#why-the-same-error-bound-applies)
shows how the field, velocity and acceleration
bounds carry over to each measurement.

The uniform field error bounds through time
18 were below 1.28 × 10⁻¹⁸ and 4.55 × 10⁻²¹.
Both calculations agreed on all 29 stationary
points and six control rows. All forecasts
passed. The [earlier .007 gate rule](../487-small/#post-plan-deduction-about-the-high-gate)
also returned five for all three measurements.
This is a computer-assisted argument with
rational bounds, without formal verification
in a proof assistant.

Run from this directory with standard Python.

```sh
python3 -B repair.py
python3 -B check.py --details
```

The first command regenerates the tables.
The second independently computes and checks
each entry. Omit `--details` for the short
report.
