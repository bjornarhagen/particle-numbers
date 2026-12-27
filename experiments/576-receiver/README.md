# 576 · A local reading separates nearly matched integrals

**At a single fixed site and time the
receiver distinguished the two sign
products, even though the carrier energy
and momentum per unit charge agreed to
better than 2·10⁻¹⁰.** Both products used
the very same schedule. Moving the timing
by up to .25 reduced the fixed site's
score to 52/100. The largest spatial
separation in the calibration run gave
only 58/100 with a fixed threshold.

## The same switch time

The comparison in [567](../567-relay/)
between two matching rounded readings
used different release times. Here we
took the [final pair from 574](../574-coincidence/tests.csv)
with no further tuning. Keep b=11/96,
amplitudes .733545590307 and .66, zero
shift and release at 14.373377415985.
Only the input signs change between
the two preparations.

Set the interaction to zero at release.
Discard the first field and its velocity.
The carrier v and its velocity travel
freely until time T=20. Couple to fresh
C for two units and then discard v and
its velocity. Read C after another two
units. No measurements, including the
global integrals, enter the switch or
the later evolution.

With [566's definitions](../566-invariants/)
our finer Fourier run gave the same
three rounded values for both products
at release.

    E/|Q| =  2.376105857214
    P/|Q| = −2.105412961971
    Q     = −.065738620651

The distance between the two pairs of
ratios was below 8·10⁻¹⁴ at release in
that run and below 2·10⁻¹⁰ in the finer
finite-difference calculation. These are
numerical results for the rounded inputs.
[575](../575-enclosure/) proves existence
of an exact match nearby under its stated
arithmetic assumptions. It also proves
that a [short interaction](../575-enclosure/README.md#what-a-fresh-receiver-can-retain)
can write a distinguishable record to C.
The longer delays and site comparisons
here have no such guarantee.

## What a one-bit output costs

Read raw intensity |C|². Fix one position
in advance at the [556 site](../556-parity/).
For comparison, find the largest intensity
difference over 369 sites on the left.
Use each nominal pair to calibrate a
threshold at its midpoint. A value on
the lower side indicates matching signs.

| Site | Matching | Opposite | Threshold | Error allowance |
| --- | ---: | ---: | ---: | ---: |
| Fixed, x=−8.375 | 1.016985603 | 1.017043441 | 1.017014522 | .000028919 |
| Selected, x=−10.625 | 1.018433812 | 1.019695810 | 1.019064811 | .000630999 |

The allowance is half the gap. An
absolute error strictly below it
preserves the answer at nominal timing.
This is a one-bit comparison after
calibration. Preparing the state and
resolving the two intensities require
much more precision. The two nominal
answers are the training examples.

The receiver can respond because it sees
the **local** drive −2|v|²C. Matching
three integrals does not impose matching
local intensities. With the interaction
blocked, C stayed in its vacuum. Reversing
both signs left C unchanged. The
[controls](controls.csv) rule out a
difference in the programmed switch
times as an explanation.

## How timing breaks a local threshold

Vary T and the final readout delay
independently in steps of .125 up to
±.25. For each of these 25 schedules
keep all four sign combinations. Each
product occurs twice by conjugation.
The [smallest distances](tests.csv)
were .002199764 in the left intensity
profile and .001601873 in the full
(C,C_t) field, using the grid norm
with spacing 1/8.

Despite that separation the worst signed
threshold margins fell to −.003051441
at the fixed site and −.004796163 at
the selected site. This is more than
a poorly placed threshold. For example
keep T=20 and vary only the final
readout at the selected site.

| Read time | Matching | Opposite |
| ---: | ---: | ---: |
| 23.75 | 1.014402859 | 1.015504854 |
| 24 | 1.018433812 | 1.019695810 |
| 24.25 | 1.019857183 | 1.021037426 |

Both products pass through 1.018. If
the endpoint inequalities hold in the
continuum, continuity implies an unknown
timing offset can make a **single** local
reading ambiguous even for an arbitrary
decoder at this site. More spatial or
timing information could change that.

## Checks

The [driver](receiver.py) uses 567's
Fourier method. The [checker](check.py)
uses scaled finite differences. Both
land on the programmed release time by
an extra fractional step. Both compare
the same sites and sign decisions at
two resolutions. The maximum change
on refinement was below 5.22·10⁻¹⁰.
Agreement with stored results was
within 5.08·10⁻¹⁰. Relative energy
errors on the finer grids were below
4·10⁻¹¹ after accounting for switch
work and the discarded fields. Edge
and conjugation errors were below
1.3·10⁻¹² there.

    python run.py 576
    python -B experiments/576-receiver/check.py --details
