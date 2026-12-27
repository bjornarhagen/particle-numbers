# 637 · Could the reported answers be a simulator bug?

Audit [632](../632-contrast/),
[635](../635-delay/) and
[636](../636-reference/) before using
the later copy proposal. Treat their
files as regression targets, never
as independent statistical trials.

## Contract

Initialize the scalar receiver C=1
at rest. During each contact of
coupling g with a fresh complex v
evolve

    C″=C(1−C²−2g|v|²),
    v″=v(1−16|v|²−2gC²).

At separation remove v, carry just
C,C′, and take g=0 until next start.
Use the published plans for launch
speeds, spacings, switches, controls
and readout thresholds. The solver
gets physical inputs only. The sign
label is used to construct inputs and
judge results. No reader may receive
the sign, row number or start times.
It may receive the specified duration.

Build two new solvers without
importing any of the old code or
one another. Use angular momentum
reduction and extrapolated midpoint
integration in the driver. Check
with Cartesian Hamiltonian splitting
at an independent pair of mesh sizes.
Use the same units but different
formulas for the decision thresholds.
Check balances against the original
potential including signed switch
work and any reset.

## Regression tests

In tests.csv report one row per
source and duration, ordered by
source then j. Source ids 6320,
6321,6350,6360,6361 denote tests
and controls (suffix 0 or 1).
Use all rows and verify key sets.
Use the published j index within
each source, giving 20 rows in all.

    source j rows votes mismatch gap12 refine12 drift15

Count both 632 decisions, both
635 flags or the one 636 decision.
Compare the nominal 632 position,
velocity, stored and final energy,
switch work and fresh intensity
change. Compare control velocity,
energy, reset and later energy.
Include E/h² for both. For 635 take
the rounded shot Y,d as inputs,
reconstruct both observed coordinates
and energy, and check residual to
the prescribed target and input
validity. This audits the reported
witnesses, not the root finder or
derivatives. For 636 audit Y, score,
observer energy before reference,
both reference switch costs, final
energy and later energy.

Report maximum absolute discrepancy
from those columns, mesh refinement
change on those measurements (both
rounded up in 10⁻¹² units), and
largest energy balance error per
segment (rounded up in 10⁻¹⁵ units).
Require gap <10⁻⁷, refinement <10⁻⁶,
drift <10⁻⁸ and every decision and
flag identical. Independently check
these tolerances, not identity of
roundoff between the methods. Keep
and investigate any misses.

## Held-out interventions

Before any trial fix fresh Y=
.045,.065,.085,.105,.115, every
sign −1,0,1 at each, X=Y−.01s.
Use 632 nominal half-period spacing
and h=j/256 for j=1,2,4,8,16.
Use seven modes in order.

0. Intact.
1. Misread the interval between starts
   as the free gap.
2. Reverse the sign in the direction
   decoder.
3. Block the first coupling.
4. Reset just before the second pulse.
5. Rotate the first inputs among signs
   at each fixed Y, taking the next
   sign cyclically.
6. Give the source the contact force
   for C=1 throughout each pulse,
   suppressing receiver backreaction.

In controls.csv give 35 rows in
mode then j order

    mode j right change distinct delta12 drift15

Count correct directions and binary
change answers. Count distinct pairs
of answers summed over the five Y
values. Report the largest absolute
difference from the *intended* sign
score s·.01, using signed decoded
velocity before thresholding, and
energy defect as above. Compare score
differences between solvers to 10⁻⁷
and counts exactly. Drift for mode 6
is a diagnostic of a broken model.

Expect all intact labels right,
decreasing score discrepancy under
each halving and at least a threefold
reduction from j=16 to 8. Expect
the wrong clock to spoil convergence
to the intended order but possibly
pass classification and energy checks.
Predict modes 2–5 at most five correct
directions per block. Predict mode 6
agrees on decisions yet violates energy
balance by >10⁻⁸ at j=16. Also require
the audit to detect independent
single-cell changes to the stored
direction and velocity of 632's first
test row in memory only. A wrong
equation passing a weak test is a
finding. Keep predictions separate
from mandatory regression checks.
