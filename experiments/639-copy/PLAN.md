# 639 · Does the third wave need to be a copy?

## Replication, not held out

An exploratory test supplied
the preparation and rule. Use [636](../636-reference/)
with δ=.01, initial source intensities
δX, δY, δZ, X=Y−s and Z=Y/32.
Label s=−1,0,+1 means decrease,
unchanged, increase. All contacts
last h=j/64. The intervals between
starts are π/√2+u and π/√2+v.
Read only released observer energy E.

    R=√(E/2)/(δ h).

Report zero for R<.5, +1 for
.5<R<1, −1 for R>1. Treat exact
boundary ties as misses (code 2).
Recheck at j=1, Y=4,4.25,…,12,
all labels at every Y. The prior
correct counts were

| u | v | Hits |
|---:|---:|---:|
| 0 | 0 | 99/99 |
| ±.02 | 0 | 194/198 |
| ±.4 | 0 | 66/198 |
| 0 | ±.4 | 198/198 |

Try to explain the asymmetry with
a linear forced oscillator. The
first timing error rotates a large
term. The second rotates a residual
which can be much smaller.

## Holdout and challenges

Prespecify j=1,7 and new Y in

    4.03,5.03,6.03,7.03,8.97,9.97,10.97,11.97.

Before any trial we discarded a
draft set of uneven Y values.
There the exact X alone would
identify s. The two runs of unit
steps above retain the extremes
and balance Y. Also score the
interior X=5.03,6.03,9.97,10.97
separately since each occurs with
all three labels. Report the
remaining X cases as edges. The
two stratifications check what
either single input could reveal.

For every Y run all three labels
at each of these (100u,100v) pairs
in order, negative then positive for
each ± and signs linked within a pair.

    (0,0), (±1,0), (±3,0), (±40,0),
    (0,±40), (±2,±40), (±2,∓40).

Try all the following Z on every
case with **the same thresholds**.

| Mode | Z | Purpose |
|---:|---|---|
| 0 | Y/32 | Proposal |
| 1 | 0 | Omit the copy |
| 2 | Y/64 | Weaker |
| 3 | Y/24 | Stronger |
| 4 | Y/16 | Stress thresholds |
| 5 | .25 | Fixed, same mean intensity |
| 6 | √mean(Y²)/32 | Fixed, same mean free source energy |
| 7 | (16−Y)/32 | Permute intensities, exact same marginal costs |
| 8 | Y/1024 | Mistaken amplitude attenuation of 1/32 |

For mode 1 free propagation replaces
the last contact. Track the third
source cost, the work of switching
it in and out, and the cost of the
alternative readouts. A supplied
copy is a fresh external source.
Do not supply s to an evolution
step or decoder. The only use of
the sign outside scoring is to
choose the physical launch X.

## Predictions and alternatives

* Predict the four prior counts
  exactly. Expect perfect direction
  on fresh u=v=0 with Y/32 at both
  durations, and failure with first
  timing error .03 or .4.
* Compare E to the exact response
  of a linear oscillator of frequency
  √2 driven by the same rectangular
  intensity inputs (no fitted
  parameters or source dynamics).
  Predict ≥95% agreement in decisions
  for mode 0 at j=1. Compare the
  scores and report disagreements.
* The simpler two-contact velocity
  L=−C′/(2δh) at second release
  reports −1 below −.5, +1 above
  .5, otherwise zero. Expect this
  to pass the short, precisely timed
  grid, even when energy without
  the third contact fails. Identify
  where L and E have different costs.
* Expect a fixed .25 to beat Y/32
  in worst clean margin at u=v=0,
  j=1. A permutation should still
  give perfect answers there. Either
  finding would challenge necessity
  of a copy. Also count robust
  correctness under score errors
  ≤.1 and include every case.

## Reproduction

In tests.csv use all 693 replication
rows, then in controls.csv all 5,616
fresh rows. Within each table loop
over j, timing pair in listed order,
100Y ascending, s ascending then mode
ascending. Use just mode 0 for the
replication. Both tables have columns

    j u100 v100 y100 s mode Z R linear L
    answer simple direct before source on off outgoing E

The three answers correspond to
R, linear score and L in that order.
Before is free observer energy just
before third contact. Source and
outgoing are free energies of that
source, zero by convention when
omitted. First six key columns
and decisions are integers, all
other values in 10⁻¹² units. Use
full precision in decisions.

Use standard Python, integrate in
radial variables with a symmetric
split integrator and replay with
632's Taylor solver in intensity
variables, each at two resolutions.
Require agreement of decisions,
energy errors <10⁻⁸ and refinement
and cross-solver differences <10⁻⁷.
Check the stored energies also
give the same decisions. Disclose
any changes needed, close margins
and failed predictions.
