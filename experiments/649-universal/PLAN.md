# 649 · Does the reader need to know the noise law?

An exploratory project note proposed
that a single lookup on the exact
score d from [647](../647-decoder/)
could attain both three-example
optima, despite 11 shared values.
Check the claim independently
and try to break it. This is a
test of a designed reader. No
noise law is inferred by fitting
wave data.

## Exact comparisons

Take all labels s=−1,0,1 at each
Y. Let Xᵢ=Y−s+qᵢ. Draw three
independent qᵢ uniformly from
one alphabet throughout a trial.

    a=0    q ∈ {−1,+1}
    a=1    q ∈ {−1.4,−.2,.2,1.4}

Define tᵢ=Y−Xᵢ and d=mean(tᵢ).
No reader sees a. Keep n=3.
For each possible observation,
count the labels under each law
separately. Compare maximizing
sets and identify empty intersections.
Select the smallest maximizing
label on an equal prior mixture
of the two independent laws, with
each law normalized before pooling.
Challenge the shared rule by
repeating one draw three times
instead. This changes the joint
law but preserves each marginal.

Predict 11 shared d values,
zero conflicts, and 23/24 and
187/192 for this one lookup.
Before any new enumeration we
also predict a simpler universal
rule. Round 15d to the nearest
integer. Odd gives zero. Even
gives its sign, resolving zero
as −1. Every 5q is odd and all
three draws contribute, suggesting
this rule can match the shared
lookup. Compare rounding 3d
instead, ordinary cuts ±.5 and
readers given one pair or all
inputs. Expect 23/24 and 192/192
with complete inputs and only
20/24 and 192/192 with one pair.
Expect the repeated second law
to force a conflict with its
independent version at d=.4.

For exact d and additive error
bounded by r predict both optima
attainable for r<1/30 and failure
for r≥1/30. Prove or disprove
sharpness. Separately round to
.1, .2 and .5. Check whether
there are competing optimal labels
even after retraining the lookup
on each coarser partition.

## Exact table

In controls.csv use columns

    mode p q r oldM oldZ oldP newM newZ newP
    repOldM repOldZ repOldP repNewM repNewZ repNewP
    lookup conflict

Mode 0 reads d. Modes 1,2,3
read d rounded respectively to
.1,.2,.5. Mode 4 reads t₁ and
mode 5 reads (t₁,t₂,t₃). Encode
each observation as (p,q,r) in
units of 1/30 with unused fields
zero. Use round-half-up towards
+∞ throughout. Write one row
per observed value at a fixed
Y, ordered by mode,p,q,r.
M,Z,P count labels −1,0,1.
For each repeated law count
one case per distinct noise draw
and label. Lookup and the Boolean
conflict refer to independent
laws only. Empty groups impose
no constraint.

## New physical trials

Use [644](../644-examples/) and
[632](../632-contrast/) rotating
launches, h/3 per example, h for
the final Y. Start Y a half-period
after the last example starts.
Let T=π/√2 and compare three
common schedules, each applied
to **both** independent laws.

| m | h | Example start spacing |
|---:|---:|---:|
| 0 | 1/32 | 2T |
| 1 | 1/32 | 2T+.10 |
| 2 | 1/8 | 2T |

Use Y=5.47,6.47,7.47,8.47 each
with every s and noise word. Read
the final velocity score D and
record the complementary position
score Q to check what adding a
second observation could reveal.

    D=−C′/(.02h),   Q=−√2(C−1)/(.02h).

Keep all decisions on D alone.
Compare ordinary cuts, both
odd/even rules and the exact
mode 0 lookup keyed by rounding
15D. A missing value is an error
(code 9). Also use the mode 1
lookup with D rounded to .1.
Compute worst-case correctness
under additional ±.02 and ±.04
errors in D for the 15D rule.
For each fixed Y and d bound the
spread of Q across histories.

Predict every mode 0 score recovers
its lattice point even with ±.02
error and the smaller error budget
also permits erasing residual
differences in Q. Expect both
optima to fail for the 15D rule
under ±.04 errors. Predict at
least one lattice miss with
mistimed examples before adding
noise and at least one at h=1/8
after adding ±.02. Record timing,
information supplied, precision
and the limits of these grids.

## Wave table and checks

In tests.csv write 2,592 rows
in increasing m,a,y,s,word
order with columns

    m a y s word target D Q cuts three fifteen lookup
    tenth safe2 safe4

Use y=100Y. The base 2 or 4
digits of word select the noise
in increasing order, first
example in the least significant
digit. Target=15d. Round D,Q to
nearest 10⁻¹². The other fields
are integers. Safe2 and safe4 mark
whether every allowed perturbation
still gives the right answer.

Independently derive the exact
counts by enumeration and by
convolution or support membership.
Check all rows exactly. Use the
632 direct RK4 and intensity Taylor
solvers each at two resolutions.
Require D,Q refinement and replay
differences below 10⁻⁷, balance
errors below 10⁻⁸ and identical
decisions including after rounding.
Report failures without adjusting
the readers to fit trajectories.
