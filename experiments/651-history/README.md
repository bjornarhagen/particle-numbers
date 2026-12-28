# 651 · One old pair helps, but only a little

**The receiver carries enough
information to raise the best
current-pair score from 7/12 to
281/480. That is one extra correct
answer per 480 trials on average.**
The fixed reader must know what
to do with the evidence. A simpler
parity rule hurts. So does feeding
the right rule a history from
the wrong regime.

An ordinary linear oscillator and
a weighted arithmetic sum gave
the same gain as the wave. This
experiment tests physical storage.
We built the interpretation into
the readout. The receiver does
not infer a rule from experience.

## How we store the earlier difference

Use two independent pairs under
the same hidden regime, equally
likely A or B. Each supplies
X=Y−s+q, Y. Only the current label
s is scored. Neither label nor q
is passed to the receiver. The
[plan](PLAN.md) gives all probabilities.
The four Y values are 5.43,6.43,
7.43,8.43. We cross earlier and
current levels independently.

As in [632](../632-contrast/),
prepare a real receiver C=1 at
rest and four rotating sources.
Input intensity is .01 times
each level. For T=π/√2,

| Start | Input | Contact length |
|---|---|---|
| 0 | Earlier X | h/8 |
| T | Earlier Y | h/8 |
| 2T | Current X | h |
| 3T | Current Y | h |

Between contacts only C and its
velocity continue. Use just the
final velocity. One half-period
reverses the previous push, giving
the following short-contact limit.

    earlier o = earlier Y − earlier X
    current d = current Y − current X
    D = −C′/(.02h) → d + o/8

Indeed a force −.02X of length h
gives a velocity kick −.02Xh to
leading order. The free linearized
oscillator reverses both coordinates
after T. Short contacts and bounded
inputs keep the receiver within
O(h) of equilibrium on this finite
window. Each source's intensity
converges to its launch intensity
over its shrinking contact.

The reader rounds D to get d,
then rounds 8(D−d) to get o.
Clip each integer to [−3,3].
The fractional part carries the
extra information because we
chose different durations.

    if abs(o) == 2 and abs(d) <= 1
        return −1 if d == 0 else 0
    return sign(d)

The parity control replaces
the condition abs(o)==2 by “o is
even”. The baseline ignores o.

## Where the small gain comes from

This is the one-pair case of
[650](../650-evidence/), with a
different Y range. For either pair
d=s−q, so conditional on d the
actual Y adds no information about
s or the regime. Marginalizing
the earlier label gives the
following masses out of 120. Each
entry for a nonzero value is per
sign.

| Earlier difference | 0 | ±1 | ±2 | ±3 |
|---|---:|---:|---:|---:|
| A | 38 | 23 | 17 | 1 |
| B | 32 | 32 | 8 | 4 |

For current d=1 the three label
weights for −1,0,+1 are (1,16,6)
under A and (4,4,24) under B.
Changing from sign to zero gains
10 counts in A and loses 20 in B.
At d=−1 the same trade applies.
At d=0 the same trade applies to
switching from zero to either sign.
We fix −1 there. For |d|≥2 sign
is always a maximizing label.
Hence the switch requires earlier
A mass more than twice B mass.
Only |o|=2 clears this threshold.
The two signs and three affected
current differences contribute

    2·3·(10·17−20·8) / (2·120²) = 1/480.

Even o has masses 72 and 48.
It points toward A, too weakly
to justify changing any decision.
The best reader given only this
extra parity bit can ignore it.

For an upper bound, group by
everything visible to each reader.
Add the largest label count from
each group. Choosing the maximizing
label reaches that bound.

| Observation | Best correct weight of 460,800 |
|---|---:|
| Current Y alone, or clock | 153,600 |
| Current X alone | 225,600 |
| Both current levels | 268,800 |
| Both current levels plus earlier parity | 268,800 |
| All four levels | 269,760 |
| Current levels with regime supplied | 326,400 |

X alone leaks information because
of the finite level range. The clock
is fixed across labels. The tiny
improvement over both current levels
cannot come from either cue alone.
One cannot beat the four-level
bound with any apparatus driven
only by these unlabeled observations.

## Finite tests

Each row uses all 784 distinct
four-level inputs. Counts are
probability numerators over
16·2·120²=460,800. These are
deterministic comparisons under
one specified law of inputs.
Both solvers use the history
reader above. The final column
allows an adversarial score error
of up to .02 on the wave.

| Condition | Linear | Wave | Wave with error |
|---|---:|---:|---:|
| h=1/32 | 269,760 | 269,760 | 269,760 |
| h=1/8 | 269,760 | 269,760 | 269,760 |
| h=1/4 | 269,760 | 258,600 | 220,216 |
| Reset before pair two | 268,800 | 268,800 | 268,800 |
| Block both earlier links | 268,800 | 268,800 | 268,800 |
| Last launch early by .1 | 267,760 | 267,120 | 211,584 |
| Last launch late by .1 | 247,480 | 247,760 | 222,480 |

Interventions use h=1/32. At this
width and correct timing both
differences were recovered in every
case, even with .02 score error.
The maximum absolute departures
from the arithmetic prediction were
below .001992 for the wave and
.001299 for the linear comparison.
Parity gave 257,280. The wave with
baseline alone gave 268,800 in
every setting. Increasing h to 1/4
gave wave distortion up to .12406.
The extra information is easier to
break than the current comparison.

When old and new regimes are
opposite, keeping the fixed history
reader at nominal settings gives
243,840. Drawing them independently
gives 256,800 on the same scale.
The reader assumes the association
between past and present continues.
The sign of the benefit depends
on that assumption.

### After-plan check on larger errors

At .07 error the fixed history
reader guarantees only 143,808
at h=1/32. Can a better decoder
still beat the baseline?

An adversary can move the scores
for o=1 and 2 to d+1.5/8 and
similarly for the negative pair.
Move the other scores to their
ideal arithmetic values. Every move
costs at most 1/16+.001992 < .07.
The two merged groups each have
earlier mass 40 in both regimes.
None of the remaining groups has
an A to B ratio above two. The
resulting observation can therefore
do no better than the baseline.
Conversely rounding D always recovers
the current d since
3/8+.001992+.07 < .5. Thus the best
guaranteed accuracy is exactly 7/12.
This argument uses the numerical
distortion bound on this grid.

## Costs and checks

The reader needs h, calibrated
amplitude, signed velocity at release,
rounding and a distribution-specific
branch. At h=1/32 score error .02
allows velocity error 1.25·10⁻⁵.
The four preparations require a
duration ratio of eight, fixed
switches and 3T+h until readout.
Each source of physical intensity
I costs 1/64+12I² in free energy
plus signed interaction work when
linked and unlinked. The reset
removes up to 2.75·10⁻⁸ of receiver
energy here. A program with both
raw differences could store the
single Boolean |o|=2 instead.

The [driver](history.py) uses
632's Cartesian RK4 solver at
256 and 512 steps per time unit.
The [replay](check.py) uses its
intensity Taylor solver at 8 and
16. The linear calculation uses
rectangular pulse responses in one
and piecewise exact propagation in
the other. The replay finds nearest
codes from 48 midpoints. Both
check all decisions reachable
under each error budget. One
counts complete observations, the
other uses the earlier marginal
masses and current label likelihoods.

The [wave table](tests.csv) and
[weighted comparisons](controls.csv)
passed all checks. Refinement and
fine replay differences were below
7.61·10⁻¹⁰ and 5.26·10⁻¹¹, energy
errors below 2.2·10⁻¹³. The
arithmetic column uses the original
d+o/8 as a fixed benchmark even
when the physical inputs are
blocked or the receiver reset.
See the [plan](PLAN.md) for column
scales and mode definitions.

    python run.py 651
    python -B experiments/651-history/check.py --details

[Topic guide](../../ADAPTATION.md) · [Sources and methods](../../SOURCES.md#study-651)
