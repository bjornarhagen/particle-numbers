# 440 · Both short arrows still rise at half weight

**Both arrows grow throughout the
past up to our observation.** The
first has gained more than .03 in
length. The second has gained only
about .000000032. The wave still
winds twice. We leave its permanent
count open here.

We took the midpoint of [430's
bracket](../430-bracket/). At .45
two turns survive. At .55 one does.
These are weights on a push which
lifts the first dip and lowers the
second one. The remaining weight
goes on a push which lifts both.

## Why half does not cancel

Take weight .5 on each growing
motion of the [complete wave](PLAN.md#one-complete-motion).
Our observation time t=0 is the
same as in [429](../429-weights/).
The two rates λ and Λ are both
near .46645, with Λ larger by
about .000000172.

At the second site the shared
push contributes 1/32 at leading
order. The alternating push
contributes

    −exp(−(Λ−λ) log(16)/λ)/32.

The small difference between
these terms sets the scale of
the reading. Replacing both
exponential scales by the same
one would lose this effect.

| At time zero | Lower bound | Upper bound |
| --- | ---: | ---: |
| Length at the first dip | .24 | .28 |
| Gain at the second dip | 3.19611682·10⁻⁸ | 3.19611684·10⁻⁸ |
| Growth rate at the second dip | 9.53134796·10⁻⁹ | 9.53134802·10⁻⁹ |

The gain is relative to the
stationary wave. The bounds
include the error of replacing
the true motion by the saved data.
The two sites are 0 and 8π on a
ring of length 16π. Both stay real
and positive through the observation.
All lengths on the ring exceed .01
over this whole interval.

## How we checked such a small effect

The [finite polynomial](shape.csv)
uses powers of exp(λt) and of
exp((Λ−λ)t)−1. Far in the past
the second variable can be far
from zero. After the leading
terms, every term we need to
bound there has an [extra factor
of exp(λt)](PLAN.md#resolve-the-small-motion-at-8π).
That decay keeps the errors below
the growing signal all the way up
to the observation. The estimate
uses the equation on the whole
ring. No instrument of fixed
absolute precision could resolve
the change arbitrarily far back.

The [saved reading](handoff.csv)
has error below 7.79·10⁻¹⁹ in the
[norm Y of this study](PLAN.md#predictions).
The characteristic errors are below
10⁻¹⁷. The last column stores the
velocity divided by eight, ready
for steps of length 1/8. The bound
applies at this instant. A longer
calculation must propagate it.

## Checks

Both [generation](midpoint.py) and
[independent verification](check.py)
passed every forecast. They used
[402](../402-branch/) and
[427](../427-drift/) for the starting
fields and [429](../429-weights/)
for parts of the computations.
The checker audited all 25,593
higher coefficients and 385 pairs
at the cut.

From the project root use
`python3 -B experiments/440-midpoint/check.py --details`
for the residuals and both readings.
