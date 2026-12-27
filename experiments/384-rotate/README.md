# 384 · How accurately must a rotation be centered?

**One centered reading can tell three turns
from four. A different one can tell +1
from −1.** This requires access to the
phase of the wave. Brightness alone gives
the same image for the two signs.

For an unknown signed count between −M
and M, the centered device needs exactly
⌈log₂(2M+1)⌉ binary readings to be certain.
An offset in the rotation axis changes the
problem. With any positive allowed offset,
no finite number guarantees zero errors
on all the permitted waves.

## What is being measured?

Start with the [steady clouds of 361](../361-disks/).
Compare the entire field with a copy rotated
by angle θ. Introduce a known phase shift β
in the comparison. Each reading gives either
+1 or −1. We assume equal gains and exact
settings. The settings can change after each
answer. The cloud and the rotation axis stay
fixed.

When centered, the average answer is
cos(mθ−β), where m is the signed turn count.
An average of +1 or −1 makes the outcome
certain. Turn the copy by half a lap, with
no phase shift. Even counts return +1 and
odd counts return −1. For the signs of one
turn, set both θ and β to a quarter lap.

Rotation interferometers for angular modes
have a precedent in [Leach and colleagues
(2002)](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.88.257901).
Our [measurement model](PLAN.md#model-and-forecasts)
specifies the probabilities of two outcomes.
We count independent readings. We assume
access to the full coherent comparison and
give no hardware or preparation cost.

That distinction matters for [375](../375-sharp/).
There each photon supplies its location in
the cloud. The worst number of such photons
needed to tell three turns from four can
grow exponentially with cloud size. Most
photons can land far from the center where
the two brightness profiles agree. Here
the phase change on rotation extends across
the cloud, so the comparison can use light
far from the center.

## Reading a negative count

Suppose −4≤m≤4 and the rotation is centered.
Build the remainder r one binary digit at
a time, starting with r=0. At each step set
β=rθ. Add the indicated value only on a
minus answer. For m=−3 this gives

| Rotation θ | Phase β | Answer | Add on minus | New r |
| --- | --- | ---: | ---: | ---: |
| π | 0 | −1 | 1 | 1 |
| π/2 | π/2 | +1 | 2 | 1 |
| π/4 | π/4 | −1 | 4 | 5 |
| π/8 | 5π/8 | −1 | 8 | 13 |

The only allowed count with remainder 13
on division by 16 is 13−16=−3. These
four answers always suffice for this range.
Three binary answers could give at most
eight different results for nine counts.

## What a misplaced axis costs

Measure lengths in units of 1/√K, with K
the known bound on the coefficient in the
wave equation. Let D be the allowed offset
in these units. Rotating about a parallel
axis at distance d≤D also shifts the field
by 2d times the absolute sine of half the
angle. The [agreement of shifted copies](PLAN.md#the-correlation-of-a-shifted-copy)
multiplies the average answer. It can
reduce the contrast between opposite signs.

For small D the probability of a wrong
parity is at most D²/2. The corresponding
bound for the sign of one turn is D²/4.
At D=1/8 that gives error below 1% from
one reading in either comparison.

For **D≥1** and allowed error ε from just
above zero through 1/4, the fewest readings
for the whole signed range lie between two
fixed positive multiples of

    log(2M) + D² log(1/ε).

The [upper bound](PLAN.md#a-finite-menu-chosen-without-feedback)
uses random small rotations with either
zero or a quarter lap of phase shift. The
angles are small enough to keep good
contrast. The signs for nearby counts can
be hard to distinguish because their phases
also stay close. Only two counts can be at
any given distance from the true one. This
keeps the large offset cost separate from
the cost of searching more counts. The
simple rule scores all 2M+1 candidates at
each reading. The computation can be large.

The [lower bound](PLAN.md#a-bound-even-if-the-next-setting-uses-the-answers)
allows feedback. It uses the limited number
of answer strings and an explicit pair of
clouds with opposite turns. Here are the
[bounds](budgets.csv) at 99% accuracy.

| D | Best single reading on the known pair | Necessary to sufficient readings for that pair | Necessary to sufficient readings for all counts from −4 to 4 |
| ---: | ---: | ---: | ---: |
| 1/16 | 99.98% | 1 | 4 |
| 1 | 95.48% | 2 to 5 | 4 to 996 |
| 4 | 72.26% | 15 to 36 | 15 to 12,947 |
| 8 | 61.80% | 57 to 137 | 57 to 51,788 |
| 128 | 50.75% | 14,269 to 34,575 | 14,269 to 13,257,684 |

At D=1/16 the single-reading score proves
one suffices for the pair. This sharpens
the saved upper bound of two from a general
rule for repeated readings. The bounds for the full
range can be far apart. At small D we can
[repeat the early binary digits](PLAN.md#the-centered-sorter-and-a-small-offset)
for greater accuracy. The exact growth
law when D shrinks, M grows and ε is much
smaller than D² remains open.

## Reproduce

Run both commands from the project root.

```sh
python run.py 384
python -B experiments/384-rotate/check.py --details
```

The [driver](rotate.py) and [independent
check](check.py) use standard Python. They
checked all signed counts in 128 centered
ranges, 25 [optimal angles](angles.csv)
for the known pair and 225 [reading budgets](budgets.csv).
All forecasts passed. These are formula
checks with exact arithmetic and bounded
rounding. The claims for arbitrary waves
use the [proof](PLAN.md).

In both tables j means D=2^j. The angle
table stores bounds in trillionths, with
u=sin²(θ/2) and H the squared separation
of the plus probabilities. The budgets use
r=1/ε. The [column definitions](PLAN.md#reading-budgets)
separate the two necessary costs, the
continuous and finite menus and the
binary digit rules.
