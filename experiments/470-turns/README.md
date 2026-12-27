# 470 · A prime and an even count can look almost identical

**433,494,437 is prime. 434,840,706 is even.** At one
specified time the brightness pictures for those two
counts can differ by less than 3×10⁻¹⁹ at **every**
position on the ring. Both counts can then give the
same reported picture with errors of 1.5×10⁻¹⁹.

This uses [the damped wave and golden clock](../457-nodes/).
We measure brightness after removing the common damping.
Both launches start with every arrow of length one and
the same inward push. We allow a small, different ripple
in the starting angles at each count.

## Why the pictures get so close

We chose counts that nearly return at the observation
time. Then we added 1,346,269 turns, itself a Fibonacci
number with a close return. Since the offset is odd,
adding it to an odd prime always gives an even number.

The [construction from 465](../465-twins/) makes the
arriving waves differ in phase by nearly the same amount
at each position. On half the ring we reverse which wave
is ahead. Brightness is almost insensitive to this change.
The two pictures still differ slightly in height.

For the example above, evenly wound launches give a
brightness gap of about 1.096×10⁻¹². The added angles
stay below .00184 radian and reduce the gap by a factor
of at least 3.8 million. The smaller count stays brighter
everywhere. The close agreement matters when readings
have limited precision.

## Four prime examples

The [20 pairs](tests.csv) included these four with a
prime starting count. The [comparison](controls.csv)
divides the lower bound on the evenly wound gap by the
upper bound on the gap after adding the ripples. We
round down.

| Prime count | Even count | Minimum reduction factor |
| ---: | ---: | ---: |
| 370,248,451 | 371,594,720 | 2,282,718 |
| 433,494,437 | 434,840,706 | 3,822,454 |
| 2,971,215,073 | 2,972,561,342 | 1,219,352,437 |
| 6,643,838,879 | 6,645,185,148 | 13,587,594,729 |

The same construction works for the composite starting
counts. The mechanism depends on timing and the allowed
ripple shapes. These examples limit what a single noisy
brightness frame can tell us about primality. They leave
open other times, extra frames and more restricted
families of launches.

## How general is this?

For a count n near the prescribed return, the [proof](PLAN.md)
bounds the whole gap above by 18×1,346,269/n³. As n
grows the construction uses more allowed ripple frequencies.
There are infinitely many eligible primes by
[Matomäki's theorem on prime multiples of an irrational
number, Theorem 1, p. 267](https://users.utu.fi/ksmato/wp-content/uploads/sites/1432/2025/04/alphapmod1.pdf#page=1).
The four examples were checked separately by ordinary
divisibility tests and a prime sieve.

With the specific error budget 1/(8N²) from 461, using
the larger count for N, the bounds permit a shared picture
for 17 of the 20 pairs, including all four prime examples.
They exclude it for two of these constructions. One
pair remains unresolved at this budget, 87,403,803 and
88,750,072.

The first run stopped before scoring because a check
used F₂₈ in place of F₂₉. It now takes F₂₉ from the
recurrence as specified in the plan. The forecasts and
error bounds stayed unchanged. Both independent programs
then agreed on every row and all forecasts passed.

To replay from the project root use

    python run.py 470
    python -B experiments/470-turns/check.py --details
