# 305 · Can watching a movie reveal a prime?

**No fixed viewing budget gives better than even odds by a
fixed amount for every number in these movies.** You can mix
arrows from many places and times into each reading. You can
choose when to look next, based on what you saw and a coin
toss. The result assumes independent uniform measurement errors
of fixed positive width.

## Try three times on the clock

Use a pure wave with n turns around the ring. In the quadratic
model of [27](../27-revivals/) the arrow at the origin turns
clockwise n² times in one cycle.

1. Look after a quarter cycle. At even n the arrow points
   the way it started. At odd n it points a quarter turn
   clockwise. Continue if the report is closer to the second
   direction. Otherwise say no.
2. Toss a fair coin. Look at a third or a fifth of a cycle
   after launch. Use a replay if the chosen time has passed.
   If the arrow is too close to its starting direction, say
   no. The cutoffs are 1/6 and 1/10 of a turn respectively.
   Otherwise say yes.

This screens for divisibility by small numbers. At an error
allowance of 1/16 turn the answer is always yes at primes
above five. It is also always yes for 49, 77, 91, 119 and 121.

| Uniform error up to | Chance of yes for 19 | Chance of yes for 49 |
| --- | ---: | ---: |
| 1/16 turn | 100% | 100% |
| 1/8 turn | 95% | 95% |
| 3/16 turn | 77/108 | 77/108 |

The two squares 19² and 49² differ by 2,040, divisible by
four, three and five. No reading in the procedure can tell
the inputs apart. The [probabilities](decisions.csv) repeat
every 30 counts. A single measurement with 30 specially
weighted points can reproduce each probability. We calculated
those weights from the probabilities themselves.

## What if the turning speed is only approximately quadratic?

In [the finite radius model](../297-square/) the rate eventually
grows almost linearly in n. At the quarter-cycle observation we
compared it with this simpler law.

| Radius | What the simpler law tells us | First n with error at most 1/64 turn from then on |
| ---: | --- | ---: |
| 1/2 | Remainder on division by four | 2 |
| 1 | Odd or even | 16 |
| 2 | Same direction for all counts | 128 |

These errors are from changing the rate law. With another 1/64
turn of instrument error the first two rows still give the
indicated labels. At radius two, the report of zero turns can
fit every n from 128 up. The [checks](phases.csv) ran through
256. The formula gives the result for larger counts.

## Why a different strategy cannot guarantee 51%

Take the fraction of trials on which any given strategy says
yes. Under [the assumptions](PLAN.md#the-class-of-measurements)
one fixed weighted reading can approximate this probability
to any chosen accuracy, uniformly over n. This reading may
require very complicated weights. If the strategy were at
least 51% accurate at every number, approximating the yes
probability to within half a percentage point would give
a guaranteed threshold decision.

The [proof](PLAN.md#why-no-such-margin-separates-primes)
extends the [fixed camera result](../300-aperture/) to the
phases n and n² together. Any binary label with that guarantee
would have to repeat in a cycle except on a set of zero density
both among all numbers and among primes. The argument uses
[Rhin's theorem](https://doi.org/10.4064/aa-23-3-217-248)
on polynomial sequences at primes. A cycle that includes a
prime also includes a positive fraction of all numbers that
are composite. Those mistakes cannot all fit among the exceptions.

This also excludes an average cost bounded by the same number
for every input. The [increasing budget](../296-look/) and
the [picture prepared for each n](../292-chords/) have different
assumptions. The result concerns these specified observations
of one pure mode.

Run `python run.py 305` and
`python -B experiments/305-movies/check.py --details`.
All predictions passed. The [driver](movies.py) measures
interval lengths and the [checker](check.py) independently
counts equal subdivisions. Both evaluate exact probabilities.
