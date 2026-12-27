# 484 · Count the swings and measure the last peak

**A fading wave can supply its own estimate of elapsed
time.** We can recover the starting count by watching
the brightness at three sites. The cameras need no
timestamps and can stop on different swings.

We assume at least a million turns on [457's damped
ring](../457-nodes/), with the same initial push and
smooth angle errors. Each camera watches continuously
from launch. Use raw squared lengths throughout.

## What the cameras do

1. Space the three sites a third of a lap apart.
   At each, wait for brightness to fall to .1.
2. Wait for .3 and back to .1. This is one return.
   Keep the highest brightness between those two
   events. Repeat until that maximum is below .5.
3. At each site take the number j of completed
   returns and the final maximum H. Calculate

       2.5 × jπ / (−2 log H).

   Use the natural log. Average the three results
   and round.

The two levels prevent small bumps from registering
as extra returns. Near a peak, damping leaves the
brightness close to exp(−t/2). Reversing that formula
gives the elapsed time. More starting turns mean
more swings during this wait.

## Try 1,485,164 turns

Add .6 sin θ radians to the starting angle, with θ
measured around the ring from the first camera.
Here is one [example](tests.csv) before rounding.

| Reading | Returns | Turn estimate |
| --- | ---: | ---: |
| First site | 262,145 | 1,485,164.569718 |
| Second and third sites | 262,144 each | 1,485,163.715140 each |
| Three-site mean | | 1,485,163.999999 |

The first camera alone would be one high. The
local rate changes with the extra angle. Averaging
across three sites [bounds that change](PLAN.md#recovering-the-local-slope)
even when the cameras stop on different swings.

Counting returns alone also loses information.
In a [control](controls.csv), 1,485,162 and
1,485,163 turns both gave 262,144 returns at all
three sites. The heights separated them.

## What it costs

After m returns allow raw brightness error up to
.0001/(m+1). Use the tighter budget from the instant
each return ends. At 262,144 returns that is about
3.8 × 10⁻¹⁰. We allow .005 in position error measured
along the ring.

Compared with [using the first return](../482-height/)
we watch many more swings. Doubling a large count
now calls for about twice the brightness precision.
With [larger errors of this same order](PLAN.md#precision-limit),
even two whole brightness histories can agree
after a change of clock rate.

## Checks

Both calculations agreed on 75 synthetic cases
and five pairs. The maxima fit the true wave within
the error budget. The proof rules out earlier stops
so the programs can skip directly to the last two
candidate swings. All forecasts passed. Eighteen
cases had different stopping indices across sites.
All three-site counts were correct. The first site
alone missed 30.

    python run.py 484
    python -B experiments/484-pace/check.py --details
