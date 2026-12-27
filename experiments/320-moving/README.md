# 320 · A narrow time interval with a new set of answers

**Pick any integer from −1 up, including a million.**
In every sufficiently late cycle there is a short time
interval where all these windings are possible. A turn
count of −2 is impossible there. We prove this for two
intervals in each such cycle, just before two boundaries in
[316](../316-boundary/).

The [fixed timing map](../316-boundary/) never gives
this set of answers. The difference is when we look.

* Choose one offset within the cycle and keep using it.
  Eventually the map gives the exact range at that offset.
* Move the observation time a little on each cycle.
  You can follow an interval where the new rule applies.
  The interval gets shorter and closer to the boundary.
  Its width eventually becomes much smaller than its
  distance from the boundary.

## What stays fixed?

Start with all arrows pointing right on a ring of length
8π. Use the same initial vertical speeds as [293](../293-forecast/),

    2 sin(x/4) + sin(x/2) + P_x(x).

Leave any fixed finite number of low frequencies unchanged,
including the first two. Allow a smooth periodic real P
with no cap on its peak. Choose the observation time first.
Then use any sufficiently small positive ceiling on the cube
root of the mean of |P|³, at most 2⁻⁴². The ceiling may
depend on the time.

**Each answer can use a different launch.** Every one of
these launches eventually keeps −1 continuously. A launch
can also have a zero at the selected time, leaving winding
undefined. The results below give all the defined counts.

## Where are the intervals?

At time T read θ=(2π+T)/4 modulo 2π. The boundaries of
the fixed map use two angles a,b. Our new bounds in
radians are

    1.3651248 < a < 1.3651256
    2.4966445 < b < 2.4966453

Use T★ for the exact boundary time in the chosen cycle.
For example θ=b means a time about 3.703394 into a cycle
of length 8π. At that **exact** boundary every integer
is possible. The new interval ends slightly earlier.

| Angle at T★ | Which side | Possible counts throughout a selected interval |
| --- | --- | --- |
| a or b | Before T★ | Every integer ≥−1 |
| a+π or b+π | After T★ | Every integer |
| a+π or b+π | After T★, in a different interval | Every integer ≤−1 |

Each width divided by exp(−T★/4) tends to a positive
constant. Our lower bounds on that constant exceed 0.575
at a, 0.226 at b and 0.266 for each partner interval.
The distance from the boundary decays more slowly,
roughly like exp(−0.159T★).

These are existence results. We give no starting cycle,
classification of the full transition or recipe for
locating these intervals by rounded clock readings.
The [proof](PLAN.md) defines the intervals using exact
quantities from the original wave. A fixed rounding error
can hide any of them at late times.

## Why can we add turns in only one direction?

Walk around the ring and follow the tips of the arrows.
Two narrow pulses approaching a crossing can change both
its height and its horizontal direction. In the intervals
just before the boundaries at a and b, the tip can move
left above zero near the first crossing. Below zero it
must go right there. This gives a counterclockwise loop.
At the second crossing the two rules reverse together,
allowing the same orientation. Repeat the loop to add
any finite number of turns to −1.

The [calculation](roots.csv) checks which side of zero
allows the change in direction. A signed integral L
records how the original wave bends the incoming pulse.

| Root | Lower bound for L | Upper bound for L | Where the reversal can occur near the first crossing |
| --- | ---: | ---: | --- |
| a | −3.395704 | −3.393397 | Above |
| b | −2.131870 | −2.129566 | Above |

The proof allowed a second outcome, all integers ≤+1.
Neither L landed in the range that would give it. Tests
with artificial values on either side check the rule.
Whether such a set can occur elsewhere remains open.

## One prediction missed

We predicted 146 of the 402 pairs in [306](../306-pair/)
would have opposite signs of their two incoming integrals.
The actual count is **145**. The angles i/128 strictly
between a and b have indices 175 through 319 inclusive.
All other pairs on the grid have matching signs. The old
count of 137 depended on the clearance needed in the
earlier proof. The sharper bounds settle all 402 pairs.

The estimate used the centers of the loose intervals in
[299](../299-transient/rays.csv). At index 320 the interval
ran from −0.080077 to +0.057244. Its center was negative.
We now know 320/128=2.5 lies beyond b, where the first
integral is positive. After scoring, the checker still
compares with 146. We changed it to require and report
that single rejection and the exact range of indices.

## Check the calculation

Run `python run.py 320` and
`python -B experiments/320-moving/check.py --details`.
Both programs integrate the saved polynomial pieces through
time 72 from [156](../156-persist/), [168](../168-scale/)
and [316](../316-boundary/). They use [312](../312-regions/)
to control the slopes at the roots and 316 to bound the
remaining tail. See the [trajectory replay instructions](../316-boundary/#how-we-verified-the-displacement).

In the roots table the suffixes 9 and 6 mean billionths
and millionths. The [interval table](windows.csv) gives
exact fractions for the parameter h, a lower bound on the
range of the quadratic coefficient and the corresponding
lower bound for the width constant. The existence and
exclusion arguments for the wave use the proof.
