# 319 · The turns disappear, come back and disappear again

**All 18 tuned launches switched at least three times.**
At 2,048 turns we detected 13 changes. Looking only when
the ripples lined up showed a single change in every case.
Two grid simulations agreed on every reported switch.

Use the [critical push](../315-tipping/) of about 95.43%
of the traveling launch. As the average arrow grows, the
ripples around it shrink. They also keep getting a little
wider and narrower. At one instant the arrow tips can
surround zero, then miss it, then surround it again.
The starting picture repeats n times around the ring,
so the turns disappear and come back together.

## How often did we catch it?

We took 32 readings per fast cycle through time 8π.
The table gives the number of **detected changes** with
the midpoint of the critical push bounds from 315. Each
row includes a prime followed by three composites.

| Starting turns | Changes with frequent readings | Only when aligned |
| --- | ---: | ---: |
| 509, 510, 511, 512 | 3 each | 1 each |
| 1,021, 1,022, 1,023, 1,024 | 7 each | 1 each |
| 2,039, 2,040, 2,047, 2,048 | 13 each | 1 each |

For 2,048 the first zero-turn reading came at 10.37239.
The last reading showing all the turns came at 10.40691.
Using just 128 evenly spaced sites around the full ring
would miss the original turns altogether. Those sites
all land at the same place in a repeated cell.

We also changed the push a little either way at the three
prime counts. These six launches gave 3 to 15 changes.
At 2,039 the [average arrows](late.csv) at time 8π pointed
about 38° right of up, almost straight up, or about 38°
left of up in increasing order of push. The controls at
1,024 released from rest and with the full push pointed
nearly right and nearly left respectively. Time 8π is a
late sample. The simulations end there.

## One timing prediction missed

At 509 turns with the slightly weaker push, k=−1/4, the
predicted end of the switching window was 8.84616. Our
last accepted 509-turn reading came at 8.79368, about
0.05247 early. We had allowed 0.045. This miss remains
in the [results](windows.csv).

The [extrema](extrema.csv) show the role of our safety
margin. Compare the strength of the turning component with
the average arrow. The normalized difference g must beat
the combined size b of all other ripples by more than .001
to count n turns. At sample 5712, time 8.81374, we got

| Push adjustment k | g | b | Excess g−b | Decision |
| ---: | ---: | ---: | ---: | --- |
| −1/4 | .001344 | .001071 | .000273 | Undecided |
| +1/4 | .004420 | .001045 | .003375 | 509 turns |

Even in the first row the positive excess suffices to show
509 turns on both interpolated curves. This observation
comes **after scoring**. Counting it would place a reading
within 0.033 of the forecast. The safety rule deliberately
left it out. Why the two settings give different excesses
at the same time remains open. One possibility is that
a small rightward shift adds to one change of direction
and partly cancels the other.

## What the checks establish

The [driver](switches.py) separates free propagation from
the force at 16 sites per repeat. The [checker](check.py)
uses a different time integrator on the original equation
at 24 sites. The normalized gap and tail readings at 974
extrema differed by less than 0.00000027. The checker
confirmed all opposite decisions in the saved pairs.
This gives a lower bound on changes for continuous paths
between the interpolated sample curves. It cannot exclude
extra switches or prove a numerical error bound against
the continuous equation. The [asymptotic result](../315-tipping/PLAN.md#what-the-winding-actually-does)
still depends on a separate argument.

The original check for a positive growing coefficient
compared the replay with itself. We corrected this after
scoring. The two predicted times in each row give the
coefficient's magnitude. The saved angle error at 8π tells
which of the two opposite target directions the driver
used. The checker now uses both to recover the driver's
signed coefficient and compares its sign with the replay.
The saved tables and predictions are unchanged.

Run `python run.py 319` and
`python -B experiments/319-switches/check.py --details`.
The [planned comparisons](PLAN.md#predictions-and-rejection)
gave 174 hits, one miss and no unresolved comparisons.
Individual samples marked −1 in the extrema table are
undecided under the gap rule. They are excluded when
counting changes. Each pair in the windows table gives
the sample indices immediately before and after a detected
change among the accepted readings.
