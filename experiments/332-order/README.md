# 332 · Which wave has more turns?

**Two steady waves can be compared without finding
either count.** A single weighted reading gives +1
when the first wave makes more turns, −1 when the
second does, and zero for a tie. Both starting angles
can be unknown. The weights depend only on a bound
N for the difference in counts.

For example, suppose the counts differ by at most
three. At each point measure the direction of the
first arrow relative to the second. Look at the
change in this relative direction over an eighth of
a lap and over three eighths. Take the sine of each
change. Multiply the first by (√2+1)/2, the second
by (√2−1)/2 and add. The same two weights compare
7 with 5, 100 with 103 or two equal counts.

## What does one reading cost?

Multiplying one wave by the complex conjugate of the
other produces a wave with the difference in counts.
An ideal [sorter](../311-sorter/) can compare the
power turning in each direction. To route all that
power it needs N independent modes per direction
for the promised range. This assumes we can form
the relative wave first.

For the weighted camera, every measured product can
have a separate error. Say tie from −1/2 through +1/2.
The total weight W determines how much error we can
allow. Each error must stay **strictly below 1/(2W)**
in units of the sine reading. Even the worst errors
then add to less than half the gap.

| Largest difference N | Separations | Total weight W | Error limit, rounded |
| ---: | ---: | ---: | ---: |
| 3 | 2 | 1.414 | 0.35355 |
| 7 | 4 | 1.848 | 0.27060 |
| 31 | 16 | 2.728 | 0.18330 |
| 127 | 64 | 3.610 | 0.13850 |
| 511 | 256 | 4.493 | 0.11129 |

The [proof](PLAN.md) gives the weights for every N
and shows they are optimal among fixed real weighted
sums of products with ordered thresholds. Total weight
grows as (2/π) log N to leading order. Placement gets
harder too. On this design a separation error below
1/(2NW) radians suffices. Moving individual separations
by 3/(4NW) in the tested directions spoiled the answer
at every tested N from 2 up.

## What if we take independent shots?

Choose a separation at random with probability proportional
to its weight. An ideal detector fires one of two outputs,
+1 or −1, with mean equal to the sine reading. Repeat
independently and multiply the average by W. For K shots
the largest root mean square error is exactly W/√K.
No unbiased linear estimate with its settings chosen
before the readings can lower this worst-case error.

At N=511 the success probabilities varied substantially.
The following results use the exact binary shot law.

| Shots | Equal counts | Different counts |
| ---: | ---: | ---: |
| 9 | 49.22% | 51.10% |
| 49 | 60.84% | 76.54% |
| 225 | 91.72% | 94.94% |
| 961 | 99.94% | 99.98% |

These numbers describe a statistical model. The bound
on worst-case product errors above is a separate test.
Neither result gives a minimum cost for every possible
detector.

## When three looks smaller than two

For uneven turning, average each comparison over starting
positions. If each input stays within less than 15° of
its own steady phase everywhere, both the camera and
sorter give the right answer throughout the promised
range. A larger distortion can reverse the result.

Make the first wave turn once at a steady rate and add
two extra turns entirely inside the first eighth of
the lap. Make the second turn twice at a steady rate.
Both waves always turn forward. For seven eighths of
the lap the first falls behind the second. The relative
wave has 49/64 of its power in the mode turning once
backwards. Both detectors report **two beats three**.

### Why five predictions missed

We predicted the camera would still report the wrong
order with the two extra turns spread over a quarter
lap. At N=3 it did. At N=7, 15, 31, 63 and 127 it
reported a tie instead. All five misses concern this
same distorted input.

Here is a **retrospective explanation**. Write p_l for
the fraction of power in mode l. The relative wave turns
at rate 7 for the first quarter and −1 thereafter.
Integrating the two pieces against each mode gives

    p₋₁=9/16,    p₇=1/16,
    p₀=p₆=32/(49π²),    p₁=p₅=4/(9π²).

For example with j=l+1 between 1 and 7 the power is
64 sin²(πj/4) / [π² j² (8−j)²]. At N=3 the camera
reads mode 7 exactly like −1. Substitution in the
two-separation formula gives −5/8−√2/16, about −0.713.

For **every N≥7** all six listed modes contribute with
their correct signs. Each other mode contributes at most
its own power in magnitude. Even counting all unlisted
power against the first wave gives a score at least

    −1+p₀+2(p₁+p₅+p₆+p₇)
    = −7/8 + (96/49+16/9)/π² > −1/2.

The score is at most 1−2p₋₁=−1/8. So the tie is forced
for every one of those cameras, and for the full sorter.

## Replay

Run `python run.py 332` or
`python -B experiments/332-order/check.py --details`.
The two calculations agreed on [19 ranges](weights.csv),
[76 shot cases](errors.csv) and [30 distorted waves](distortion.csv).
Columns ending in 6 give nearest millionths, rounding
an exact halfway value upward. All planned tests apart
from the five quarter-lap predictions passed.
