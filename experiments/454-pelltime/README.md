# 454 · A half turn rescues the Pell clock

**Pell numbers are the exception.** Start at 0 and 1 and
repeatedly take h times the last number plus the one before it.
The two-look angle rule of [451](../451-fibclock/) can recognize
every one of these lists, for positive integer h, with a single
exception at h=2. That list starts 1, 2, 5, 12, 29, 70.

To recover this one, turn the **first** reading halfway around.
Now two different clock settings work. The [proof](PLAN.md)
also shows these are the only settings in the comparison family.

## What went wrong at five?

At radius one, compare the clockwise rotating wave at one point
to a standard arrow turning counterclockwise twice per scaled
cycle. Start aligned. Take two readings. Measure how far each
points from right, going the shorter way around. Say yes if
the first distance is less than a fixed multiple of the second.

Keep the second reading at half a cycle. For a hidden count n,
the arrow has then made √(n²+1) relative turns. The leftover
distance is √(n²+1)−n. For Pell, try the first reading at
(√2−1)/2 cycles.

| Count | On list? | First distance in turns | Second distance in turns |
| ---: | --- | ---: | ---: |
| 5 | Yes | about .112 | about .099 |
| 7 | No | about .071 | about .071 |

At seven the distances are exactly equal. Any multiplier
large enough to accept five also accepts seven. The [unshifted
tests](tests.csv) through 65,536 reported 13 positives, the right
total, but missed six terms and substituted six outsiders.
The other seven lists all passed. The proof excludes **every**
first time and positive fixed multiplier for unshifted Pell.

## Why looking the opposite way works

On the Pell list the number and its predecessor add to an odd
number. A half-turn offset makes the first comparison sensitive
to that parity. Some close outsiders have the wrong parity and
are now much farther away. The [integer gap](PLAN.md#how-a-half-turn-rescues-pell)
increases from two to seven.

Start a known one-turn wave together with a counterclockwise
clock at the indicated speed. At their first meeting take the
first reading X on the unknown wave. As before the second
reading V is at half a cycle. In both cases use the distance
of X from **left** and V from **right**.

| Meeting clock speed | First time in scaled cycles | Multiplier |
| ---: | ---: | ---: |
| 6 | (2−√2)/4 | 1 |
| 2 | √2/4 | 4/3 |

Each choice got all 65,536 labels right. At speed 6 a single
comparison of the summed brightness works too. For unit arrows
X,V **before** the half turn, report Pell when

    |1+X|² + |1+V|² < 4.

At speed 2 this same brightness test singles out the even
indices 2, 12, 70, 408, … . The full list needs a different
multiplier. Neither design gives a free clock. We need the
known reference, rates, launch alignment and both readings.
Rounding the first times to .1465 and .3535 missed eight and
seven Pell counts respectively. Both added 68 extra counts.

## The failed run was an exact tie

The first driver stopped on the control without the half
turn. We had handled a tie at one, but **the entire chain**
1, 7, 41, 239, 1,393, 8,119, 47,321, … ties. These counts
also share a clock in [345](../345-unitclock/). Write
L=√(n²+1). On the chain L=r√2 for an integer r.

At speed 6 put s=(2−√2)/2. Then sL=L−r, so the two unshifted
readings coincide. Conversely a tie needs (s−1)L or (s+1)L
integer. The latter is impossible since (s+1)² is irrational
and L² is an integer. The former says exactly L=r√2. At
speed 2 neither (s±4/3)² is rational. The shifted first
distance at the same chain is exactly half a turn there.

The first attempt produced no tables. We added exact integer
tests for the whole family to both programs. We kept the
precision guards and the [frozen predictions](PLAN.md#tests-before-scoring).
Both routes agreed on all eight lists and 18 [control ranges](controls.csv).

## Why all eight angular predictions missed at speed 6

The tightest reading at each tested Pell endpoint was the
latest **even-index** Pell number. We predicted the latest
odd one. The timing predictions all passed.

The sign of the approximation error alternates. The minus
sign in s=(1−α)/2, with α=√2−1, makes the drift add to
that error on even indices and oppose it on odd ones.
Consequently the first distance divided by the second tends
to about .646 on even indices and .061 on odd indices.
Relative to the cutoff one, the odd terms have about 2.66
times the room.

The actual angular margin also shrinks like 1/n. Consecutive
Pell counts grow by a factor approaching 2.41. The extra
room wins. For timing, the margin shrinks like 1/n² and the
growth factor is squared, so the extra room loses.

At speed 2 the predicted rival counts 53, 309, 1,801 and
10,497 won at the four even-index endpoints. Each belongs to
the chain with integer gap seven. All remaining forecasts passed.

The columns A,T store the smallest independent errors reaching
a tie, in turns and scaled cycles respectively, rounded down in
units of 10⁻¹⁵. The columns nA,nT give the corresponding counts.
Use one error type at a time. To rerun, use the project root.

    python run.py 454
    python -B experiments/454-pelltime/check.py --details
