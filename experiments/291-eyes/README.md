# 291 · Can you see a prime in the arrows?

**You can see whether the number is odd. No finite set of points
can tell you for certain whether it is prime for all positive
numbers if each arrow has some measurement error.**

Make the arrows turn n times in one lap, at a steady rate.
Start with the first arrow pointing up. All have the same brightness.
Halfway round, an upward arrow means even and a downward arrow
means odd. One third of the way round, there are three possible
directions. They show the remainder after dividing n by three.

Try **19** and **49**. The first is prime and the second is 7 × 7.
The extra 30 turns add exactly 15, 10 and 6 full turns at the
three positions below. Even perfect readings agree.

| Position around the ring | Direction for 19 | Direction for 49 |
| --- | ---: | ---: |
| Halfway | 180° | 180° |
| One third | 120° | 120° |
| One fifth | 288° | 288° |

## What if the arrows never repeat exactly?

Put one sensor at the golden angle a=(3−√5)/2 turns and a second
at twice that angle. No two counts ever agree exactly at the first
sensor. An exact match would make a a fraction of whole numbers.

Yet **19 and 1,849** (43 × 43) differ by less than 0.8° at the first
sensor and 1.6° at the second. Each sensor could report the midpoint
and be off by less than 0.8° in either case. Even adding the three
earlier sensors would leave that ambiguity. The gap of 1,830 turns
is a multiple of 30.

The [planned tests](PLAN.md) allowed up to 11.25° error in each
direction. For every prime from 11 through 97 we looked for a
larger composite with overlapping readings. First we required
both numbers to be odd and at most 256 apart. Then we required
the same remainder on division by 30 and allowed a gap up to
4,096. **All 210 searches succeeded.** The [pairs](twins.csv)
include repeated gaps. The difference column is in turns.

| Sensor positions | First gap allowing a shared reading | What you can always tell, with no upper bound on n |
| --- | ---: | --- |
| 1/2 | 2 | Odd or even |
| 1/2, 1/3, 1/5 | 30 | Remainder on division by 30 |
| a | 8 | No nonconstant label |
| a, 2a | 21 | No nonconstant label |
| a, a+1/2 | 8 | Odd or even |

The last two rows have equally many [overlapping gaps](views.csv)
through 4,096. Their answers differ. For a, 2a, gaps of 21 and 34
can both fool the sensors. A guaranteed label must repeat across
both gaps. By stepping forward and backward you can make a net
step of one since 13 × 21 − 8 × 34 = 1. For a, a+1/2 you can
compare the two arrows directly. They point the same way or
opposite ways according to parity.

The [proof](PLAN.md#which-questions-have-guaranteed-answers) gives
the general rule. Take the greatest common divisor of all the gaps
that allow a shared reading. Only the remainder on division by that
number can matter for guaranteed labels. Even choosing another
position after every reading cannot certify a prime in finitely
many steps. Some larger composite can give exactly the same reports.
This concerns certainty under allowed errors. No human observers
were tested.

## What changes if the number is small?

Suppose n is between 1 and 64. Look at 1/4, 1/16 and 1/64 of
the way round. The first arrow gives the remainder on division
by four. Use that to remove the known part of the next arrow's
turn. Read another digit in base four and repeat once. Three
arrows now identify the whole count. You can look up its prime
label or calculate it.

This works even with 44.8° error per arrow. At 45° the possible
readings for **every neighboring pair** touch. The
[12 range checks](bounds.csv) include what happens when you
add one more count. At 65 the three readings repeat those for
one. Both happen to be nonprime.

That accuracy assumes exact sensor locations. A placement error
of one degree can turn the measured arrow by 64° at n=64.
Drawing the wave also requires fitting n turns into the circle.
If you have the number already, checking divisibility by small
integers through its square root needs no drawing. A complete
continuous trace, a device that measures the phase slope or
a specially prepared interference pattern supplies other information.

Run `python run.py 291` and
`python -B experiments/291-eyes/check.py --details`. The
[driver](eyes.py) bounds angles by fractions. The independent
[check](check.py) compares integer squares and verifies the prime labels.
