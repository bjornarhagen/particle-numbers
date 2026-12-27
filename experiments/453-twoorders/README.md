# 453 · Two powers of one returning pulse

**15 and 23 give the same first
reading. The second one separates
them.** Both readings come from
one record of the pulse in
[450](../450-evolution/), with no
time derivative. This works in
the quadratic model where each
mode turns at the square of its
mode number.

## What happens at 15 and 23?

Start the pulse with equal weights
on modes −10 through 10 and scale
its peak to one. Use 800 ticks
during its return cycle. Scan a
separate frozen ring once during
that cycle. The ring makes an
unknown number of turns from 1
through 100 at a steady rate.

At each tick multiply the ring's
arrow by the fourth power of the
complex pulse reading. Average
these products. Repeat using the
eighth power, shifting the saved
pulse readings by half a cycle
and reversing their sign. The
shift lets us tell odd from even.

Take the first average's length
times 21⁴/8. Call it x. For y
use the second length times
21⁸/16, with a minus sign when
the two averages point in opposite
directions. For exact observations
the [results](tests.csv) include

| Turns | x | y | (x−1)³ | y−1 |
| ---: | ---: | ---: | ---: | ---: |
| 15 | 24 | 3,528 | 12,167 | 3,527 |
| 19 | 20 | 6,860 | 6,859 | 6,859 |
| 23 | 24 | 12,168 | 12,167 | 12,167 |
| 49 | 57 | 117,993 | 175,616 | 117,992 |

For **odd counts above one**, the
last two columns agree exactly on
primes. The [two square-sum
identities](PLAN.md#use-one-record-twice)
explain this. The first reading
sums the divisors of the count.
The second sums their cubes.
Subtract one from each reading.

* At 23, the only divisor left
  is 23. Both ways give 23³.
* At 15 the divisors left are
  3, 5 and 15. Cubing their sum
  gives a larger number than
  adding their cubes. There are
  extra products like 3 × 5 × 15.

At one, x is just one. For even
counts y is negative. Two gives
−7, while every larger even count
gives −71 or lower.

The same construction works for
any upper limit M² with M≥2.
Use modes −M through M, replace
21 by 2M+1 and take 8M² ticks.
Preparing the pulse, taking these
complex products and summing them
accurately all cost work. The
finite checks use exact frequency
coefficients for the averages.

## What happens if we lose two ticks?

Keep the full cycle but sample
it at 798 evenly spaced times.
All 100 answers stay right. One
important change is easy to miss.

| Turns | x | y at 800 ticks | y at 798 ticks |
| ---: | ---: | ---: | ---: |
| 2 | 3 | −7 | −23 |
| 4 | 3 | −71 | −71 |

Choosing either −10 or 10 in each
of eight places gives 256 terms
at frequency 800. With 798 ticks
they match a two-turn wave at every
sample. This changes y by −256/16.
Now two and four are closer.

Allow errors on each complex average
**before** multiplying by the scale
factors. With 800 ticks, any error
in each average strictly below
512/21⁸ is safe under the
[error-tolerant rule](PLAN.md#what-precision-suffices).
At equality, two and four can give
identical reports halfway between
their true values. The 798-tick
limit is just 384/21⁸ after adjusting
the rule, a **25% loss**.

Both limits require 27 bits in
the sense that 2⁻²⁷ works as a
bound on each error and 2⁻²⁶
can fail. This measures absolute
precision at the output. It says
nothing about rounding earlier
in the calculation.

## What if we discard the first average?

The effect reverses. Now it is
**one and two** that come closest
among pairs with different answers.
Their second lengths in y units go
from 1 and 7 to 1 and 23. A lookup
using only that length needs 30 bits
at 800 ticks but only 28 at 798.
That lookup uses a table of labels.

We also tried keeping both lengths
and ignoring the sign of y. At
zero error this passed every
[tested menu](controls.csv) through
1,024. The proof for arbitrary
limits still uses the sign.

Both programs agreed on 2,836 rows
and twelve controls. All forecasts
passed. The [driver](twoorders.py)
combines modes. The [checker](check.py)
uses divisor sums, counts the extra
terms and compares all opposite-label
pairs for the second length.

    python run.py 453
    python -B experiments/453-twoorders/check.py --details
