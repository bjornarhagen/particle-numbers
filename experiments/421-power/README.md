# 421 · One lamp with no frequency channels

**One more convolution** lets the lamp
give the prime answer without reading
each frequency separately. We can
use one fixed threshold for every
allowed speed change. Reading the
total brightness one step earlier
can give exactly the same number for
4 and 23.

## What happens to the light?

Use the [four-square filter of 418](../418-polynomial/).
The unknown wave makes a whole number
of turns around a ring. It can speed
up or slow down by as much as one turn
per lap and must keep turning forward.
Its starting angle is unknown.

For a steady 19, the filter keeps
the whole wave. For a steady 49, it
cuts the amplitude by at least half.
Uneven turning spreads some of the
power to nearby frequencies. At four
turns this can send a lot of power
to 3 and 5. Both get through at full
strength.

Let W be the mean brightness after
filtering. Use counts 1 through 100
and the higher peak from 418. We
get these [readings](lamps.csv),
rounded to three decimals.

| Change of speed | W at 4 | W at 23 | Nonprime brighter than prime, pairs |
| --- | ---: | ---: | ---: |
| Smooth change from 411 | .380 | .802 | 0 |
| Triangular change of phase | .644 | .444 | 174 |

For the second row, speed up by one
for half the lap and slow down by one
for the other half. The abrupt corners
describe a limit. Smooth them a little
and four is still brighter than 23.
Reduce the common speed change towards
zero and the ordering reverses. At
some intermediate strength, **the
readings match exactly**. No decision
from that one number can always work.
The [proof](PLAN.md#why-w-alone-can-fail)
applies to either filter whenever both
counts are in the range.

## The extra step

1. Take two copies of the filtered wave.
2. At each shift x, multiply the wave
   at y by the wave at x−y. Average
   these complex products over all y.
3. Take the squared magnitude at each
   shift and average those powers.
   Call the result Q. Report prime
   exactly when **Q exceeds .154**.

Convolving the wave with itself this
way squares each frequency amplitude.
Taking the final mean power therefore
sums the squares of the original
frequency powers. For example a power
of .5 contributes .25. Split it equally
between two frequencies and the two
contributions add to only .125.

The prime signal keeps enough power
in one place. A nonprime can spread
power into prime frequencies, but each
gets a limited share. The [bounds](PLAN.md#a-uniform-margin-at-q)
give Q above .1625 on primes and
below .146 on nonprimes. They include
all the frequencies represented by
the samples, even above 100.

For the same 100 counts and filter,
here are Q readings rounded to five
decimals.

| Change | At 19 | At 49 | Smallest on primes | Largest on nonprimes |
| --- | ---: | ---: | ---: | ---: |
| Smooth | .62469 | .00018 | .62430 | .05189 |
| Triangular limit | .16944 | .00304 | .16514 | .13543 |

Those small readings at 49 count as
dark by the threshold. They are positive.

## What does the instrument cost?

Both designs use 400 samples for the
largest example. The extra convolution
uses 400 products for each of 400 shifts.
Here are the [direct complex product
counts](margins.csv).

| Stage | Peak one | Peak about 7.77 |
| --- | ---: | ---: |
| Prepare reference | 800 | 800 |
| Filter | 9,120,000 | 3,360,000 |
| Extra convolution | 160,000 | 160,000 |
| Total | 9,280,800 | 3,520,800 |

Add the [other operations](PLAN.md#how-much-work),
including 400 squared magnitudes and
their mean. We assume classical waves
that can be copied and multiplied.
The old final bank took only 40,000
products. Used on the raw wave it
already identifies the count, which
is often an easier way to get the answer.

For the two columns the [precision
budget](PLAN.md#precision-at-each-stage)
uses 24 and 21 bits respectively,
four more than in 418. At b bits
allow error 2⁻ᵇ at each stored reference
site and the same root mean square
error added in each whole filter
update. Position errors up to 2⁻²¹
laps are also allowed at this size.
Allow a further 1/1024 root mean
square error on the extra convolution
and 1/1024 absolute error on Q.
These sufficient budgets leave the
precision of each arithmetic operation
open.

## Checks

The [driver](power.py) and [independent
replay](check.py) agreed on 916 distorted
inputs and eight budgets. All 1,620
checks passed. Both programs calculate
the predicted results from the frequency
components. The physical design above
uses the waves directly.

From the project root use standard Python.

```sh
python run.py 421
python -B experiments/421-power/check.py --details
```
