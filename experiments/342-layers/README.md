# 342 · Can extra waves shorten the wait for a product?

**Yes, if we can keep the clocks in step.** For two
counts up to 256, the [previous comparison](../338-product/)
needed integer radius 65,535 even with a common
adjustment. Using 64 pairs of movies brings this down
to **1,808**. Running them in parallel takes less
than a six-hundredth of the time in the original
equation. Some of the new waves make 32,768 turns.

## Why add even faster waves?

For 2 × 3 we used two waves with 5 and −1 turns.
One adds the input directions at every place. The
other subtracts them. At the top of the ring, measure
how far the first gets ahead in a quarter cycle.
If the spin rates are the squares of the counts, the
first gains six turns. At finite radius it falls short.

Try a second pair. Double both turn counts to 10 and
−2. Use a quarter of the time. The ideal answer is
still six turns. The first correction to that answer
is now **four times as large**.

Take four thirds of the first result and subtract
one third of the second. This keeps the six turns
and cancels that correction. We do it by changing
the times in the two movies and reversing one
comparison. The observer only needs the final
average against a third ring carrying the proposed
answer, just as in 338.

Keep going. With K pairs we use multiples 1 through
K and cancel the first K−1 corrections. The higher
ripples can be so fast that the series giving these
corrections no longer converges at their rates. The
[exact error formula](PLAN.md#an-exact-remainder-of-one-sign)
still works there. It shows every extra pair helps.
Among choices of K different positive integer multiples
obeying this cancellation rule, the first K give the
smallest worst lag.

## What does it cost?

Let M be the larger allowed input count and let the
third ring carry any count up to M². At M=65,536,
try radius 1,048,576 without a common adjustment.
We accept a match when the two rates agree to
**less than half a turn** over the scan.

| Pairs of movies | Worst lag in turns | Works throughout? |
| ---: | ---: | :--- |
| 16 | 2.104 | No |
| 256 | 0.03992 | Yes |

In the second row each pair needs its own clock.
If each can run a little fast or slow, a fractional
error of **five parts in a trillion** can already
ruin the guarantee. Errors just under four parts in
a trillion are safe. The [timing calculation](PLAN.md#timing-tolerance)
assumes exact multiplication of arrows, an exact
scan of the third ring and a common clock for the
two waves in each pair.

## Is there a limit to the saving?

A fixed K needs radius of order M^(1+1/K). With
roughly log M pairs we can get down to radius of order
**M log M**. This changes the time in the original
equation from order M⁴ to order M² (log M)². The
number of channels and the difficulty of setting
their rates go up.

Even unlimited layers leave a lag at any fixed
radius in this design. Put t=R/(2M). The exact
formula averages products of K factors. At the
largest contribution the factors are

    1/(1+t²), 1/(1+t²/4), 1/(1+t²/9), … .

Their [infinite product](PLAN.md#the-largest-possible-improvement)
is πt/sinh(πt). The π comes from the spacing of the
zeros of the sine in the finite identity used to
evaluate the product. For large t the exponential
decay is exp(−πt). Averaging keeps this exponential
and gives an extra factor proportional to 1/√t.
The largest lag includes a multiplier of M².

To offset M², πt has to reach about 2 log M, using
natural logs. That gives the smallest leading radius
**(4/π) M log M** in this family. The [sharper
estimate](PLAN.md#how-close-to-this-lower-bound-can-we-get)
gives the next correction too. To get within a fixed
multiple of M of the limiting threshold requires at
least order (log M)² pairs.

These claims depend on the cancellation rule. For
M=2, radius one, and a single pair, the rule fails
even with a common rate adjustment. Increasing the
movie time by a factor of 2.3 works for every pair
at that radius. This gives up the requirement to
preserve the right answer in the quadratic limit.
We have no optimum for arbitrary movie times.

## Two misses in the predicted gap

Write m=log₂ M and take K=m². Both designs below
use the specified weights. The second adds the
same rate to all products, halfway between the
least and greatest lags. Here are the [least working
integer radii](transition.csv).

| M | Without adjustment | With adjustment | Gap in πR/(2M) |
| ---: | ---: | ---: | ---: |
| 16 | 67 | 60 | 0.68722 |
| 256 | 1,922 | 1,808 | 0.69950 |
| 65,536 | 942,793 | 913,852 | 0.69367 |
| 4,294,967,296 | 121,592,681,062 | 119,699,474,842 | 0.69240 |
| 2⁶⁴ | 1,039,379,184,870,183,949,451 | 1,031,246,602,910,983,610,776 | 0.69251 |

The gap tends to log 2, about 0.69315. Roughly,
the adjustment allows twice as much lag. Halving
an exponential exp(−πt) needs an increase of log 2
in πt. We guessed that every measured gap would be
smaller than this limit. **The second and third
rows exceeded it.**

### Why these two cases, after scoring

Could rounding the radii up have caused the misses?
Even giving back one whole radius step leaves gaps
of at least 113π/512 and 28,940π/131,072. Both exceed
log 2 by more than 0.0002.

We can pin down a difference between finite and
unlimited layers on each of these intervals. Call
the thresholds before rounding t₀ for the adjusted
comparison and t₁ for the original, in units R/(2M).
At t₀ the greatest lag G is 1+l, where l is the
least lag there. At t₁ it is 1/2. The first factor
of the product already bounds l by 1/R², since the
mean of u in the [formula](PLAN.md#an-exact-remainder-of-one-sign)
is 1/4. Here R>1,800, so

    log[G(t₀)/G(t₁)] = log 2 + log(1+l) < π(t₁−t₀).

Thus on each interval the finite lag falls **more
slowly** overall than exp(−πt). With unlimited layers
it falls **more quickly** on those same intervals.

To verify the last statement, take the infinite
product in the [change of variables](PLAN.md#how-close-to-this-lower-bound-can-we-get).
Up to constant factors the lag times exp(πt) is

    t^(−1/2) ∫₀^∞ √y exp(−πy)
               × √(1+y/(2t))/(1+y/t)²
               × 1/[1−exp(−2π(t+y))] dy.

The last two factors decrease with y. Weighting the
first factor in the integral by them therefore puts
the mean of y at most at its original value 3/(2π),
by integration by parts and the negative covariance
of an increasing and a decreasing function. Including
the leading power of t, the logarithmic derivative of
the integrand in t is at most −1/(2t)+2y/t². We can
differentiate under the integral for t≥3 by domination
by a constant times (1+y)√y exp(−πy). Averaging the
bound gives a negative derivative there since 3>6/π.
Both tested intervals lie above three. The finite number
of pairs therefore matters even after we account for
the rounded radii and the small lag l.

Run `python run.py 342` or
`python -B experiments/342-layers/check.py --details`.
The [driver](layers.py) and [checker](check.py) agreed
on 42 [lag comparisons](lag.csv), 10 threshold radii,
20 [timing budgets](cost.csv) and the gain control.
The other [predictions](PLAN.md#tests-before-scoring)
passed. These checks use the exact rate law with
bounded numerical errors. They do not test hardware.
