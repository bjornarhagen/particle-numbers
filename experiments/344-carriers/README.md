# 344 · Can adding turns bring the radius down to one?

**Yes.** For inputs of up to 32 turns, we can check
the proposed product at radius one in less than a
quarter cycle. This uses 127 pairs of movies running
together. With just two pairs our other design needs
over **68 billion cycles**. Both use a single final
comparison.

| Cost at 32 | Calibrated pairs | Two distant pairs |
| --- | ---: | ---: |
| Pairs of movies | 127 | 2 |
| Largest number of turns added or subtracted | 63 | 8,192 |
| Longest run in scaled cycles | 0.2263 or less | 68,719,478,272 to nearest cycle |
| Largest error in the product rate | Zero | 0.06251 or less |
| Safe fractional clock error | 0.000324 | 2 × 10⁻¹⁴ |
| Fractional error that can spoil a match | 0.000325 | 3 × 10⁻¹⁴ |

The [calibration table](clocks.csv) and [two-pair
table](distant.csv) assume each pair has its own
clock. The two movies in a pair share the same
fractional error throughout. Any combination of
errors on different clocks is allowed. The final
scan of the proposed product stays exact.

## Why does adding turns help?

Try 2 × 3. As in [338](../338-product/), combine
directions at launch to make waves with 5 and −1
turns. If the movie speed were the square of the
count, a quarter cycle would put the first arrow
six turns ahead. At radius one the speeds are much
closer together.

Make another pair by **adding four turns to both
waves**. That gives 9 and 3. We can do this by
adding the directions of a known four-turn wave
at every position. This known wave is called a
carrier. We can also subtract four turns to make
1 and −5. Now the second arrow gains on the first.
Combine the gains and losses from many pairs by
multiplying comparison arrows at the top of the ring.

Here is how to set the clocks before knowing either
input. At radius one the speed of a wave with n
turns is twice

    g(n) = √(1+n²)−1.

Make a sum F of shifted copies of g. A coefficient
of one means running a pair for an eighth of a cycle.
The total gain is [F(5)−F(−1)]/4. To get six, it
suffices that F(n) equal n² plus a constant. The
same rule works for every product in range.

The square has a simple feature. From one integer
to the next its increase goes up by two. For g that
change is largest near zero and fades quickly on
either side. Each carrier puts its largest change
at a different place. Solve for the times that
make the changes add to two at every interior
integer. A [bound on the equations](PLAN.md#can-the-coefficients-blow-up)
shows that the clocks can achieve this for any
range. Reflection symmetry centers the square at
zero.

Scan the third wave carrying the proposed product
backwards. Match each point of the scan to the same
fraction of every movie’s run. As in 338, average
the comparison arrow over the full scan. We accept
when the rates agree to less than half a turn.
The model assumes the selected rotating waves,
exact position control and stable phase through
this continuous comparison.

## How many pairs do we need?

Let M be the largest allowed input and M² the largest
allowed proposal. The exact construction uses at
most 4M−1 pairs with no run longer than 21/8 cycles.
The total pair time, counting each pair once, is
M/2 plus a bounded correction. This leading term
is the best possible in this model.

Compare the products (M−1)² and M². The rates must
change by almost 2M. Each wave speed changes by
less than four when its count goes up by two.
The [resulting bound](PLAN.md#could-a-cheaper-list-work)
forces total pair time greater than (M−1)/2.
With a fixed time limit on each pair, the number
of pairs must grow at least in proportion to M.

If we can wait, two pairs suffice. Use shifts of
8M² turns in opposite directions. Both speeds
are nearly linear there. Their large linear changes
cancel by symmetry. Waiting for order M⁶ cycles
makes the small quadratic change large enough. A
[bound on higher terms](PLAN.md#just-two-pairs-if-the-clocks-can-run-long-enough)
keeps the error under an eighth of a turn. One
pair alone cannot work for M≥5 even with unlimited
waiting.

Timing these two large opposing changes calls for
fractional accuracy of order M⁻⁷. For the calibrated
pairs the limiting tolerance is close to 1/(3M²).
The scan takes the same final measurement in each
case. Preparing and running the waves accounts for
the large difference in cost.

## Can we just run every pair for the same time?

Set every coefficient to one and include offsets
from −K to K. That works for many small ranges.
With K=2M the first failure on our grid of powers
of two came at M=64 as predicted. A common rate
adjustment bought much more room.

| M | Worst lag in turns at K=2M | Least K with adjustment |
| ---: | ---: | ---: |
| 1,024 | 0.911378 | 2,048 |
| 2,048 | 0.997998 | 4,096 |
| 4,096 | 1.084630 | 8,193 |

The best adjustment puts the two extreme lags
equally far from zero. We expected that to fail at
2,048. It [still worked](edges.csv) there. The
first failure on the grid was at 4,096.

Here is one explanation **after scoring**. The
[edge formula](PLAN.md#try-every-coefficient-equal-to-one)
uses e(x)=√(1+x²)−x. The largest lag includes
e(1)/4. Replacing just this term by the large-x
estimate 1/(8x) at x=1 adds more than 0.021 turns.
At M=2,048 the smallest lag is less than 0.0001
by the same formula. That single approximation
would put the lag spread above one turn and flip
the verdict. The exact spread still fits.

Keeping K within any fixed distance of 2M eventually
fails even with the best common adjustment. The
largest lag grows like (log M)/8. The calibrated
clocks can restore an exact match by changing the
weights, with the largest changes near the ends
in every case we checked.

## Which input is hardest on the clocks?

We missed this prediction at **all nine ranges**.
We expected (1,M) to be more sensitive than (M,M).
It was less sensitive every time. The signed gain
of the exact comparison is ab. To find the effect of
clock errors, add the **absolute** gains instead.
Call that sum A(a,b). A fractional error up to ρ in
each clock can shift the result by as much as ρA.

All tested coefficients were positive. For one
shift j the absolute gain before weighting is

    [g(x+b)−g(x−b)]/4,     x=|j+a|.

It increases with b for x>0 by strict convexity and
symmetry of g. Thus the largest A for any a is at
b=M. This still leaves the choice of a.

A **follow-up after scoring** checked where the
maximum occurs. With equal weights, increasing a
by one simply slides the sum along the integer
line. We lose the term at distance 2M−1−a from
zero and gain one at 2M+a. The gain is larger,
since the displayed expression also increases with x.
The calibrated clocks put more weight on the outer
shifts and less on the next ones. That changes the
balance substantially.

| M | A(M,M) minus A(1,M), equal weights | Same difference, calibrated | Worst calibrated a |
| ---: | ---: | ---: | ---: |
| 2 | 0.19642 | 0.08206 | 2 |
| 3 | 0.28337 | 0.01042 | 2 |
| 8 | 0.43933 | 0.03716 | 8 |
| 32 | 0.62355 | 0.04164 | 32 |

The equal-weight comparison here uses the same
shifts from −(2M−1) to 2M−1. It measures timing
sensitivity alone. For the calibrated clocks the
maximum occurred at (M,M) except when M=3.
There A(2,3) was about 0.00661 above A(3,3).
The [large-range estimate](PLAN.md#clock-errors)
gives the leading size of the maximum. It leaves
the winning input at other ranges open.

To reproduce the follow-up, use Python in this folder.

```python
from carriers import U, SIZES, root, solve

for m in SIZES:
    n = 2*m
    g = [root(k)[0]-U for k in range(2*n)]
    c, pad = solve(n, g)

    def q(a):
        return [abs(g[abs(j+a+m)]-g[abs(j+a-m)]) for j in range(1-n, n)]

    values = [sum(x*y for x, y in zip(c, q(a))) for a in range(1, m+1)]
    gap = min(v-u for u, v in zip(values, values[1:]))
    print(m, values.index(max(values))+1, gap/(4*U*U),
          (values[-1]-values[0])/(4*U*U), (sum(q(m))-sum(q(1)))/(4*U))
```

This prints M, the maximizing a, the smallest
consecutive increase, then the calibrated and equal
endpoint differences. The increase was positive
and above 0.0001 except at M=3. In that row a
positive endpoint difference and a negative final
step put the maximum in the middle. Each computed
A has error below 3 × 10⁻¹⁷ before display. There
are at most 127 terms. Each coefficient error is
below 10⁻²⁰, each g difference is at most 64,
and rounding that difference costs at most 1/U.

## Reproduce the planned tests

Run `python run.py 344` followed by
`python -B experiments/344-carriers/check.py --details`
from the repository root. The [driver](carriers.py)
iterates the clock equations. The [checker](check.py)
uses elimination on the full system. Both enclose
their errors by substituting back into the equations.

The two calculations agreed on 14 equal-weight
rows, nine clock settings and 12 distant designs.
All other [planned predictions](PLAN.md#tests-before-scoring)
held on the tested grids. Columns ending in 9 give
billionths rounded down. The last column in the
calibration table multiplies the timing threshold
by M². In the distant table it multiplies it by M⁷.
Errors must stay strictly below the threshold.
