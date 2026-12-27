# 370 · Which false count comes closest?

**The nearest false counts follow an exact
repeating pattern once the range is large
enough.** We can find the whole pattern with
a finite search. That also tells us how much
angular error the [one-look detector of 363](../363-oneangle/)
can tolerate as its range grows.

For Fibonacci numbers it recognizes the
even-index terms 1, 3, 8, 21, 55 and so on.
For any count n, take the square root of
5n²+4. Its distance to the nearest integer
is the arrow's distance from the target,
in turns. Exactly zero means a match.

Let E(M) be the smallest **positive** distance
among counts 1 through M. Accepting readings
strictly closer than E(M)/2 works even if
each reading has an error strictly below
E(M)/2. Any larger error allowance lets a
true match and a false one look identical.

## Why the smallest integer gap can lose

The same test works with 5 replaced by D=h²+4.
Use h times the last term plus the preceding
term in the recurrence starting at 0,1. With
k the nearest integer to √(Dn²+4), the
distance in turns is

    |k²−Dn²−4| / (k+√(Dn²+4)).

Call the numerator the gap. Even a large gap
can win if the denominator is large enough.
In 363 the smallest positive gap lost in 17
of 30 ranges. At h=8 it lost in all six.
The gaps there seemed to repeat every time
we multiplied the range by 64.

| Range through M | Winning count n | Winning gap |
| ---: | ---: | ---: |
| 64 | 61 | 23 |
| 256 | 199 | 9 |
| 1,024 | 792 | 5 |
| 4,096 | 4,025 | 23 |
| 16,384 | 13,131 | 9 |
| 65,536 | 52,260 | 5 |
| 262,144 | 52,260 | **5** |

The apparent pattern broke on the first new
range. The next count with gap 23 in this
sequence is **265,589**. It grows a little
too fast to stay in step with the range.

## What really repeats

A record is a count closer to the target than
any earlier false count. At h=8 the recurring
record gaps run through

    3, 5, 23, 8, 13, 9

in that order. The table samples only some
of these records. To advance by a whole cycle
at h=8, replace the pair (k,n) by

    (33k+272n, 4k+33n).

For example (503,61) gives k=33,191 and
n=4,025. The next count is 4×33,191 +
33×4,025 = 265,589. The step preserves
k²−68n² and hence the gap. It multiplies
k+n√68 by 33+4√68, just under 66.

For each h a similar step preserves the gap.
Starting with any smallest-gap record and
applying that step repeatedly gives a sequence
of competitors. To beat the latest of them a
new record's gap must stay below a fixed bound.
We can therefore [list all relevant starting
pairs](PLAN.md#reduce-by-the-recurrence) and
compare them exactly. At h=8 this gives 97
candidates, of which six keep setting records.

## How often does the minimum gap win?

Give each range ending at M weight 1/M. This
gives roughly the same total weight to each
doubling of the range. The last column gives
the limiting share of that weight where the
smallest gap wins. The same shares hold if
we look only at powers of four and give each
of those ranges equal weight.

| h | Record gaps in one cycle | Lower limit of M E(M) | Upper limit | Minimum gap wins |
| ---: | --- | ---: | ---: | ---: |
| 1 | 5, 5, 7, 8, 1 | 0.224 | 2.126 | 60.18% |
| 2 | 3, 5, 8 | 0.530 | 1.707 | 62.32% |
| 3 | 5, 8, 1, 5, 8, 9, 8, 5, 1 | 0.139 | 1.758 | 56.60% |
| 4 | 5, 8, 1 | 0.112 | 1.579 | 60.18% |
| 8 | 3, 5, 23, 8, 13, 9 | 0.182 | 1.541 | 26.22% |

The limits and percentages are rounded.
Between records E(M) stays constant while
M grows. This makes M E(M) climb until the
next record cuts the distance. The [exact
formulas](PLAN.md#limits-and-frequencies)
use the limiting ratio of the next record
count to the current one. A longer wait
gives that gap a larger share on the
logarithmic scale. At h=1 and 4 the shares
for the minimum gap are exactly equal despite
different cycles.

## Reproduce

Run from the project root. The first command
rebuilds the tables separately. The second
checks the saved originals.

```sh
python run.py 370
python -B experiments/370-records/check.py --details
```

The [driver](records.py) and [checker](check.py)
agreed on all 26 [recurring records](cycles.csv)
and 35 [small ranges](windows.csv). Extending
the cycle formula back to those small ranges
gave the direct winner every time, including
the 30 previously studied ranges. For each
h we also checked 4,033 powers of four from
4^64 to 4^4096. Every record's share and
the combined share at the minimum gap came
within one percentage point of their limits.
All [forecasts](PLAN.md#checks-and-challenges-before-scoring)
passed.

In the cycle table the peak is the limiting
value just before the next record, rounded
down in billionths. The weight of each record
and the combined minimum-gap weight W are
rounded to the nearest billionth. The other
fields are exact integers.
