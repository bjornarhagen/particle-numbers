# 386 · An exact critical shape

**There is exactly one critical dip for
each fixed phase advance greater than π.**
At that shape the alternating motion grows
fastest on every even ring that closes the
wave. Its lead over the next motion shrinks
like 1/m⁴ on long rings with m cells.

On the side closer to uniform length, some
other motion wins on every sufficiently long
even ring. On the other side alternation
wins on every even ring, with a lead of
order 1/m². These are comparisons of growing
motions in the linear damped wave. They
leave the subsequent nonlinear motion and
loss of turns open.

## What does the critical dip look like?

Use one turn per cell. At the critical
shape the cell length T satisfies

    1.584162616428 < T/(2π) < 1.584162616429.

That is about 9.95 units, just under 40%
of the length of the [8π dip](../355-dip/).
Its arrows vary much less in length.

| One turn per cell | Cell length | Shortest arrow | Longest arrow |
| --- | ---: | ---: | ---: |
| Uniform limit of [376](../376-periods/) | π√10 | √.6 | √.6 |
| Critical dip | 9.95 to 9.96 | .750 to .753 | .795 to .798 |
| Deep dip of [379](../379-fastest/) | 8π | .199 to .200 | .989 to .991 |

For the middle row use the first [critical
parameter bounds](levels.csv), which give
.18509<q<.18510. In the formulas below
this gives .8149<A<.81491, .915<B<.916
and 1.156<C<1.157. The original squared
lengths at the two extremes are 2A/(A+B+C)
and 2B/(A+B+C). For the last row take
square roots of [379's squared lengths](../379-fastest/criteria.csv).

## Which side wins?

This question concerns **every even ring
at once**. For a particular even ring the
threshold of [382](../382-transition/) is
R=4 sin²(π/m). Here the critical value is
R=0. The result proves a unique crossing of
zero. Whether other levels can be crossed
more than once remains open.

The squared arrow length has three
[stationary roots](PLAN.md#normalize-the-stationary-roots).
After the scaling in the plan call them
A<B<C. At the critical shape

    A=1−q,       C=1+q/(1+q),
    B=(1−q)(1+2q)/(1+q+q²).

To compare shapes along a family, use
t=(B−A)/(C−A). This ratio is unchanged
by the scaling. At fixed phase advance,
R is positive for t below the critical t,
and negative above. For one turn the
critical t lies between .295369126840
and .295369126841. For other shapes an
[integral over one cell](PLAN.md#a-quadrature-for-r)
also gives the value of R.

The proof uses a [cubic polynomial](PLAN.md#a-cubic-with-a-constant-remainder)
to construct a positive test function for the
scalar equation of 382. Applying the scalar
operator to this function gives the same
sign everywhere in the cell. That sign is
fixed by comparing B to the displayed
critical value at the same q. The condition
on phase advance then gives exactly one
critical q and a nonzero slope at the
crossing.

## Many turns in one cell

The turn count n within one cell is
independent of the number m of copies
around the ring. At the critical shape
the [length per turn](levels.csv) approaches
2π√3 as n grows.

| Turns n | Critical t | Length per turn divided by 2π |
| ---: | ---: | ---: |
| 1 | .295369 | 1.584163 |
| 2 | .446188 | 1.696951 |
| 4 | .486429 | 1.723396 |
| 8 | .496601 | 1.729895 |
| 16 | .499150 | 1.731512 |
| Limit | .5 | √3 |

Values are rounded to six decimals. On
these 16 rows the scaled quantities 4n²q
and 4n²(.5−t) moved strictly toward their
[limits](roots.csv) of about .696602 and
.870752. The [limit argument](PLAN.md#one-or-many-turns-per-cell)
applies to arbitrarily many turns. The
monotonicity check for these two quantities
ends at 16.

## Reproduce

Run `python run.py 386` or
`python -B experiments/386-crossing/check.py --details`.
The [driver](crossing.py) compares exact
polynomial coefficients. The [checker](check.py)
uses a substitution grid. They enclose
the phase by [two different series](PLAN.md#two-ways-to-enclose-the-integrals).
Both tables give lower and upper bounds in
trillionths. All forecasts passed.
