# 505 · Two cameras can miss one extra turn

**Any two fixed cameras at most 56.7° apart
can receive the same four peak heights from
two different counts.** One count is Fibonacci.
The other is one larger. This extends the
[20° example](../500-placement/README.md#a-deduction-after-the-tests).
It concerns the [two peaks around one golden
marker](../500-placement/PLAN.md) at each site
with continuous brightness error at most .1/N²
for N starting turns.

Take 1,548,008,755,920 turns and 1,548,008,755,921
turns. We can give the two launches
different starting angles so both cameras on
both waves can report the following peak heights.

| Peak | Report rounded to 14 places |
| --- | ---: |
| Last above the mark | .22313528805529 |
| First below the mark | .22313528805473 |

The [table](tests.csv) gives 42 places. The
[proof](PLAN.md#matching-both-heights) uses
unrounded reports. It applies at every Fibonacci
index from 60 upward. It shows that no decoder
receiving only these numbers can always decide
the count or its Fibonacci label. The allowance
for measurement error matters here. We have
not shown equality with perfect measurements.

## How to make the readings agree

An extra turn changes both the position of a
peak near the marker and the gap between the
two peak heights. We set the angle ripple so
the first change cancels to leading order.
Its slope also needs to bring the two gaps
close enough together. A further small angle
correction shares the remaining mismatch
between the two peaks.

The [control](controls.csv) with one and
three cycles in the ripple passed the slope
check at 40° but failed at 45°. We searched
for better coefficients using a numerical
penalty for violating the slope or derivative
limits. We eliminated the first coefficient
by the desired phase shift, varied the remaining
coefficients by a quasi-Newton search and
increased the number of terms and grid points.
The interval endpoint was chosen after this
search. Its size is a lower bound on the reach
of the construction. We do not assert optimality.

One list with **56 harmonics** works for the
whole interval. The coefficients in [the driver](overlap.py)
are integers in trillionths. The two launches
use opposite signs. We scale the ripple and
rotate its origin to suit the chosen sites.
At 56.7° the slope D is about .109010, just
above the required .109.

### Choosing the second camera after seeing the first

Even with a replay, a deterministic choice
of a second site within 56.7° based solely
on the first two retained heights cannot
guarantee success. Fix the two counts. Their
common pair of reports in the plan is independent
of the separation. Feed that pair into the
placement rule, compute the resulting separation
and then choose the two launches for those sites.
They can each produce the proposed first reports
and the same second reports. The launches are
fixed before either observation takes place.

## Checking the whole interval

The search selects coefficients only. Two
separate certificates check them, including
between sampled angles. The driver uses
rotating sines and cosines. The [checker](check.py)
uses polynomials in the cosine and their
derivatives. Both bound U from below and
βV/2−.109U away from zero. They bound the
scale L by 1.00001 and D by .25 above.

For each component we bound the error of
linear interpolation between adjacent nodes
a distance h apart by Mh²/8, using a bound M
on the second derivative. For a vector we
sum the component bounds. The length of its
linear interpolant is at most the larger
endpoint length. For U and V the interpolation
cost is below .000001 each. The driver uses
1024 intervals in half-separation, the checker
800. For the four derivatives of exp(iψ)
both remove the unit factor first and bound
the resulting component curvatures by product
rules. The cost is below .00001 on 8192 and
8000 intervals in angular position respectively.
Reflection covers the other half circle.

### Why testing the largest scale suffices

At L=1.00001 write a,b,c,d for the four
physical derivatives of the angle. All four
derivative lengths of exp(iψ) are below .25
at this scale. Thus |a|,|b|≤.25. Consider
reducing the angle by a factor t from zero
to one. In the [squared lengths](PLAN.md#discovery-and-checks)
the first two immediately stay within bounds.
For the third, factor out t and reduce the
real component by t. The change still required
in the imaginary component inside the factor
is (1−t²)a³. For the fourth apply the same
contraction. The remaining change inside the
factor is

    (1−t²) (−t a⁴, 6 a² b).

Both remaining changes have length at most
.1(1−t²). Both derivative lengths therefore
stay below or equal to t[.25+.1(1−t²)]≤.25.

### Rounding and replay

The driver uses fixed point in units of
10⁻¹⁰⁰. Its series and rotation bounds allow
10²⁶ units for accumulated error and leave
a 10⁻⁶⁰ guard for the final cells. The checker
uses units of 2⁻³⁶⁰ with a 10⁻⁵² guard. It
allows for polynomial coefficient growth in
converting harmonics and differentiating them.
Each route checks both sides of its rounding
guard. The two routes agreed on the interval
and all 11 controls. All forecasts held.

Run with standard Python in this directory.

    python3 -B overlap.py
    python3 -B check.py --details

The driver writes both tables. The checker
replays the bounds without writing. Omit
`--details` for a short report.
