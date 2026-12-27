# 459 · Two smaller peaks can reveal the missing count

**At 98,209 turns the strongest signal
can be one turn off.** Look for a second
peak two places away. The midpoint gives
the right answer, even when the center
is almost invisible.

Use [456's launch](../456-ripple/), with
a sine ripple making one cycle around
the ring. Its height and orientation are
unknown. At the same observation time,
keep the length **and direction** of each
arrow. The readings must share a phase
reference. Remove the common damping by
multiplying by exp(T/4). All errors below
refer to these scaled complex readings.

## Read a picture

Suppose the count lies between 98,201 and
98,217. Take 17 equally spaced readings.
To check a candidate count, undo that many
turns around the picture and average the
arrows. A strong match gives a long average.
This is a Fourier measurement.

Here are the approximate lengths of those
averages at three neighboring candidates
when n=98,209. Each has an error bound
in the last column, including uncertainty
about the nonlinear motion and the allowed
reading error. The bounds include the
rounding in this table.

| Ripple in radians | 98,208 | 98,209 | 98,210 | Error below |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 0 | .000003858 | 0 | .000000111 |
| 1/(2n) | .000002373 | .000003858 | .000002373 | .000000195 |
| 1/n | .000004745 | .000003858 | .000004745 | .000000280 |
| 1/8 | .058252 | .000003844 | .058252 | .003645 |

Why do the two peaks appear? At high
counts two incoming waves nearly cancel
at this time for some counts, including
half of certain Fibonacci terms. A single
ripple adds a little of the patterns with
one more turn and one fewer. Those patterns
arrive with **different timing**. When
the original pattern fades, both neighbors
can come through strongly.

Pick a longest average. Look two places
away on either side, wrapping around the
list. If one of those lengths exceeds
half the peak, take the count halfway
there. Otherwise take the peak itself.
For 98,201 through 98,217, the successor
of 98,217 is 98,201 for this rule.

## What can we guarantee?

The [proof](PLAN.md#why-the-peak-rule-works)
works for any known interval B through N
with B at least 32,768. Use one sample per
possible count, with a minimum of five.
Allow any ripple height δ from zero to
1/4 radian, in any orientation. Each
complex reading can have error up to

    .01 max(δ, 1/N).

The rule does not need δ. An instrument
that guarantees .01/N works for all of
them. We assume exact timing, positions
and calculations. This reads the **initial**
count, even if a zero has interrupted the
winding since launch. Deciding whether
that count is Fibonacci still takes a
separate comparison.

Two [controls](PLAN.md#how-can-it-fail)
show what the measurement costs.

* With B a large Fibonacci number and
  N=2B, remove one sample and re-space
  the remaining B evenly. Counts B and
  2B can now give the same reports. The
  arrows complete either one or two full
  turns between successive sites.
* Even at **every position** around the
  circle, two dim pictures without a
  ripple can agree within the errors.
  For 98,209 and 416,020, the midpoint
  of the pictures lies within .967/N
  of both, with N=416,020. Further
  pairs show why absolute precision
  on the scale of 1/N matters.

## Checks

The [driver](spectrum.py) reduces the
angles directly. The [checker](check.py)
starts at half a Fibonacci term and
builds nearby angles by addition. Both
bound the solution analytically.

Of [544 cases](tests.csv), 528 had a
guaranteed center win and 16 a guaranteed
neighbor win. Both possible neighbors give
the right answer. All forecasts passed,
including [eight pairs](controls.csv).
Lengths and bounds in the tables are
rounded down in units of 10⁻¹⁸. The
decisions use the full enclosures.

    python run.py 459
    python -B experiments/459-spectrum/check.py --details
