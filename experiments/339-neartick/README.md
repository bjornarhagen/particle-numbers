# 339 · How much more does a change cost near a tick?

**At the worst spacing, a change needs about 39.36%
more energy than the larger of our two earlier estimates.**
This happens when the two arrivals are **25/16 pulse
widths apart**. The same least cost applies to making
one arrow vanish or changing the winding, to leading
order as the allowed error shrinks.

At the tick itself both events are impossible. The
two arrivals then use exactly the same launch value
and cancel.

## The two estimates

Use the [damped ring of 330](../330-energy/). Add Pₓ to
the initial vertical velocity without changing any of
the first d Fourier modes, for any fixed d≥2. The
extra energy B is half the integral of Pₓ². The cube
root of the average of |P|³ must stay within δ. Extra
energy uses the same abstract units as the original
launch, which costs about 31.

At the upper crossing of the vertical axis, the
original arrow has height b. At observation time T,
the pulse needs two launch values differing by about
2A, where A=exp(T/4)b. The exponential accounts for
damping. Write ℓ=8πδ³/A³. A pulse of height A and
width ℓ would use up the entire allowance.

The arrivals are separated by twice the time to the
nearest tick. Divide this distance by ℓ to get z.
Measure extra energy in units of A²/ℓ. Two lower
estimates from 330 now apply at the required height.

* Making the two peaks tall enough costs at least
  **32/25** to leading order.
* Connecting them quickly enough costs at least
  **2/z** to leading order.

Set the two equal to get z=25/16. Both then give
1.28. The actual leading cost is **1.783764**. At
this spacing, budgeting 1.28 leaves about 28% of the
required energy unpaid.

## What the estimates miss

Connecting the peaks with a straight line would
minimize the energy between them if we ignored the
cube allowance. But that connection uses part of the
allowance. We still need to come back down from both
peaks on the other side. The cheapest pulse has a
curved section between opposite heights and two tails
that taper off as an inverse square.

| Spacing z | Larger estimate | Least cost F(z) | Extra above estimate |
| ---: | ---: | ---: | ---: |
| 2.267242 | 1.280 | 1.495 | 16.77% |
| 1.641295 | 1.280 | 1.734 | 35.50% |
| 1.562500 | 1.280 | 1.784 | 39.36% |
| 1.511363 | 1.323 | 1.819 | 37.48% |
| 0.939577 | 2.129 | 2.545 | 19.54% |
| 0.038684 | 51.702 | 52.025 | 0.625% |

Values are rounded independently. The [proof](PLAN.md)
bounds the cost for every launch and constructs smooth
pulses approaching the bound. It also shows why the
relative error peaks at the changeover. F(z) decreases
with z, while zF(z) increases. Far apart the first
estimate becomes accurate. Very close together the
second becomes accurate.

## Which reading can we afford?

The usual reading is −1. Near a sufficiently late
tick at a multiple of 8π, the cheapest change is to
**0**. Near the intervening ticks it is to **−2**.
In each case a positive fraction more energy is needed
to get any other changed winding, if possible at all.
The proof gives no number for that fraction.

Fix the late tick first. Then take T toward it from
either side as δ tends to zero. The two limits may
have any relative speed. The leading cost formula is
an asymptotic statement. For a finite allowance the
[exclusion bounds of 330](../330-energy/) still apply.

## Checks

Run `python run.py 339` and
`python -B experiments/339-neartick/check.py --details`.
Two expansions of the bridge integrals agreed on
[14 profiles](bridges.csv) and the [largest relative
shortfall](crossover.csv). All predictions passed.
Among the 14 profiles the largest ratio was 1.374819
at parameter t=1. The actual maximum was 1.393566 at
t≈0.948017. The two integer endpoints in the second
table have denominator 2⁴⁰. Columns ending in `6`
give millionths. These calculations check the cost
curve. The result for the wave uses the earlier
crossing and slope estimates in the proof.
