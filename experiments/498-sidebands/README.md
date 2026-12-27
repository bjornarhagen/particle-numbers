# 498 · Opposite probes can miss a turn together

**The two probes that worked in [497](../497-repair/)
fail when the ripple makes four cycles instead of
five.** The starting count remains five. The
angle error still reaches only three millionths
of a radian. At the original camera and with
the opposite pair, the ninth peak is about
.00027134. It falls below the .00038820 mark.
Both readings give four.

The [continuous-wave check in 501](../501-slow/)
takes this case from the numerical search.

## Why the opposite probe adds no information here

In the five-cycle example, the growing component
is the same all around the ring. Subtracting the
opposite field removes it. In the four-cycle
example, the growing component itself makes
**one turn** around the ring. It changes sign
at the opposite point, just like the main wave.
Half the difference keeps both.

In fact every component changes sign. Shifting
by half a lap multiplies the whole initial field
by −1. The equation preserves that relation,
so at every time the spatial mean vanishes and
the opposite probe returns the negative of
the first. Even with perfect measurements,
the opposite difference and the mean subtraction
both reproduce the original signal.

Shifting by one eighth of a lap gives a useful
alternative. Rotate the second field back by
45 degrees. This aligns the one-cycle contribution
and reverses the five-cycle contribution. Take
half the difference and square its magnitude.
The answer returns to five. This works here
because of the four-cycle symmetry.

## A wider numerical test

Use 36 launches of five turns each and three
sites per launch. The [plan](PLAN.md) includes
a pure launch and ripples of three to seven
cycles with amplitudes from .000001 to .001
radians. The late rule counts peaks above the
mark until the first low peak. The earlier
rule uses extra calibrated levels. Both use
the order and height of peaks.

| Reading | Rule | Correct | Wrong | No stop by 19 | Open |
| --- | --- | ---: | ---: | ---: | ---: |
| Original | Late | 33 | 17 | 57 | 1 |
| Remove mean | Late | 53 | 16 | 38 | 1 |
| Opposite pair | Late | 68 | 11 | 29 | 0 |
| Remove five slow modes | Late | 105 | 3 | 0 | 0 |
| Six sites | Late | 107 | 1 | 0 | 0 |
| Original | Earlier | 96 | 0 | 12 | 0 |
| Remove mean | Earlier | 100 | 0 | 8 | 0 |
| Opposite pair | Earlier | 100 | 0 | 8 | 0 |
| Remove five slow modes | Earlier | 108 | 0 | 0 | 0 |
| Six sites | Earlier | 108 | 0 | 0 | 0 |

No filter lost a correct original answer on
resolved comparisons. The two open entries
are the original and mean-subtracted traces
at θ=π/4 with three cycles and amplitude .001.
Their smallest swing was too small for the
planned numerical margin. A missing stop by
the cutoff leaves later decisions open.

The five slow modes are the constant field
and waves turning once or twice in either
direction. Each can grow in the linearized
equation about zero. To subtract them we need
the complex field around the whole ring.

The [six sites](PLAN.md#five-readings-on-the-same-wave)
remove these modes too. They keep frequencies
3 and 5 modulo 8. That choice deliberately
keeps the five-turn signal. A pure seven-turn
wave would disappear entirely. These tests
require synchronized probes with a shared phase
and amplitude scale. The 108 site readings
include repetitions by symmetry.

## Why the six-site reading still failed once

**Exploratory follow-up after the planned tests.**
Use the five-cycle ripple at .001 radians.
The six-site reading gave five at θ=0 and π/2
but four halfway between them. At that site the
ninth peak fell below the marker.

There is an exact link between these traces.
Reflection conjugates the field, so all Fourier
coefficients are real. Call their sums in the
two retained classes 3 and 5 modulo 8 respectively
A and B. At our three sites the brightnesses are

    (A+B)²,    A²+B²,    (A−B)².

The middle reading is the average of the other
two at **each instant**. Those outer peaks arrive
at different times. Averaging before taking
a maximum can hide a turn.

| Angle | Time of ninth peak | Brightness |
| --- | ---: | ---: |
| 0 | 15.07622 | .00046643 |
| π/4 | 15.23364 | .00038442 |
| π/2 | 15.46836 | .00049820 |

Both solvers on their finest meshes gave these
values using the planned quadratic peak estimate.
For example, in the driver take vertex 18 after
launch for reading 4 at each site.

Removing the mean at observation still leaves
its effect on the evolution. At the shared
sample t=15.234375 the mean coefficient b₀
was about 1.21849. Fourier-transforming the
field u and the cubic |u|²u gave b₅≈−.0196065
and cubic coefficient −.058318 at frequency 5.
The terms with two mean factors alone,
2|b₀|²b₅+b₀² conjugate(b₋₅), contributed
about −.058310. The retained waves at +5
and −5 together reproduced the three filtered
brightnesses within 2×10⁻¹⁵ at this sample.
This measures coupling at one instant. It
does not establish the contribution of each
term to peak timing over the whole run.

## Reproduction and limits

All planned predictions passed. Across both
solvers the largest change in sampled brightness
was below 1.12×10⁻⁹ on doubling spatial resolution
and 1.80×10⁻⁹ on doubling time resolution.
Agreement on six meshes cannot exclude features
missed on all six. The [driver](sidebands.py)
integrates the full equation with Fourier spatial
derivatives and Runge–Kutta steps. The
[checker](check.py) alternates exact linear
motion with updates from the cubic force.
The extra peak and coupling observations above
were made separately after the comparison.

Run here with Python and NumPy.

    python3 -B sidebands.py
    python3 -B check.py --details

The first command generates both tables. The
second repeats the independent solution and
compares the tables without writing. Omit
`--details` for the short report.
