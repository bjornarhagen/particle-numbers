# 570 · A record travels between fixed interaction regions

**The receiver responded to the sign
product with no switches, resets or
decisions during evolution.** Removing
either interaction broke that dependence.
Our planned rule for reading the receiver
failed. It got 12 of 28 held-out signs
right. Moving the first pulse reversed
the meaning of its output.

## What changed?

In [567](../567-relay/) we switched fields
at set times. Here all three fields stay
active. This extends the two-field model.
A fixed spatial coefficient g couples
the input u to the carrier v. A second
coefficient h couples v to the receiver
C. They have disjoint support.

| Region | Active interaction |
| --- | --- |
| [−30,−14] | v with C |
| (−14,−8) | None |
| [−8,8] | u with v |

The two pulses in u approach each other.
Meanwhile v travels left from +9, through
the first interaction, across the gap,
then into the receiver region. The
[equations](PLAN.md#model) use the local
forces of 04, with contributions to v
from both other fields. The coupling
profiles enter the potential and are
constant in time. Differentiating the
total energy, the gradient terms cancel
the Laplacians by periodic integration
and the potential derivatives cancel
the local forces. Spatial variation
does remove translation symmetry.

## When could C first respond?

The carrier starts inside [1,17].
Its force is proportional to v.
By finite propagation speed for this
semilinear wave equation, initially
empty regions of v stay empty until a
signal can reach them at speed one.
The first possible contact with the
receiver mask is at time 15. A route
to that mask around the periodic seam
takes at least 128−47=81. At x=−22 the
first possible arrival is 23. The
second input pulse also starts inside
[1,17], so the same bounds apply to
any clue to its sign.

The u field itself need not vanish in
the receiver region. It has no direct
term in the C equation. A difference
between input signs can only affect C
through v. We tested the timing limits
every 1/8 time unit. The PDE has a
strict propagation bound. A numerical
Fourier derivative uses the entire grid.

Let W=v/b and I=(1−|C|²)/b². Flip only
the second sign. These are the smallest
distances over the [main trials](tests.csv),
with norm squared equal to sum of squares
times 1/8.

| Field and region | Time | Minimum distance |
| --- | ---: | ---: |
| W inside the open gap | 20 | .131535 |
| I on [−30,−14] | 30 | .013864 |
| I on [−30,−14] | 36 | .248571 |

With g=0, the same detector arrived
and drove C for every sign choice.
With h=0 or with no initial carrier,
C stayed in the vacuum. Simultaneous
sign reversal conjugated u and left
v and C unchanged. At 36 the measured
drive h|W|² was still appreciable.
This experiment tests transmission while
the equations remain active. It provides
no isolated storage interval in C.

## Why the planned reading failed

Accumulate I² on the whole receiver
region from 0 to 36 and compare the
left half with the total. This fraction
R cancels a common gain on the intensity
deficit and needs no b. It does require
a spatial split, two accumulators and
a known observation window.

Calibration used the two readings at
n=28, displacement −.5, phase amplitudes
.65 and .72, with the first sign fixed
positive. Lower R indicated a match.
The [controls](controls.csv) show what
happens when only the displacement changes.

| Displacement | R, signs match | R, signs opposite |
| ---: | ---: | ---: |
| −.5 | .454176 | .461674 |
| +.5 | .465360 | .449554 |

Across the whole main grid that rule
was right on all 16 negative shifts and
wrong on all 16 positive shifts. After
excluding calibration and its two sign
copies that leaves 12/28. The ratio
discards the overall size of the response.
Its sensitivity to where the response
lands is a liability in this experiment.

### Two simpler readings found afterward

After seeing all runs we noticed two
other separations.

* Total accumulated I² was at least
  5.406 for matching signs and at most
  4.484 for opposite signs. Try a
  threshold of 5.
* At x=−22 and t=33, I was below .583
  for matching and above .619 for
  opposite signs. Try a threshold of .6.

Both use a calibrated b or an equivalent
gain reference. Raw intensity deficits
scale by b² and squared totals by b⁴.
The perfect separation on these runs
is retrospective. [577](../577-threshold/)
tests the frozen rules on new launches.

## Checks

The [driver](corridor.py) uses Fourier
evolution on 1024 and 2048 sites. The
[checker](check.py) evolves W by centered
finite differences on 2048 and 3072 sites.
Both integrate the three waves and
their velocities. Every sign decision
agreed. The largest refinement change
was below 2.99·10⁻⁷ and the discrepancy
with saved results below 2.37·10⁻⁸,
using the [planned scale](PLAN.md#tables).
Halving the time interval in the
accumulator changed R by at most .000220.
On the finer grids relative energy
drift stayed below 8.9·10⁻¹⁰ and the
early intensity response below 3·10⁻¹².

    python run.py 570
    python -B experiments/570-corridor/check.py --details
