# 503 · One detector covering most of the ring

**One average at time .1 recovers every
nonnegative count**, with no upper limit,
under [457's launch conditions](../457-nodes/).
This detector covers at least 70% of the ring.
It measures how quickly the field changes
along a moving line, as in [499](../499-array/).

At each point form the complex quantity

    Z = exp(t/4) (u_t + u_x + u/4).

Take the squared lengths |Z|², average over
the observed region and take the square root.
Call the reading r. Round

    2.5 √max(r²−B, 0)

to the nearest integer. Use either setting.

| Observed region | B | Allowed absolute error in r |
| --- | ---: | ---: |
| Any 70% or more | 1 | .0035 |
| Full ring, uniform response | 1.035 | .020 |

The [proof](PLAN.md#why-a-mean-square-can-work)
also allows varying response weights with
known normalization. The reading grows roughly
as .4 times the count. This needs an exact
clock and unbounded range.

## What survives the average

At launch the local squared length is one
plus the squared rate of change of phase
around the ring. A short time later the
traveling derivative still carries this
information. The nonlinear evolution changes
it by a bounded amount.

The ripple adds a local rate d to the uniform
rate k=n/2.5. Over the full ring the average of
d is zero. In the square (k+d)² the term 2kd
therefore cancels. The d² term survives, but
its mean is at most 1/16. With 30% missing we
can still bound the average of d on the part
we see. These bounds separate the readings of
neighboring counts.

Compared with [499's four probes](../499-array/),
this trades distributed sensing for one
reported value, a larger proven error allowance
and a simpler calculation. The detector still
has to form derivatives locally across the
whole observed region. Ordinary brightness
alone cannot supply this reading.

## Two ways to lose the count

* A **9° arc** can confuse any count with
  its successor. With suitable opposite
  ripples the local slopes almost coincide
  on the arc. Both readings can agree within
  .002846 of their true values.
* If we **average the complex arrows first**
  on the whole ring, every positive count
  on an evenly wound launch gives exactly
  zero. The directions cancel. Taking the
  squared lengths locally prevents that loss.

## The missed forecast at zero

We expected one turn to leave the least
room for error at 70% coverage. Zero came
closer to the rounding boundary. For zero
the term 2kd is already absent. Our upper
bound still allows d² to contribute 1/16,
even with full coverage. The estimate of
the largest reading for zero therefore stays
high when we add more coverage.

At 70% the zero-to-one boundary is √1.04,
about 1.019804. The upper bound at zero is
about 1.019565. The lower bound at one is
about 1.020247. This leaves **.000239**
at zero versus **.000443** at one, after
the measurement and model error allowances.
The miss affected which bound was closest.
Both count guarantees held.

The [70 checks](tests.csv) enclose readings
for all permitted launches at the listed counts.
The formulas prove the result for larger counts
by increasing margins. At 69% the bound for
one turn leaves the decision open. On the
full ring at .021 error the bound for zero
does likewise. Neither establishes failure.
The [56 controls](controls.csv) instead give
explicit ambiguities. The two calculations
agreed on every row. All other forecasts held.

Run with standard Python in this directory.

    python3 -B aperture.py
    python3 -B check.py --details

The driver writes the two tables. The checker
uses independent integration and exact rational
comparisons to verify every entry. Omit
`--details` for the short report.
