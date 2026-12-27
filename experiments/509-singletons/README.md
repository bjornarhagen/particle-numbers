# 509 · One peak at each mark can hide a different count

**Even perfect brightness measurements can give
exactly the same answers on two different
launches.** One starting count is Fibonacci.
The other is outside the list. This is possible
for any fixed finite collection of distinct
marks in the range of the [plan](PLAN.md)
if we keep just one peak per mark at one
fixed camera.

Each choice can be the last high peak or the
first low peak at that mark. The decoder gets
no tally, no time and no other readings. The
ripples at launch may differ between counts.
We use [490's damped ring and smoothness
bounds](../490-ripples/). No sensor error is
needed for the ambiguity.

## The golden and reflected marks

Use the same two reference levels as in
[508](../508-reflect/). With one height at each,
the following counts can be indistinguishable.

| Count | Fibonacci |
| ---: | --- |
| 53,316,291,173 | Yes |
| 53,316,308,884 | No |

Adding 17,711 turns advances the phase at the
golden reference by almost 6,765 returns and
at the reflected one by almost 10,946. The
remaining errors at both are below .00008
radians. A slight adjustment to the starting
angle can compensate for each. The two waves
can now reach exactly the same selected peak
heights at different return numbers.

The extra peak in 508 supplies a spacing.
That is what this experiment withholds. The
construction can match either side at a mark.
It does **not** match both sides at once.

## Why a whole finite panel can be fooled

1. Choose an extra number of turns that advances
   each phase by almost a whole number of
   returns. A [box-counting argument](PLAN.md#assign-the-phase-at-each-mark)
   guarantees a choice for every fixed panel.
2. Each mark samples the starting angle at
   two incoming points. For distinct reference
   times strictly between launch and half a lap,
   a sine polynomial can set the desired small
   phase shifts simultaneously. The starting
   count can be chosen large enough that each
   mark remains safely between successive peaks.
3. The nonlinear evolution introduces a further
   error. Vary the shifts in a small box. Each
   resulting peak moves from one side of its
   target height to the other on the corresponding
   faces. A [fixed point argument](PLAN.md#why-a-fixed-point-exists)
   gives a simultaneous **exact** match to all
   the targets for each launch.

The proof also covers a deterministic reader
that uses earlier retained heights to choose
the next unused mark and side from the fixed
panel. It does not cover a moving camera or
using the rest of the time history. The count
needed for the construction can grow rapidly
as marks are added or moved closer together.

## What the programs check

The [104 rows](tests.csv) contain both possible
target choices for the two tested Fibonacci
indices at every mark of seven panels. The
rows show 60 decimal places rounded down as
integers. The proof uses the exact expressions.
The [14 controls](controls.csv) compare adjacent
Fibonacci indices across the sufficient
threshold for each panel. At the smaller index
the bound leaves the result open.

Both programs verified the analytic allowances
and rounded targets. The checker uses a separate
formula for the interpolation cost on each
uniform grid. All forecasts held. These checks
neither locate the fixed points numerically
nor simulate all intervening returns.

Run with standard Python in this directory.

    python3 -B singletons.py
    python3 -B check.py --details

The first command writes both tables. The
second checks them without writing. Omit
`--details` for a short report.
