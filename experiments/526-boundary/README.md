# 526 · The uniform limit is 72 per wait

**Allowing 73 net errors on each wait can
make two different starting counts give
exactly the same three reports.** Combined
with [522](../522-many/), this makes 72
the largest fixed integer allowance that
works at every count from ten million up
for this particular measurement.

Use 522's square-root choice of both the
total wait and its first part, with genuine
peak heights and continuous brightness
error at most the count to power −3/2.
An error means a missed or extra increment
after storing the second low. Only the net
number on each part is bounded. Both launches
below ask for 200 returns and then 39,868.

| Count | Actual first | Actual second | Net errors |
| ---: | ---: | ---: | --- |
| 10,000,396 | 272 | 39,795 | +72 and −73 |
| 10,037,086 | 273 | 39,941 | +73 and +73 |

One possible [shared triple](tests.csv),
rounded for display at d=.001045, is

    .14036681282878,  .14035182100443,  .13817561336217.

The first value sets the total wait to
40,068. All three need less than 92% of
the respective sensor allowances. The true
maxima may differ. Only the measured heights
reach the reader.

## The planned pair failed

We made an arithmetic error in the calculation
behind the [original plan](PLAN.md). The
first two peaks looked promising. At the last
one the accumulated difference was too large.

Write n,N for the two counts, w=40067 and
W=40214 for the two actual totals. Compare
the integer discrepancy 147n−(N−n)w.

| Pair | n | N | Discrepancy |
| --- | ---: | ---: | ---: |
| Planned | 10000150 | 10036838 | 43954 |
| Corrected | 10000396 | 10037086 | −18 |

The plan predicted 146. All three planned
trials failed. Below we show the entire
planned interval fails for that pair.

After the failure, take an even difference
of 36,690 instead. Round 36690w/147 to
the nearest even n. This gives the second
row. We also moved the lower end of the d
interval up from .001000 to .001030. With
the corrected counts the proposed first
height at .001000 would give a wait of
40,069. We kept the frozen plan and all
failed rows, adding n,N columns to separate
the two calculations.

## Why the corrected counts work

Take R=5/2, k=n/R, K=N/R, T=πR/2 and
F=exp(−T/2). As in the plan use no added
angle at the higher count and

    ψ(θ)=α sin θ,    α=π[2(1−n/N)−d]

at the lower count. Both integers are even.
The three offsets from the second low are

    u=0,272,40067,     U=0,273,40214,

respectively. The sine shifts all the peaks
by nearly the same fraction of a return.
We use this freedom to balance the discrepancy
at the middle peak against the other two.

### Center times and actual peaks

Over all tested parameters .016<α<.023.
The first four physical derivatives of ψ
are bounded by .01. The [unit phase check](../522-many/README.md#match-all-three-reports)
therefore applies. At T the added phase is
zero or positive. At each count the center
for half the count is at or before T.
That peak and all earlier ones are high by
[510](../510-quarter/README.md#a-smaller-error-through-time-four).
The next center is later than T by more than
3/K. Its peak is low. Use true heights up
to that point. Thus the measured second
low can have the index half the count plus
two on both launches.

For each offset pair put

    y=[π(2+u)−α]/k,   Y=π(2+U)/K,
    A=F exp(−y/2),     B=F exp(−Y/2).

The higher center is exactly at T+Y.
At T+y the lower phase misses its target
by α[cos(y/R)−1]. With phase speed at least
k−.25, the center lies within

    β=α y²/[2R²(k−.25)]

of T+y. Here y,Y<.032, so all required
swings end before time four. The envelope
has slope bounded by 1/2 in magnitude.
Thus 510's peak bound gives

    |H(n)−A|≤a=2/k²+β/2,      |H(N)−B|≤c=2/K²

for the true peaks at the selected returns.
The ratio (|A−B|−a−c)/(n^(−3/2)+N^(−3/2))
is a lower bound on the common noise
multiplier required for a match. We call
this G as in the plan.

### What went wrong at the last return

For both pairs we have the exact identity

    k(y−Y)/π=d+u−Un/N.

For the last return this is d minus the
integer discrepancy divided by N. At the
planned counts, for every d from .001000
through .001090 the absolute value exceeds
.00328. Therefore |A−B|>.135·.00328π/(2k)
by the envelope derivative. With y<.032
and α<.023 this gives G>2.7. Even the best
possible common last height costs too much.

### A full interval with the corrected counts

For n=10,000,396 and N=10,037,086 the
three values of uN−Un are exactly

    0,    −20716,    18.

Throughout .001030≤d≤.001090 this gives
|k(y−Y)/π|<.001092 at all three returns.
At d=.001045 the bound improves to .001047.
Choose the same report on both launches,

    b=F exp[−(y+Y)/4].

Each center envelope A,B differs from b
by at most F|y−Y|/4 since y,Y>0. Using
α<.02 on this interval, the fraction of
sensor budget required on either launch
is bounded above by

    N^(3/2) [ .14037π·.001092/(4k)+2/k²
                + .02·.032²/(4R²(k−.25)) ] < .97.

Using .001047 gives less than .93. The
three direct calculations at the central
value give the tighter .92 quoted above.

For the first report set z=π(1/K+d/(4k)),
so b₀=F exp(−z). The square of the raw
wait before rounding down satisfies

    400π/z ≤ 400π/(1−exp(−z)) ≤ 400π/z+400π.

This follows from z/(1+z)≤1−exp(−z)≤z.
Use the largest z for the lower bound and
smallest z for the upper. Both bounds lie
strictly between 40068² and 40069², giving
m=40068 and q=floor√m=200. The two sets
of waits in the opening table therefore
fit the 73-error limit. Constant offsets
through the corresponding peak measurements,
connected continuously at low brightness,
give the required readings on each launch.
Thus no reader using just this information
can promise recovery at 73.

## Controls and verification

All eight [controls](controls.csv) block
common reports at their fixed indices.

* On the planned pair the last height alone
  blocks all four. The middle height also
  blocks both lower d values. The first
  blocks both higher values.
* On the corrected pair, at d=0 or .000900
  the middle height blocks matching. At
  d=.001200 or .002090 both outer heights
  block it.

The control heights can change the nominal
wait. These tests compare the same physical
return indices throughout. They do not rule
out all other launches or waits.

The driver evaluates the target reports and
costs with 115 decimal digits. The checker
uses fractions and a 390-bit binary grid
as in [515](../515-stride/README.md#verification).
It verifies the phase signs at T+y and
T+y+β to enclose the lower-count peak.
The other phase center is exact. It checks
both the uniform bounds and the individual
peak budgets. With counts below 11 million
the smallest report deficit exceeds 10⁻⁷.
Amplification below 10⁴⁰, including display
rounding, leaves the numerical errors well
within both guards of 10⁻⁵⁵ and 10⁻⁵³.

Tables use d in millionths. Heights round
down in units of 10⁻³⁰. Cost upper bounds
round up and G lower bounds round down in
units of 10⁻⁹. Decisions use unrounded data.

    python run.py 526
    python -B experiments/526-boundary/check.py --details
