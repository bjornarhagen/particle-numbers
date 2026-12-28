# 655 · When does the pointer help?

**At a 2% chance of a switch per
comparison, the pointer beats the
best memoryless reader. At 10% it
does worse.** These are bounds on
the probability of a correct answer
after 128 earlier pairs, allowing
any pointer position before them.
They apply to the specified update
and signal error budget.

In particular, assume the receiver
read error |D−d| is at most .001
and write error |W−d| at most .002,
with exact pointer motion between
contacts. Let H denote the switch
probability. The following bounds
are rounded outward.

| H | Lower accuracy | Upper accuracy | Compared with 7/12 |
| ---: | ---: | ---: | --- |
| 0 | 63.413% | 63.969% | Higher |
| 2% | 60.156% | 60.855% | Higher |
| 10% | 57.354% | 58.179% | Lower |
| 50% | 56.057% | 56.943% | Lower |

The calculation uses all possible
histories with exact probability
weights. It assumes the error bounds
hold for every pair. In the
[654 table](../654-pointer/tests.csv)
the largest observed errors for
h=1/64 were below .000651 and
.001028 over 56 combinations.
This numerical check motivated
the budgets. It does **not** prove
those bounds on the differential
equations or a physical apparatus.

## What the instrument does

Use [650](../650-evidence/)'s two
laws for hidden noise q, label s
and input difference d=Y−X=s−q.
Use the levels of [654](../654-pointer/).
Each pair is drawn independently
given its regime. Initially A and
B are equally likely. After each
pair, independently switch to the
other law with probability H.

The pointer m is in [−1,1]. For
the fresh pair the reader reports
the sign of D+7/16+m/2 outside
±.5, or zero inside. Exact ties
miss. Only after that decision
does the pointer update to

    .95m+.05 cos(πW).

For exact integer readings D=W=d,
even d pushes up, odd d down.
Above m=1/8 the answers for d=−1
and d=0 both move up one step.
That helps in A and hurts twice
as much in B. The device needs
enough recent evidence to make
this trade worthwhile.

## How the guarantee is calculated

Alongside the true pointer, track
an auxiliary pointer on a grid
of step 1/Q with Q=4000. Start
this copy at zero, apply the ideal
even/odd update and round to nearest
after each pair, halfway away from
zero. This grid is an analysis tool.
The instrument does not need it.

If |W−d|≤f then

    |cos(πW)−(−1)ᵈ| ≤ π²f²/2 < 5f²     for f>0.

At f=0 the error is zero. Let
c=0, or 10/256 when the true state
also rounds to steps of 1/256.
The initial discrepancy from the
grid is at most one. Each update
reduces the old error by a factor
.95 and can add at most .05·5f²
from the signal, 1/(2Q) from the
analysis grid and .05c from state
rounding. Thus after n earlier pairs
the discrepancy is at most

    r=.95ⁿ + (1−.95ⁿ)(10/Q+5f²+c).

Let e bound |D−d|. If the grid
position is below 1/8−r−2e the
reader certainly uses the low
response. Above 1/8+r+2e it uses
the high response. For every budget
e<1/16, so the total additive shift
to d is strictly between −.125 and
1 even at the extremes of m.
Only d=−1,0 can change answer.

For a grid position in the uncertain
strip allow every vulnerable answer
to fail in the lower bound and
every attainable hit in the upper
bound. The correct weights per 120
fresh cases, summing over s and q,
are the same at each Y.

| True law | Low | High | Uncertain lower | Uncertain upper |
| --- | ---: | ---: | ---: | ---: |
| A | 52 | 72 | 40 | 84 |
| B | 88 | 48 | 40 | 96 |

For example, in A the two vulnerable
observations contribute 6 each when
low, 16 each when high. There are
40 hits outside those observations.
The uncertain upper bound allows
all 40+2·(6+16) possible hits.
These conservative bounds allow
errors to vary across inputs.

### Count the histories exactly

Conditional on A, parity pushes up
with probability 3/5 and down with
2/5. In B those weights reverse.
Keep one vector of probability mass
over the 8,001 grid points for each
current law. Start at the central
point in either case. One step is

    move each mass to its two rounded destinations
    weight the branches by the current parity probabilities
    mix the resulting vectors with weights 1−H and H

Because the transition is symmetric
and the two regimes stay equally
likely, the new vectors are the
distributions conditional on the
next true regime. Multiply by 500
per step for integer counts. Group
these counts by the two thresholds,
then apply the fresh reward table
and average the regimes. Both
conditional vectors must sum to
500ⁿ in integer units.

All statements concern population
accuracy for the **next** pair.
They do not promise that a given
path, individual law, or batch of
128 decisions will achieve those
fractions. The old pointer value
may depend on the entire preceding
path. For a longer stream one may
start the analysis at the beginning
of the last n pairs, with any old m.
With the same stationary regime
distribution, the guarantee carries
over without a reset.

## Additional challenges

For the [fixed-law windows](tests.csv)
these are the first lengths whose
lower bound exceeds 7/12, among
0 through 128. They suffice even
after an earlier switch if the past
n pairs and the fresh one share the
same law, with the two possible
laws equally weighted. An earlier
unsuccessful bound need not mean
the reader fails.

| Budget | e | f | True state rounding | First sufficient n |
| --- | ---: | ---: | --- | ---: |
| 0 | 0 | 0 | None | 48 |
| 1 | .001 | .002 | None | 49 |
| 2 | .011 | .012 | None | 54 |
| 3 | .042 | .040 | None | 103 |
| 4 | .052 | .050 | None | Unresolved |
| 5 | .001 | .002 | 1/256 | 58 |

Budget 3 was selected to cover
the larger h=1/8 numerical errors
in 654. Budgets 2 and 4 add .01
error in both channels. Budget 5
uses 513 possible stored positions.
Finer resolution costs more storage
but reduces the state error allowance.
At 128 pairs the unknown initial
state contributes less than .00141
to the error radius. The analysis
grid contributes at most .0025.

The [switching controls](controls.csv)
check 32,64,96 and 128 earlier pairs.
At H=2%, even budget 2 gives at
least 58.87% at n=128. Budgets
0–2 already give a gain at n=96.
At H=10%, budget 2 remains
inconclusive. At H=50% even budget
0 has upper bound 56.803% at n=128.
Every prediction in the [plan](PLAN.md)
passed. The H=10% loss for the
specified pointer leaves room for
other readers. [653](../653-switching/)
tested a reader told the hazard.

## Reproduction

Run `python run.py 655` and
`python -B experiments/655-window/check.py --details`.
The [driver](window.py) uses a
single vector and mirror symmetry
between A and B. It applies the
closed error formula and cumulative
weights. The [checker](check.py)
finds incoming branches for each
grid point, propagates both vectors,
builds the radius by recurrence
and locates cuts by integer search.
It computes rewards directly from
the two laws. All 846 rows matched
exactly. Divide category counts by
den and the final two columns by
240·den. The exact arithmetic
checks the counts. The link from
signal errors to those counts is
the mathematical argument above.

**Subsequent check.** The interval
calculations in [659](../659-enclosure/)
have now certified the D and W
budgets over all 56 allowed inputs
at each of the two contact widths.
Thus the signal assumptions hold
for that ideal model with exact
launches, clock and reversal of
the read impulse. The hardware
and error model remain assumptions.

[Topic guide](../../ADAPTATION.md) · [Sources and methods](../../SOURCES.md#study-655)
