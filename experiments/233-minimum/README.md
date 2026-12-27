# 233 · Seven readings for one turn count, ten for full precision

**Seven readings suffice with exact data. Ten suffice with the
largest error allowance available from all 55 readings.** Both
counts are necessary on sufficiently long rings in this family.
The seven here counts measurements. Their longest window still
spans ten slots.

Use the [148](../148-mixed/) wave and its winding **at grid tick
2,100**. Starts of groups lie 11 to 18 slots apart on a ring of n≥69
slots. Each group marks offsets 0,2,6 for + or 0,4,6 for −. The
observer knows n and picks pairs 1≤t≤s≤10 before seeing any
readings. Each pair gives the mean of

    [hᵢ(s)/s]² [hᵢ(t)/t]

over all endpoints i, where hᵢ(s) counts marks in s slots ending
at i. Errors can differ arbitrarily across readings. Multiplying
by n s² t gives the raw count Y(s,t) plus its scaled error.

## How much error can the observer afford?

| Readings | Error per mean must be below | Exclusion pairs | Necessity proved from n |
| ---: | ---: | ---: | ---: |
| 6 | Ambiguous even with exact data | 228 | 87,647 |
| 7 | 1/(700n) | 286 | 94,760 |
| 8 | 1/(600n) | 794 | 5,459,202 |
| 9 | 1/(384n) | 686 | 15,714,460,997 |
| 10 to 55 | 1/(300n) | 1 | 73 |

The positive guarantees hold for **every n≥69**. At and above the
listed starting lengths, equality in the error bound can already
create ambiguity, **for any choice of that many readings**. The
lengths suffice for these proofs. They can be very loose, especially
when large integer solutions arise from successive eliminations.
We make no claim that the tradeoff begins this late.

## Why seven?

All 55 means, after undoing their scaling, and the desired winding
are [integer rows](readings.csv) on thirteen counts of short mark
patterns. For **exact** data the cheapest possible forecast is the
shortest rational linear combination of these rows giving W.

Why can a nonlinear decoder do no better? If the chosen rows do
not span W, solve the homogeneous equations over the rationals
to find a direction invisible to all chosen rows that changes W.
Clear denominators. The [signed gap construction](PLAN.md#thirteen-coordinates-with-arbitrary-integer-differences)
realizes **any** such integer direction as the difference of two
actual rings at each sufficiently large common length. Both
observations then coincide.

Start with just the last three columns of the table. Only width ten
can see them. The target there is (0,1,−2), and the available rows
are

| Short width t at s=10 | Last three entries |
| --- | --- |
| 1,2 | (3,2,0) |
| 3 through 7 | (3,2,2) |
| 8,9 | (3,4,0) |
| 10 | (6,6,0) |

So one must use a row with t from 3 through 7. With just two
width-ten rows the only option is to subtract that row from half
the last one. The earlier columns still carry contributions from
other patterns. Canceling all of them takes at least seven readings
in total, even allowing more than two of width ten. The finite
[exclusion proof](#why-the-exclusions-cover-every-choice) below
checks that last step. There is no reason here to expect seven as
a universal memory length.

## Simple decoders found after scoring

The [search](search.csv) used integer feasibility to certify the
guarantees. The following shortcuts explain the resulting menus.
Write Aₛ=Y(s,1), Lₛ=Y(s,s) and m=Y(1,1), the
number of marks. For the best seven, summing the thirteen columns
with these coefficients gives

    2W = 2Y(7,2) − 2Y(7,3) + 2Y(8,5) − L₈
         − Y(10,3) − Y(10,7) + L₁₀.

1. Round Y(7,2), Y(7,3), Y(8,5), Y(10,3) to the nearest integer.
   Each raw error is below 320/700.
2. Round L₈ and L₁₀ to the nearest multiple of six. Cubes agree
   with their bases modulo six, so Lₛ≡sm modulo six. Here s is
   even and m is a multiple of three. Errors are below three.
3. Round Y(10,7) to the parity of Y(10,3) by the formula for 2W.
   Its raw error is below one. This is tight. The 202-slot pair
   in [control 88](controls.csv) differs by two here, agrees on
   the other six, and gives windings −1 and 0.

The original seven-reading pilot in the [plan](PLAN.md) also
works but tolerates errors only below 1/(810n). A separate
99-slot control makes all seven **pilot** readings coincide.
W is then unchanged even though the coefficient c₇ in [193](../193-forecast/)
differs by two. Recovering W can discard information needed to
reconstruct those coefficients.

For eight through ten use the plan's identity

    2W = L₁₀ − L₉ + 2A₉ − 2Y(10,3) − 4A₆/3
         + 2Y(8,3) − 2Y(7,3) + 13m.

Every one of these menus includes m,A₆,A₉,Y(7,3),Y(8,3),Y(10,3).
Here are the remaining pairs, with the endpoint counts to add
after reading each pair. These equalities use the absence of
adjacent marks and the left-right endpoint sum in the
[rounding proof](PLAN.md#compute-the-integer-from-the-measurements).

| Budget | Extra endpoint counts | L₉ | L₁₀ |
| ---: | --- | --- | --- |
| 8 | None | Y(9,8)+A₉ | Y(10,10) |
| 9 | A₁₀ | Y(9,8)+A₉ | Y(10,8)+A₁₀+A₉ |
| 10 | A₈,A₁₀ | Y(9,7)+A₉+A₈ | Y(10,8)+A₁₀+A₉ |

Round the endpoint counts and Y(7,3) first, to nearest integers.
Round each Lₛ to residue sm modulo six after adding the indicated
exact counts. The raw errors before rounding Lₛ are below three.
For the two remaining terms use

    Y(8,3) ≡ A₈ + Y(7,3) + m,      Y(10,3) ≡ A₁₀ + A₉ + A₈ + m
                                              (modulo two).

* At eight, both are within half a unit of the correct integer.
* At nine, round Y(8,3) to an integer. This reveals the missing
  A₈ parity, hence the parity of Y(10,3). Its error is below one.
* At ten, both parities are known and both errors are below one.

## Why the exclusions cover every choice

For each budget, the [witness table](witnesses.csv) lists integer
differences d that change W. A reading detects d if the absolute
difference of its means exceeds twice the proposed error bound.
A working set of readings at equality must detect every witness.
Otherwise every measured midpoint is compatible with both rings.
The checker tests all 55 candidates by branching over ways to
detect a still missed witness. No set within budget succeeds.
For the last row of the summary table, one witness evades even
all 55 readings.

To see why this works at a *known* n, split a signed count of
transitions between + and − into two nonnegative tables. Add
the same transitions to both to make closed walks possible.
Then identical + to + loops fill any extra length of at least
22. The total count of each reading changes equally on both
sides. Taking the largest required starting length over the
finite table proves the exclusion even if the observer chooses
different readings at every n.

## Recheck and limits

Use `python run.py 233` to regenerate and
`python -B experiments/233-minimum/check.py` to verify.
The checker counts endpoints directly for each possible signed
gap, contracts the integer equations one at a time, and checks
all 1,995 witnesses. It also assembles [literal rings](controls.csv)
for one attaining pair per budget and the same-W control. The
272 smaller one- and two-group tests check the counting and
rounding only. They fall outside the stated range n≥69.

There is no choice of a second reading based on the first here.
The result concerns fixed menus, independent bounded errors,
and this specific family at a single tick. For the earlier
history see [193](../193-forecast/). The link to winding relies
on the transfer and replay of [148](../148-mixed/), with no new
wave simulation in this study.
