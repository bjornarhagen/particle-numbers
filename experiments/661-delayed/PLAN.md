# 661 · Does the later read help under switching?

The project asked whether
[657 mode 2](../657-feedback/),
which keeps the read reaction,
still beats the memoryless bound
when the law can switch. Compare
[654](../654-pointer/) on the same
population and error budgets. Use
the exact counting approach of
[655](../655-window/) with two
different thresholds for the late
reader. No simulated trajectories
or previously saved tables as inputs.

## Inputs and protocol

Use the original A and B laws of
650, fresh Y=4.31,…,11.31 by ones
and d=s−q. Start with equal regimes.
After each comparison switch with
probability H percent, independently
of all earlier choices. Include all
switch histories. Begin with any
r in [−1,1] at the specified phase.
For delayed reading also require
|b|≤3·10⁻⁶ as in 657. At h=1/64
use the fixed schedules and
reciprocal impulses of 654 and 657.
Only the immediate schedule has
an inverse read.

Let a=.95. Both take

    r_new=a r+(1−a)cos(πW).

Use a signed raw comparison D
and ordinary cuts ±.5 on

    0  D + 7/16 + r/2
    1  D + 7/16 + r_new/2.

Mode 1 therefore uses the current
input before predicting. Exact
ties miss. D for mode 1 is the
velocity just before the later
read divided by 2δh. In mode 0
it is minus the release velocity
in the same units. Use f for
|W−d| and e for |D−d| including
sensor error on vulnerable inputs.

    budget     e        f
      0        0        0
      1       .003     .002
      2       .013     .002
      3       .001     .002
      4       .011     .002

Budget 0 is ideal arithmetic.
Use the 657 bounds for 1 and add
.01 error on the final score only
for 2. For 3 and 4 prove the
sharper .001 bound on d=−1,0
by cancellation in the release
displacement. For all other d,
.013 suffices. If this proof fails,
report 3 and 4 as conditional.

## Enclosure

Apply the auxiliary grid method
of 655 with Q=8000, nearest rounding
and half ties away from zero.
After n past pairs the grid copy
z tracks the earlier pointer with

    |r−z|≤R=aⁿ+(1−aⁿ)(10/Q+5f²).

Separate the fresh d=−1 and d=0.
For each d the effective pointer
center and radius are

    0   z                       R
    1   a z+(1−a)(−1)ᵈ          a R+(1−a)5f².

If center + radius + 2e < 1/8
classify low for that d. If
center − radius − 2e > 1/8
classify high. In the remaining
strip allow every vulnerable answer
to miss for the lower bound and
all possible successes for the
upper bound. Sum separately at
both fresh differences.

## Tables and predictions

Use tests.csv for mode 1 and
controls.csv for mode 0. In each
take every H=0,2,10,50 and
n=128,256 at all five budgets.
Write 40 integer rows per file,
sorted by H,n,budget

    H n budget den lowA highA lowB highB lower upper

Use den=500ⁿ. For each fresh
regime record the **sum** of the
two low probabilities times den,
and likewise for high. Divide
the last two columns by 240·den
to recover accuracy bounds.

* For delayed reading expect a
  lower bound above 7/12 at H=0,2
  for budget 1 and both lengths,
  and an upper bound below 7/12
  at H=50. Expect a loss at H=10
  in ideal arithmetic. Challenge
  each claim with the other budgets.
* Compare the two modes on identical
  budgets. Overlapping bounds do not
  settle which has higher accuracy.
  Report any unproved or failed
  predictions. These are probability
  guarantees for the model with
  exact timing and preparation.

Use two separate integer calculations
and check every row exactly. Include
state normalization, history weights
and independent fresh reward checks.
