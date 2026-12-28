# 655 · Can a finite window guarantee a gain?

After [653](../653-switching/) and
[654](../654-pointer/), bound
population accuracy without sampling
or assuming a favorable initial
memory. The project proposed
bounding errors around a discrete
update with exact probability mass.

## Instrument and uncertainty

Use 650 laws A and B. Earlier and
fresh comparisons are independent
given their regimes. Take Y over the
654 levels, s uniform and d=s−q.
Begin the window with arbitrary
m in [−1,1]. Score the fresh label
using D+7/16+m/2 with cuts ±.5
and ties counted wrong. After each
comparison the device uses

    m′=.95m+.05 cos(πW).

Assume total |D−d|≤e and |W−d|≤f
for **every** pair including any
sensor error. Test these budgets.

    index       e        f       extra state rounding
      0         0        0                none
      1       .001     .002               none
      2       .011     .012               none
      3       .042     .040               none
      4       .052     .050               none
      5       .001     .002               1/256

Rows 1 and 3 enclose the inspected
[654 table](../654-pointer/tests.csv)
at h=1/64 and 1/8, respectively.
Rows 2 and 4 add .01 uncertainty
in both observations. The last
row rounds m after every step to
the nearest multiple of 1/256.
These are conditional statements
about the instrument. Numerical
agreement with the budgets cannot
prove the physical error bounds.

## Exact probability calculation

Use an auxiliary grid i/Q, Q=4000,
started at zero. Apply the update
with parity ±1 and round to nearest,
half ties away from zero. For the
actual pointer at step n bound the
distance to its grid copy by

    r=.95ⁿ + (1−.95ⁿ)(10/Q+5f²+c)

where c=10/256 only for index 5
and zero otherwise. The old m can
depend on any earlier history. The
current errors may be adversarial.

If i/Q is below 1/8−r−2e, use
the low response. Above 1/8+r+2e,
use the high response. In between
including ties allow every vulnerable
decision to fail for the lower bound
and every attainable success for
the upper bound. Check these bounds
over all possible fresh inputs,
using |m|≤1. Require e<1/16.

Start with equal regimes. After
each observation, before the next
query, flip independently at hazard
H percent. With H=0 this tests n
consecutive past examples from the
fresh regime, even immediately after
an earlier change. At H>0 include
all switch histories, with no reset.

## Output

Use tests.csv for H=0 and n=0,…,128.
Use controls.csv for H=2,10,50 and
n=32,64,96,128. Include each budget.
Order by H,n,budget. Write 774 and
72 integer rows respectively

    H n budget den lowA highA lowB highB lower upper

Use den=500ⁿ. For each true fresh
regime, save conditional probabilities
of the low and high categories times
den. Remaining mass is uncertain.
Save accuracy bounds over both
regimes times 240·den. Compute
everything exactly with independent
integer implementations. Check
normalization, decisions and every
cell with zero tolerance.

## Predictions

* Expect at least one window n≤64
  to certify more than 7/12 correct
  at H=0 for budgets 0,1,2. Report
  first successful lengths and how
  the guarantee extends to longer
  runs. Challenge the long pulses
  and state rounding separately.
* At H=2 predict a lower bound above
  7/12 at n=128 for budget 1. At
  H=50 expect the **upper** bound
  below 7/12 at n=128 for budget 0.
  Report H=10 and every failed
  prediction. An inconclusive bound
  cannot establish a device failure.
