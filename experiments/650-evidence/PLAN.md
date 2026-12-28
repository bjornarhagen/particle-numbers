# 650 · When should the reader change its mind?

An exploratory project note proposed two
noise laws after the decoder test
in [647](../647-decoder/). Check
how much unlabeled experience can
help, and whether hidden changes
can make that experience harmful.
This benchmark receives exact input
pairs. It includes no wave solver.

## Contract

Choose A or B equally. In a fixed
regime take independent comparisons.
On each, draw Y uniformly from
4.23 through 11.23 in steps of one,
s uniformly from −1,0,1, and noise
q independently in the regime.
Use these integer weights over 40.

    q   −2  −1   0   1   2
    A    1  16   6  16   1
    B    4   4  24   4   4

Expose X=Y−s+q and Y, or equivalently
d=Y−X and Y. Predict the fresh s.
No past s, q, or future observation
is supplied. Readers know the design
and distributions. Only the requested
oracle knows the current regime.

Use two policies on the current d.
For |d|≥2 both return its sign.
For |d|=1 policy A returns zero
and B its sign. At zero A returns
+1 (ties with −1 under A), B zero.
Choose between them before seeing
the fresh d. Test against the best
decision even with access to all
past and current pairs. Also bound
leakage through X alone or Y alone.

## Tests

Let L be the likelihood of past d
values under A divided by that
under B. Let S count even past d
minus odd past d. Use

    n=0,1,2,3,4,5,6,7,8,12,15,16,24,31,32,48,63,64

independent past comparisons. At
each n, route to A as follows,
otherwise B. Leave ties at B.

0. Never (memoryless).
1. Always.
2. Exactly on A (regime oracle).
3. L>2.
4. L>1 (guess the regime first).
5. S≥2 (posterior from parity alone).
6. S>0 (majority).
7. Likelihood ratio of the **signed
   sum** of all past d above 2.
8. Only the latest d has likelihood
   ratio above 2. For n=0 use B.
9. Observe one past d and count it
   n times as if independent, then
   use rule 3. For n=0 use B.

In tests.csv write 180 integer
rows ordered by n then rule

    n rule den onA onB correct

Use den=120ⁿ. Save conditional
probabilities of choosing A when
the true current regime is A or
B, multiplied by den. Save the
overall correct probability times
240 den. Keep exact numerators.

## Switches and controls

Give eight earlier comparisons,
then t=0,…,16 more in the current
regime before the fresh query.
Modes for the first eight

0. Same regime, keep history.
1. Opposite regime, keep history
   without knowing of the switch.
2. Uniform independent regime held
   fixed through those eight. Keep
   history unaware of the break.
3. Opposite regime, reset after
   eight (supplied change point).
4. Opposite regime, told to reverse
   the first eight likelihood factors
   but never told which regime.

Compare rules 3 and 5 only. For
rule 5 reversal negates the old S.
Write 170 integer rows to
controls.csv sorted by t, mode, rule

    t mode rule den onA onB correct

Here den=2·120^(8+t), retaining
the factor two for the independent
regime coin in every mode. All
probabilities use the same conventions
as tests.csv. The fresh query is
never included in n or t.

## Predictions and checks

* Verify equal support, zero mean
  and unit variance of q. At d=1
  expect 16/23 unchanged in A and
  24/32 increase in B. Check best
  memoryless accuracy 7/12, regime
  oracle 17/24 and best single
  X score 5/12 under either law.
* Predict rule 3 optimal even among
  full-history readers. Expect gain
  1/480 over memoryless at n=1.
  Predict rule 6 loses accuracy
  there. Expect rules 3 and 5 to
  reach the oracle in the limit
  and 3 to outperform 5 at n=64.
  Test the signed sum and repetition
  as alternatives. Do not assume
  grouping a repeated sample as new
  evidence is legitimate.
* Expect hidden reversal to make
  retained histories worse than no
  history at t=0. Measure the first
  recovery and cost through t=16
  relative to reset. Expect no
  initial benefit from an unrelated
  history. Compare known reversal
  and reset. Count weighted cases,
  not independent observed trials.

Use exact integer arithmetic. Check
every cell by a separate implementation
of observation counts, history
updates and fresh decisions. Verify
the full-data upper bounds directly.
No shared scoring or update code,
no rounding tolerance. Report any
prediction failures.
