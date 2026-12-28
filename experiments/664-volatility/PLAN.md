# 664 · Can a reader tell how often the law flips?

Before adapting the pointer of
[661](../661-delayed/), the project asks how much unlabeled
experience reveals **about the
flip rate itself**. This is a
different target from the fresh
label or the current law. Test
the information available and
a possible sensor without a
wave solver.

## Observation contract

Use the A,B laws in
[650](../650-evidence/), equal
initial law probabilities and fresh
independent Y=4.31,…,11.31 by ones.
Each transition independently
flips the law with probability H.
Test slow S=.002 vs fast F=.20.
Keep .005/.15 and .01/.30 for
later. Give equally likely hypotheses.
Observe either d=s−q or x=(−1)ᵈ
at each step, with no labels,
hazard cue, resets at changes,
law signs or change times. Timing
and block phase are identical
between hypotheses. The task is
to name the rate from history
alone, with half credit at ties.

## Best possible short decisions

Use n=1,2,4,8,16,32,48,64, source
0 parity or 1 full d grouped by
absolute value. For known=0 give
no earlier evidence. For known=1
reveal the law immediately before
the n samples, then transition
under the tested H before each
sample. This is an upper control
for an unexpected change after a
common past, with the test start
given. Average over the previous
law in both cases.

Enumerate exact likelihoods for
parity through n=16 and full d
through n=8. For every n bound
the best accuracy above by

    min(1, .5+.25√E₀[(L_S−L_F)²]).

Take independent samples from the
equal mixture of emission laws
as the reference for L. Include
the revealed law when applicable.
Derive a product-chain calculation
for this second moment, and explain
when clocks or raw levels leak
information. In tests.csv record
32 rows ordered by n,source,known

    n source known optimal upper

Use −1 where optimal is not
enumerated.

## A causal sensor and a reversal

On each disjoint block of 64
parity signs record 1 if their
sum has absolute value at least
12, else 0. In the last m blocks
use the fraction of 1s. Guess
slow above 3/8 and fast below.
Test m=1,2,4,8,16. Compare with
the exact likelihood rule on
these bits under constant hazards
and with that on 32m disjoint
adjacent parity agreement bits.
Prove independence where used.
Check sign inversion, time
reversal, indistinguishable
law paths and changes only at
block boundaries as controls.

Use the same fixed threshold
after an unannounced rate change.
Let k=0,…,2m count how many
**half blocks** at the end have
the new rate, applied before
each new observation. No reset or
announcement reaches the sensor.
Report the chance of a slow call
for both directions SF and FS.
The endpoints include unchanged
rates. Compare the transient of a
second proposed sensor, the square
of the pointer u′=.95u+.05x.
Start this pointer in stationarity
under the old rate. Measure its
**expected square**, without
assuming a single square equals
that expectation.

In controls.csv record 67 rows
ordered by m,k

    m k bitS bitF optimal adjacent callSF callFS squareSF squareFS

bitS and bitF are single-block
probabilities under constant rates.
Both accuracy columns compare
constant rates. Save probabilities
and moments in both tables in
10⁻¹² units rounded down except
upper rounded up.

## Predictions and rejection tests

* Expect no information from one
  sample without a prior law.
  Predict full d beats parity at
  n=8, and even with a revealed
  previous law the best eight
  parity samples give under 65%.
* Predict bitS>bitF. At 1024
  samples expect over 90% accuracy
  for the fixed block rule but
  under 60% even for optimal
  decisions on adjacent bits.
  Report both conditional errors.
* Predict equal slow-call chances
  for reversed rates at half a
  window with even m, and a lag
  after reversal. At m=1 expect
  a difference because 31 old
  and 32 new transitions enter
  the split block.
  Predict the expected square
  moves halfway to the new value
  before 64 samples. Examine the
  difference between mean response
  and actual decision accuracy.

Use independent exact integer or
rational calculations for all
cells, including outward rounding
of the upper bound. Check mass,
symmetries and the upper bound
against enumerated optima. Report
every failed prediction.
