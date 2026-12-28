# 667 · Should the reader change how quickly it forgets?

The project proposed smoothing
the squared parity pointer from
[664](../664-volatility/) to control
the retention of another pointer.
Test a fixed design against fixed
memories, changing the read threshold
instead and causal probability
readers. This is arithmetic. The
wave comparison in 668 shares the
first four fresh seeds.

## Paired histories

Run 4,096 observations for each of
four paths per seed. Use every
combination of starting law A or B
and starting rate slow or fast.
Use random.Random(seed) restarted
per condition with shared draws
across all four paths. At t starting
from zero always draw in order

    rate_draw = randrange(2048)
    law_draw = randrange(1000)
    Y = 4.31 + randrange(8)
    s = randrange(3) − 1
    quantile = randrange(40)

Except at t=0 first flip slow↔fast
if rate_draw<j, then flip A↔B if
law_draw is below the current rate
in thousandths. Take j=1 or 16,
mean dwells 2048 or 128. Map the
quantile to increasing q=−2,…,2
with weights (1,16,6,16,1) in A
or (4,4,24,4,4) in B. Set d=s−q
from the pair X=Y−d and Y. Use

    arm   slow fast      seeds inclusive
     0      2   200      667101…667116 training
     1      2   200      667201…667216 fresh
     2      5   150      667201…667216 held out
     3     10   300      667201…667216 held out

Each clock tick has one of each
law and rate combination. No
reader sees another path, the
labels, true laws, rates or change
times except as explicitly marked.

## Before observing the next example

Predict by ordinary cuts ±.5 on
d+7/16+m/2 using the **old** m.
Only when m>1/8 do d=−1,0 move
to the next higher label. Call this
high, else low. All readers use
these same two actions. Score the
actual example and weighted hits
on every possible fresh s,q for
that history and law. Only then
advance with the observed parity
x=(−1)ᵈ or d where specified.

Initialize m=u=0 and v=.040.

    r=clip((v−.030)/.020,0,1)
    a=.8+.1875 r²(3−2r)
    m′=a m+.0125x
    u′=.95u+.05x
    v′=.998v+.002(u′)²

All right sides use the old
values except u′ in the last
line. Count a slow call when
v>.040 before updating, else
fast. No training of this design.

## Readers

0. Always low, including reset.
1. High iff current law A is
   supplied by an oracle.
2. Probability of A from parity
   history under the correct two
   rates and j. Carry the joint
   distribution of rate and law.
   Use high for odds above two.
3. Same, always assume arm 0 rates
   with the correct j.
4. As 2, with full d history.
5. As 2, told the current rate
   at each step. Mix laws at the
   supplied rate, no rate inference.
6. High after three consecutive
   evens, the four-state example
   of [662](../662-cutoff/).
7. Adaptive design above.
8. Reverse the cue by using 1−r.
9. Supply the actual rate for
   r=1 if slow, 0 if fast.
10. As 7 but with input gain 1−a
    instead of .0125.
11. Keep a=.9875 and gain .0125.
    Require both m>1/8 and a
    slow call to take high.

For each k=4,…,32 and 64 use
fixed retention c=1−k/320 and
zero initial state.

* 100+k uses m′=c m+.0125 x.
* 200+k uses m′=c m+(1−c)x.
* 300+k uses the same state as
  200+k. Read m times .0125/(1−a)
  with a from the adaptive cue.
  This changes only the threshold.
  The factor matches the steady
  response of 7 to a constant
  input with the cue held fixed.

Select the best fixed reader among
100+k and 200+k by conditional
accuracy on arm 0, separately per j.
Select the best changing threshold
among 300+k in the same way. Break
ties by smallest ID. Keep both
choices for all fresh arms. Also
report the best grid values in
hindsight. This covers a specified
grid, not every fixed rule.

## Tests and outputs

In tests.csv write 13,056 rows
ordered by arm,j,seed,rule

    arm j seed rule cases onA onB hits expected

Use cases=16384, onA and onB for
numbers of high calls in A and B.
Divide hits by cases and expected
by 120·cases. In controls.csv pool
seeds for rules 0…11 and 104,116,
204,216,304,316. Write 1,728 rows
ordered by arm,j,fast,age,rule

    arm j fast age rule cases onA onB hits expected slowCalls

Use fast=0,1 for the current rate.
Age 0 means no rate change yet.
Groups 1…5 cover 0…31,32…127,
128…511,512…1023,1024+ steps
since the last change, zero on
the change itself. Include empty
groups. slowCalls tracks the same
v>.040 in every rule for diagnosis.

* Primary comparison on arm 1
  at long dwell. Predict 7 beats
  the best training-selected fixed
  reader in mean conditional hits.
  Report the paired difference and
  standard error across seed totals.
  The four paths and time points
  within one seed are dependent.
* Expect a smaller difference with
  short dwell and lower rate-call
  accuracy soon after a change than
  deep in a dwell. Challenge the
  advantage with reversed feedback,
  normalized gain and a simple
  varying threshold. Do not assume
  retention control itself is needed.
* Report both unseen rate pairs
  without retuning, including any
  reversals or failures. Compare
  to probability readers, the
  digital counter and oracle cues.
  No extrapolation to hardware.

Use independent implementations
of random draws, history updates
and action rewards. Require exact
agreement for all counts. Check
all state and probability decisions
for distances within 10⁻¹² of
their cuts, except initial v=.04.
If any are that close investigate
with higher precision. Record
failures and numerical changes.
