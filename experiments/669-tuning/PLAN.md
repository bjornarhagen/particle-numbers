# 669 · Can a better fixed threshold explain the result?

The project proposed a stronger
digital comparison for 667. This
plan uses its design before seeing
any of its scores. A normalized
pointer with a freely chosen
threshold might already perform
as well as varying retention.
Try a second control that keeps
one retention but can switch the
threshold with the same cue.

## Paired streams

Follow the [667 plan](../667-switchboard/PLAN.md)
exactly for arms 0 through 3.
Add arm 4 with rates 2,200 per
thousand and fresh seeds 669301
through 669316. For each arm, run
j=1 and 16. Each seed uses four
paths of 4096 steps crossing
initial A,B and slow,fast, with
the same draws in every path.
Restart random.Random(seed).
At t=0 and every later step draw
randrange with sizes 2048,1000,8,
3,40 in that order. Ignore the
Y draw after consuming it.
For t>0 first switch rates if
draw one is below j. Next switch
laws if draw two is below the
current rate. Form s from draw
four minus one and q in increasing
order from draw five using weights

    A  1 16  6 16 1
    B  4  4 24  4 4.

Observe d=s−q. Use only parity
x=+1 for even, −1 for odd to
update memory after answering.
All answers use the **old**
state. Use only conditional scores
against fresh s,q with that law,
120 units per query. Low is sign d,
high changes d=−1,0 to 0,+1.
Neither sees law or rate.

## Calibration once for all rates and dwells

Pool arm 0 at j=1 only. Sweep

    k = 1,…,32,40,48,64,80,96,128,160
    c = 1−k/320
    z′ = c z+(1−c)x     starting at zero
    t = 0,…,64 in units 1/128, or 65 for never

Predict high when z>t/128 unless
disabled. Histogram z before
updating. Split counts by cue
v>.040 and law. Use 667's

    u′=.95u+.05x
    v′=.998v+.002(u′)²

from u=0 and v=.040. Cue=0 at
equality. Select a fixed k,t
and separately a fixed k with
two thresholds t₀,t₁ according
to cue 0,1. Maximize total
training conditional hits in each
family. Break ties by smallest
lexicographic (k,t) or (k,t₀,t₁).
Apply each winner unchanged on
all arms and both dwells.

## Tests

Use the following 667 controls.

* 0 always low.
* 7 adaptive, m starts at zero.
  Predict high for m>1/8. Then
  m′=a m+.0125x with old v,
  f=clip((v−.030)/.020,0,1)
  and a=.8+.1875 f²(3−2f).
* 11 high iff cue=1 and z>1/8
  at k=4.
* 204 fixed k=4,t=16.

Add 900 fixed winner and 901
two-threshold winner. Save
tests.csv with 960 rows ordered
by arm,j,seed,rule and columns

    arm j seed rule k t0 t1 cases onA onB expected

Use k=t0=t1=−1 for 0 and 7.
For 11 use t0=65,t1=16. For
fixed rules repeat the threshold.
Cases=16384 per row. Count high
calls under each law onA,onB
and total conditional hit units.
Save controls.csv with 5148
training rows ordered by k,cue,t
and columns

    k cue t casesA casesB onA onB expected

## Predictions and failure criteria

Primary comparison is 900 minus
7 on arm 4 at j=1. Predict the
freer fixed rule comes within
.0005 absolute accuracy of 7 or
beats it. That tolerance is five
extra answers in 10,000. Report
the signed paired mean and its
standard error across 16 seeds.
For a convincing match require
mean minus two standard errors
above −.0005. Treat a crossing
band as inconclusive. This is a
descriptive test on the chosen
seeds. No guarantee for all streams.
Predict 901 beats 7 there and
expect a smaller benefit from the
cue for j=16. Include every arm
and reversal without retuning.
Keep all dependent paths within
their seed. Do not count matching
seeds across arms as independent.

Use independently written standard
Python implementations for paths,
updates, selection and conditional
rewards. Require exact agreement
on all integer table entries.
Check binary64 cut distances within
10⁻¹². Resolve near fixed thresholds
by exact rational arithmetic,
including ties. For the cue or
adaptive comparison near a cut
except initial v=.040 recompute
at higher precision and report
any ambiguity or changed action.
Charge the supervised calibration,
memory, cue and arithmetic. This
is a digital comparison.
