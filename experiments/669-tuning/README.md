# 669 · One fixed memory beats the adaptive reader

**Changing how quickly the pointer
forgets was unnecessary here.** On
the new long-dwell seeds the
adaptive program scored 59.904%.
One fixed memory with a calibrated
threshold scored 60.533%. Letting
a second signal choose between
two thresholds raised this to
60.726%. Both beat the adaptive
program on all 16 paired seeds.

The two-threshold program won
when the switching rate stayed
the same for a long time. On the
same seeds with short dwells it
fell behind the single threshold.
We chose the thresholds
using training histories with
known hidden laws. These readers
do no further fitting on new data.

## What was built in

Keep [667](../667-switchboard/)'s
task and four paired paths per
seed. A hidden law A or B can
flip at one of two rates. Another
coin changes that rate. From
d=s−q predict the label s. The
low action returns sign d. The
high action changes just d=−1,0
to 0,+1. Every choice of action
is made **before** the current
input. Afterwards store only its
parity, x=+1 for even or −1 for
odd, through a weighted average.

    threshold = t
    if using_cue and v > .040:
        threshold = other_t
    action = high if z > threshold else low
    z = c*z + (1-c)*x
    if using_cue:
        u = .95*u + .05*x
        v = .998*v + .002*u*u

Start z=u=0 and v=.040. The
adaptive reader 7 instead uses
the old v to vary retention from
.8 through .9875, adds .0125x
and always tests against 1/8.
See the [plan](PLAN.md) for the
curve and exact stream generation.

| Rule | Retention | Threshold at v≤.040 | Threshold at v>.040 |
|---|---:|---:|---:|
| 0 | None | Never | Never |
| 7 | Varies | 1/8 | 1/8 |
| 11 | .9875 | Never | 1/8 |
| 204 | .9875 | 1/8 | 1/8 |
| 900 | .9875 | 13/128 | 13/128 |
| 901 | .98125 | 20/128 | 7/128 |

Only 900 and 901 were fitted
here. Rule 900 needs only z.
Rule 901 uses z,u,v, just as
7 uses three real values. It
uses one fixed retention even
when it changes its threshold.
Its two thresholds and retention
were selected together. Comparing
900 with 901 includes the slight
retention change between the two
programs.

## One calibration and two tests of transfer

Use arm 0 with mean dwell 2,048
only. The 16 seeds generate
262,144 history positions. At
each position score every possible
fresh label and noise by its
probability under the current law.
The reader never sees that law.
The evaluator uses it both to
fit and to grade. Of 120 units,
high earns 72 in A and 48 in B.
Low earns 52 and 88. Thus total
extra hits in these units equal

    20 × high calls in A − 40 × high calls in B.

At each of 39 retentions count
how many old z values exceed
each of 65 thresholds plus never.
Use [counts](controls.csv) split
by law and cue. Choose the best
single threshold or best pair
for each retention and then the
best overall. That covers 2,574
and 169,884 possible programs,
respectively, sharing the same
39 pointer histories per input.
Fix the winners once, even for
the very different 128-step
mean dwell.

The table shows extra correct
answers per 10,000 above 7/12.
All scores are conditional
expectations on sampled histories.
Each rate pair gives the slow
and fast chances of a law flip
per thousand queries. Arm 0
short reuses training seeds with
changed dwell. Arms 1,2,3 share
the same separate seeds. Arm 4
has wholly new seeds at the
original rates.

| Arm | Rates | Mean dwell | 7 | 11 | 204 | 900 | 901 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 training | 2, 200 | 2,048 | 163.0 | 201.3 | 217.2 | 223.1 | 236.7 |
| 0 | 2, 200 | 128 | 58.5 | 92.8 | 121.8 | 127.3 | 119.8 |
| 1 | 2, 200 | 2,048 | 185.6 | 216.0 | 224.2 | 230.2 | 247.6 |
| 1 | 2, 200 | 128 | 52.7 | 103.4 | 134.8 | 143.7 | 134.5 |
| 2 | 5, 150 | 2,048 | 127.8 | 149.4 | 154.0 | 156.7 | 187.1 |
| 2 | 5, 150 | 128 | 38.7 | 76.5 | 98.7 | 100.8 | 104.9 |
| 3 | 10, 300 | 2,048 | 56.6 | 77.7 | 79.0 | 75.9 | 107.2 |
| 3 | 10, 300 | 128 | 12.5 | 26.4 | 47.8 | 44.7 | 39.6 |
| 4 primary | 2, 200 | 2,048 | 157.0 | 193.8 | 210.0 | 220.0 | 239.3 |
| 4 | 2, 200 | 128 | 56.5 | 96.3 | 128.9 | 137.4 | 129.1 |

## How much evidence is there?

Subtract [test scores](tests.csv)
within each arm,dwell,seed. Divide
each difference in expected units
by 120×16,384, then multiply by
10,000. Report the mean of 16
paired differences and the sample
standard deviation divided by
four as the standard error.
The four shared paths and all
steps within a seed form one
unit for this comparison.

| Arm 4 difference | Mean dwell | Mean | Standard error | Positive seeds |
|---|---:|---:|---:|---:|
| 900 − 7 | 2,048 | +62.92 | 8.82 | 16 |
| 901 − 7 | 2,048 | +82.22 | 6.84 | 16 |
| 901 − 900 | 2,048 | +19.30 | 5.28 | 13 |
| 900 − 7 | 128 | +80.91 | 7.93 | 16 |
| 901 − 7 | 128 | +72.59 | 7.49 | 16 |
| 901 − 900 | 128 | −8.32 | 3.92 | 4 |

For the primary comparison, 900
minus 7 at long dwell, subtracting
two standard errors leaves +45.29,
well above the planned tolerance
of −5. This supports a match
and a higher mean on these seeds.
These bands describe repeatability
across simulated seeds. They
provide no universal guarantee.

Why the difference? On those
paths 7 called high 28,529 times
in A and 1,915 times in B. Rule
900 did so 52,376 and 8,890 times.
It took more risks. The extra
23,847 calls in A more than paid
for the extra 6,975 calls in B,
even at twice the penalty. This
accounts for the entire gap in
the conditional score.

## What survives a stronger comparison?

The [667 results](../667-switchboard/)
already found that adaptive rule
7 lost. Here 204 alone accounts
for most of the improvement in
the primary comparison. Giving
the fixed reader a freer threshold
added about 10 correct answers
per 10,000 over 204 there, and
lost ground to 204 on both arm 3
dwells.

An additional comparison after
the planned tests uses 667's
selected rules 205 for long
and 208 for short dwell. That
study fitted each dwell separately.
On long dwell 900 gained 7.41
per 10,000 over 205 on arm 1,
but lost 6.60 and 12.30 on arms
2 and 3. On short dwell 900
lost to 208 on all three arms.
Our single calibration avoids
needing the dwell setting at
runtime. It can cost accuracy
when that setting changes.

This challenges a particular
retention design. A differently
calibrated adaptive reader might
perform better. The comparison
includes a supervised search on
the fixed side. The apparatus
in 7 was supplied as designed.
Both require analog precision or
a digital approximation, and 901
also pays for the cue and an
extra threshold. There is no
hardware comparison in this test.

## Reproduction

Run `python3 tuning.py` and
`python3 check.py --details`
in this folder with assertions
enabled. The driver uses range
draws, ranks the thresholds in
one pass and fits the two cue
bins separately at each k. The
checker rebuilds range draws by
rejection from random bits, scores
all weighted label and noise
cases, uses alternative update
formulas and explicitly compares
all threshold pairs.

All 5,148 training rows and
960 test rows agreed exactly.
Beyond the initial states, the
481 close training comparisons
against the fixed threshold grid
were exact ties by rational replay.
No rank changed. No test cut
came within 10⁻¹² beyond startup.
For the 512 shared rows from 667,
the case counts, high calls in
each law and weighted hits also
matched exactly.

[Topic guide](../../FORGETTING.md) · [Sources and methods](../../SOURCES.md#study-669)
