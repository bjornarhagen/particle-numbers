# 653 · Does the memory keep up with switches?

**The parity pointer helped when
the noise law switched 2% of the
time and hurt at 10%.** A probability
reader told the switch rate still
gave a small improvement at 10%.
When the law changed independently
at every comparison, earlier examples
could no longer help.

The readout, memory decay and the
way an observation enters memory
were supplied. These results show
the effect of those choices on
fresh predictions. They provide no
evidence that a receiver discovers
its own decision rule.

## How one prediction works

Take the two laws from [650](../650-evidence/).
Each pair supplies X and Y. Their
difference d=Y−X equals the correct
label s minus independent noise q.
Before each new pair after the first,
flip the law with probability H.
Hide the flips, the law and all
labels from the working readers.
Use these three models.

* **Memoryless.** Return the sign
  of d, including zero. This is
  policy B of 650, the best decision
  without history under equal priors.
* **Probability reader.** Start
  with equal odds of A and B. Use
  policy A when the prior odds of
  A exceed two, otherwise policy B.
  After predicting, multiply the
  odds by the frequency ratio for
  d. If the result is z, the next
  prior odds are
  [H+(1−H)z]/[1−H+Hz]. This moves
  a fraction H of each regime's
  probability to the other. The
  matched reader gets H and the
  two candidate laws. The tests
  also use wrong assumptions.
* **Shifted parity.** Start m=0.
  Use the following rule, designed
  for the apparatus in
  [654](../654-pointer/).

       read = d + 7/16 + m/2
       predict using cuts at −.5 and +.5
       m = .95 m + .05 (1 if d is even else −1)

Only after prediction does the
memory change. Since |m|≤1, the
shift is between −1/16 and 15/16.
It changes the prediction only
when m>1/8 and d is −1 or 0.
Those answers increase by one.
Exact cut ties are counted wrong
and did not occur. Full policy A
would also change d=1 to zero.

In A, each changed answer improves
the weighted hit count by 10 out
of 120. In B it loses 20. Let
a,b be the frequencies of m>1/8
conditional on A,B respectively.
At equal regime weights,

    shifted accuracy = 7/12 + (a−2b)/12
    full policy with the same memory = 7/12 + (a−2b)/8.

Thus the shift gets exactly two
thirds of that policy's gain or loss.
This comparison isolates the role
of the decoder from memory quality.

## Predictions on original laws

The [plan](PLAN.md) uses 64 seeds,
each with two complementary paths
of 512 pairs. The table uses the
sampled past but averages each next
decision over all possible fresh
s,q with their true weights. Entries
are percentages. Neither the sampled
label nor this average goes back
to any reader.

| Reader | H=0 | H=2% | H=10% | H=50% |
| --- | ---: | ---: | ---: | ---: |
| Memoryless or reset | 58.33 | 58.33 | 58.33 | 58.33 |
| Told the current law | 70.83 | 70.83 | 70.83 | 70.83 |
| Matched probability | 70.18 | 62.88 | 59.02 | 58.33 |
| Assume 2% | 66.71 | 62.88 | 57.57 | 54.71 |
| Assume 10% | 61.37 | 60.76 | 59.02 | 56.73 |
| Assume no switches | 70.18 | 56.49 | 53.86 | 53.06 |
| Full policy from parity | 66.40 | 62.01 | 57.62 | 55.63 |
| Shifted parity | 63.71 | 60.78 | 57.86 | 56.53 |
| Shift from signed d/3 | 58.05 | 58.08 | 58.06 | 58.12 |
| Opposite path's parity | 46.99 | 50.79 | 54.71 | 56.40 |
| Shifted parity rounded to 1/31 | 62.36 | 60.54 | 58.25 | 56.77 |
| Shifted parity rounded to 1/255 | 63.76 | 60.80 | 57.81 | 56.47 |

With no switches a good memory
keeps evidence. An unexpected
switch turns that evidence against
the reader. At H=2%, assuming no
switches was worse than discarding
all history. At 10%, assuming 2%
was also harmful. Fine rounding
changed the scores slightly in
both directions. Coarser rounding
sometimes reduced the damage from
a poor rule.

### When the errors happen

The [age controls](controls.csv)
group decisions by time since the
last actual switch. The reader never
gets this information.

| Steps since switch | Shift, 2% | Shift, 10% | Matched probability, 2% | Matched probability, 10% |
| --- | ---: | ---: | ---: | ---: |
| On the switch | 51.16 | 54.39 | 44.59 | 53.39 |
| 1–7 | 53.84 | 56.38 | 51.31 | 58.36 |
| 8–31 | 60.10 | 60.13 | 62.92 | 61.13 |
| At least 32 | 63.52 | 62.40 | 66.72 | 60.98 |

At 2% the shift beats the baseline
overall despite losses just after a
change. At 10% the shift still does
well after 8–31 steps, but the count
in the first eight steps since a
switch grows from 9,636 to 37,212
out of 65,536. Steps before the
first switch are counted separately.
The matched probability rule is
optimal averaged over the hidden
switch process. Conditioning on
an actual switch selects exactly
the time when past evidence is
misleading.

### Sample and schedule checks

Each paired seed starts one path
in each law. Both paths use the
same switch times, Y, label s
and noise quantile. Thus a time,
level or age shared by a pair gives
no regime information. A schedule
alone cannot improve the population
score. Paths are not independent
within a seed. Seeds are also reused
across methods, hazards and laws.
The [tests](tests.csv) retain both
conditional and realized hits.

| H | Shifted parity, conditional | Shifted parity, sampled | Seed pairs beating memoryless, conditional | Seed pairs beating memoryless, sampled |
| --- | ---: | ---: | ---: | ---: |
| 0 | 63.71% | 63.70% | 64/64 | 64/64 |
| 2% | 60.78% | 60.83% | 63/64 | 59/64 |
| 10% | 57.86% | 58.00% | 17/64 | 20/64 |
| 50% | 56.53% | 56.54% | 0/64 | 2/64 |

The sampled memoryless score was
58.51% in each column of the first
table's hazard grid. The two laws
simply trade places within the
pair. The standard deviation across
the 64 seed-pair conditional scores
divided by eight was .123, .127,
.108 and .073 percentage points for
the four hazards. This describes
sampling scale. Population bounds
for the shift under explicit error
budgets are in [655](../655-window/).

## Evidence can be real but useless

Change the noise weights at
q=−2,−1,0,1,2 to

    A′ = (2,12,12,12,2)/40
    B′ = (3, 8,18, 8,3)/40.

Both still have mean zero and unit
variance. Parity still carries
evidence about the law. But in A′
all three central weights tie.
In B′ zero noise wins. Policy B
is optimal under **both** laws.
It gets 64 and 76 out of 120,
averaging 7/12. Even knowing the
regime cannot help. The original
shift gave 57.34%, 56.97%, 56.59%
and 56.46% on these held-out laws.
At H=0 it did beat the baseline
on sampled hits for 13 seed pairs,
despite never doing so on conditional
accuracy. All planned predictions
passed. Distinguishing laws is only
useful if the best action changes.

## Costs and reproduction

The causal probability calculation
can carry one odds ratio. This study
uses large integers to remove drift
at the cut. Their length grows with
the stream. A fixed-size digital or
physical implementation would need
a precision and saturation policy.
The parity and signed averages hold
one real variable each. The two
rounded versions have 63 and 511
possible values. Computing parity
from exact integer d is supplied
here. No cost for obtaining d from
a wave is included. The crossed
control also consumes the other
path's state.

Run `python run.py 653` and
`python -B experiments/653-switching/check.py --details`.
The [driver](switching.py) updates
integer masses and real averages.
The [checker](check.py) regenerates
the bounded draws from random bits,
tracks the difference and sum of
likelihoods, and represents both
averages by exact integers over
a common growing denominator. It
checks every shifted sampled answer
directly. All 6,144 paired rows
and 480 age groups agreed exactly.
Divide hits by cases and expected
by 120 times cases. Empty groups
carry zero counts.

For the original laws the first
16 paired seeds overlap 654. Both
widths in that study gave identical
paired counts for its memoryless,
oracle and arithmetic columns and
our rules 0,1,7. All 384 comparisons
agreed. The physical crossed and
linear controls there also include
wave errors, unlike the controls here.

[Topic guide](../../ADAPTATION.md) · [Sources and methods](../../SOURCES.md#study-653)
