# 667 · Did changing the retention help?

**The main prediction failed.**
The adaptive reader reached 60.189%
on new long-dwell paths. A fixed
reader selected on separate paths
reached 60.562%. The adaptive reader
won just 3 of 16 paired comparisons.
It beat discarding history, but
changing how quickly it forgot was
unnecessary for that gain.

The cue did contain information.
On those paths it identified the
current flip rate 83.4% of the
time. In the first 32 steps after
an unannounced change this fell to
8.4%. Its estimate often reflected
the old rate just when the reader
needed the new one.

## What the program does

Use [650](../650-evidence/)'s
two laws A and B. The current
rate controls how often the law
changes. In turn, an independent
coin changes the rate itself.
The ordinary input is a comparison
d=s−q with a hidden label s and
noise q. No labels, past outcomes,
rates or changes are announced.
Use this fixed program with three
real states m=u=0 and v=.040.

    predict from d + 7/16 + m/2 with cuts ±.5
    x = 1 if d is even else −1
    r = clip((v−.030)/.020, 0, 1)
    a = .8 + .1875 r²(3−2r)
    m = a m + .0125 x
    u = .95 u + .05 x
    v = .998 v + .002 u²

At fixed slow and fast rates of
.002 and .20 the expected square
of u settles at .06172 and .02836
respectively by [664](../664-volatility/).
We average the square and use
the result to change the fraction
of memory retained. The response
curve and its direction were
supplied. Calling v>.040 slow
is a diagnostic and a separate
control. The main reader uses v
continuously.

The reader defaults to sign(d).
Only when m>1/8 can the decision
change, and only at d=−1 or 0,
which move up one. Call this
action high. Given a fresh A case,
high wins 72 of 120 units against
52 for default. In B, high wins
48 against 88. Therefore high
pays when the prior odds of A
exceed two. We restrict every
reader, including oracles, to
these same two actions.

## How we tried to beat it

Keep one retention c from the
30 choices in the [plan](PLAN.md).
Use input gain .0125 or 1−c.
For a changing-threshold control
use the second gain and multiply
the read state by .0125/(1−a).
This matches the equilibrium
scale of the adaptive reader
for constant cue and input.

Choose the highest conditional
accuracy on the original training
paths separately by dwell time.
Keep these choices for all new
paths, even when the rates change.

| Mean dwell | Fixed rule | Retention | Gain | Threshold rule | Retention |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2,048 | 205 | .984375 | .015625 | 306 | .98125 |
| 128 | 208 | .975 | .025 | 310 | .96875 |

For statistical controls, carry
probabilities for all four hidden
combinations of rate and law.
Choose from the marginal odds of
A **before** this d. Multiply the
four weights by the likelihoods
of the observed parity, normalize,
mix rates, then mix laws according
to each new rate. The full reader
uses the likelihood of d. Matched
readers get the two possible rates
and the rate-change probability.
The mismatched one always assumes
.002 and .20. These algorithms
are given the probabilistic model.
The rate oracle also gets the
actual rate at each observation.

## New paths with the original rates

Entries are percentages of correct
predictions, averaging every possible
fresh observation at each sampled
history and current law.

| Reader | Long dwell | Short dwell |
| --- | ---: | ---: |
| No history | 58.333 | 58.333 |
| Current law supplied | 66.667 | 66.667 |
| Parity probability | 61.059 | 60.019 |
| Full d probability | 61.330 | 60.400 |
| Parity probability, rate supplied | 61.457 | 61.118 |
| [Three consecutive evens](../662-cutoff/) | 58.507 | 58.506 |
| Adaptive | 60.189 | 58.860 |
| Reversed cue | 58.315 | 58.426 |
| Adaptive, rate supplied | 60.809 | 59.995 |
| Adaptive, gain 1−a | 59.948 | 59.346 |
| Fixed .9875, require slow call too | 60.493 | 59.368 |
| Selected fixed | 60.562 | 59.944 |
| Selected changing threshold | 60.273 | 59.043 |

The adaptive minus fixed difference
was −.373 percentage points with
paired standard error .099 at
long dwell. At short dwell it fell
to −1.084 points with standard
error .051 and zero wins out of 16.
On sampled labels alone, adaptive
accuracy was 60.296% and 58.974%.
The differences were −.392 and
−1.123 points. Thus the sign did
not depend on using expectations.

## Why a useful cue still lost

Two effects are visible.

1. **Delayed detection.** Old
   squares retain half their weight
   after about 346 steps. The table
   shows the fraction of correct
   slow or fast calls by time since
   a rate change. At short dwell
   many changes happen before
   this average can settle.
2. **The gain stays small when
   retention falls.** At a fixed
   v=.040, a=.89375. Even with
   all even inputs from a blank
   state, m cannot exceed
   .0125/(1−.89375)≈.11765,
   below the .125 decision cut.
   In a permanent A stretch the
   mean input is .2. With a
   constant retention the limiting
   mean of m exceeds the cut only
   for a>.98. This calculation
   explains sensitivity to the
   supplied curve. It does not
   replace the actual fluctuating
   decisions with their mean.

| Age in steps | Long dwell | Short dwell |
| --- | ---: | ---: |
| Before any change | 91.94% | 70.03% |
| 0–31 | 8.40% | 44.20% |
| 32–127 | 15.83% | 51.14% |
| 128–511 | 50.51% | 67.43% |
| 512–1,023 | 85.99% | 86.67% |
| At least 1,024 | 95.90% | No cases |
| Overall | 83.41% | 56.36% |

Compare rule 104, fixed .9875
with the same .0125 input gain,
on the long-dwell paths. Changing
retention helped during fast
periods, 58.291% vs 57.877%.
It hurt more during slow ones,
62.087% vs 63.273%. Holding that
memory intact but requiring a
slow call for high gave 62.819%
in slow and 58.168% in fast.
Telling the adaptive memory the
actual rate raised both to 63.284%
and 58.333%. These comparisons
implicate the timing and use of
the cue. They do not exclude other
adaptive designs.

## Held-out rates and hindsight

The first two columns give the
two possible probabilities of
changing law, in percent, and
the mean time between changes
of that probability. Scores are
conditional accuracy percentages.
Hindsight entries include the rule
ID and use the test paths to pick
the best result on each grid.

| Rates | Dwell | Adaptive | Fixed | Threshold | Hindsight fixed | Hindsight threshold |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| .2 / 20 | 2,048 | 60.189 | 60.562 | 60.273 | 60.575 (104) | 60.275 (307) |
| .2 / 20 | 128 | 58.860 | 59.944 | 59.043 | 59.949 (210) | 59.051 (312) |
| .5 / 15 | 2,048 | 59.611 | 59.966 | 59.779 | 60.081 (209) | 59.885 (311) |
| .5 / 15 | 128 | 58.720 | 59.689 | 58.916 | 59.751 (213) | 58.957 (321) |
| 1 / 30 | 2,048 | 58.899 | 59.215 | 59.089 | 59.355 (209) | 59.331 (315) |
| 1 / 30 | 128 | 58.458 | 59.107 | 58.613 | 59.144 (211) | 58.638 (315) |

Both selected controls beat the
adaptive rule in every row. The
parity probability reader gave
59.762% and 59.219% at 1 / 30,
or 59.537% and 59.096% when still
assuming the original rates.
Exact knowledge of the model
can itself buy performance.

## Verification and limits

Use 16 seed groups per condition.
Each includes both starting laws
at both starting rates, with the
same random draws across four
paths. Every tick contains all
four combinations. Time and Y
alone supply no clue. Compute
standard errors from the 16
paired seed differences by taking
the sample standard deviation
and dividing by four. Paths and
ticks within a seed are dependent.
Test seeds are reused across rate
settings. The errors describe
sampling scale. There is no
population guarantee here.

The [driver](switchboard.py) uses
conditional masses and shared
normalized states for the grid.
The [checker](check.py) regenerates
bounded draws from random bits,
propagates signed probability
differences, evolves fixed and
normalized states separately and
uses bit masks to count decisions.
It enumerates fresh rewards directly.
All [13,056 totals](tests.csv)
and [1,728 age groups](controls.csv)
agreed exactly. The check for
distances within 10⁻¹² of a cut
found none beyond the planned
initial v=.040. Empty groups are
kept. Divide expected by 120 times
cases and hits by cases.
Arithmetic counts in 668 mode 0
matched rule 7 in all eight shared
seed and dwell comparisons, both
sampled and conditional.

    python run.py 667
    python -B experiments/667-switchboard/check.py --details

This comparison supplies parity
directly and uses floating-point
states. The adaptive reader uses
three variables, squaring and a
nonlinear response. A fixed
reader can use one variable and
the counter just four discrete
states. See [668](../668-attenuator/)
for physical assumptions.

[Topic guide](../../FORGETTING.md) · [Sources and methods](../../SOURCES.md#study-667)
