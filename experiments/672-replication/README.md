# 672 · Fresh paths with all settings frozen

**Changing retention won on 47
of 48 fresh seed groups at the
original threshold.** The average
gain was .454 percentage points.
With separately calibrated settings
this fell to .074 points. Give both
readers the same cue and two read
thresholds each, and the estimate
fell to .038 points with a paired
standard error of .031.

The original comparison replicated.
The smaller differences reversed
when we changed the hidden rates.
An ordinary linear input oscillator
reproduced the main pattern. A
probability reader given exact
parity history and the source
model predicted more accurately.
The results leave little reason
to attribute the gain to the
particle-number receiver itself.

## What was frozen

The [671](../671-timescales/)
comparison used six test seeds.
We applied its training choices
to 48 new seed groups. No choice
uses scores from these new paths.

Each observation is d=Y−X=s−q,
with fresh label s uniform over
−1,0,1. Noise q follows either
law A or B in [650](../650-evidence/).
The probability H of flipping
the law can itself change between
two values. The waiting time at
one rate is a dwell. The reader
gets no announcement of either
kind of change.

| Arm | Slow H | Fast H | Mean dwell in steps |
| --- | ---: | ---: | ---: |
| Primary | .00025 | .020 | 8,192 |
| Changed rates | .00050 | .015 | 8,192 |
| Short dwell | .00025 | .020 | 128 |

For each path start m=u=0 and
v=.026. At each step take D,W
from a fresh wave receiver, or
the linear control below. Use
the old states except in the
last line.

    predict from D + .5 + (m−τ)/2 at cuts ±.5
    x = cos(π W)
    t = clip((v−.019)/.016, 0, 1)
    a = .95+.046875 t²(3−2t) or a fixed value
    m = a m + (1−a)x
    u = .99 u + .01x
    v = .9995 v + .0005 u²

These are 671's ideal equations.
As the retained fraction a rises,
less of the latest reading enters
m. The input x is nearly +1 on
even d and −1 on odd d. A larger
v indicates larger fluctuations
in the smoothed parity signal u.
The adaptive reader then keeps
the old observations longer.

| Rule | Retention | τ when v≤.026 | τ when v>.026 |
| ---: | --- | ---: | ---: |
| 0 | Adaptive | 4/32 | 4/32 |
| 1 | .96875 | 4/32 | 4/32 |
| 2 | Adaptive | 2/32 | 2/32 |
| 3 | .975 | 2/32 | 2/32 |
| 4 | Adaptive | 3/32 | 2/32 |
| 5 | .975 | 3/32 | 1/32 |

Rules 4 and 5 have the same
access to v and use two readout
constants each. Rule 5 allows
the cue to modify the readout
alone. This is external readout
logic in both cases. Rules 0–3
need only one threshold each.
The fixed memories in 1 and 3
can omit the u,v calculations.

## What held up

These are conditional accuracy
percentages. Each uses the same
48 seed groups in each arm.

| Reader | Primary | Changed rates | Short dwell |
| --- | ---: | ---: | ---: |
| 0 Adaptive, original threshold | 62.692 | 62.624 | 61.883 |
| 1 Fixed, original threshold | 62.237 | 62.463 | 62.049 |
| 2 Adaptive, calibrated | 62.824 | 62.826 | 62.145 |
| 3 Fixed, calibrated | 62.750 | 63.013 | 62.442 |
| 4 Adaptive, split threshold | 62.836 | 62.815 | 62.087 |
| 5 Fixed, split threshold | 62.799 | 63.035 | 62.304 |
| Parity probabilities, matched | 63.310 | 63.445 | 62.541 |
| Parity probabilities, primary model | 63.310 | 63.415 | 62.210 |
| Sign of d alone | 58.333 | 58.333 | 58.333 |

For each comparison subtract the
second score from the first at
each seed. Report the mean in
percentage points, **one paired
standard error** and wins out of
48. Compute the error as the
sample standard deviation of the
48 differences divided by √48.
These are estimates of simulation
variation. Individual observations
and arms sharing draws are dependent.

| Contrast | Primary | Changed rates | Short dwell |
| --- | ---: | ---: | ---: |
| 0−1 | +.454 ± .036, 47 | +.161 ± .036, 37 | −.166 ± .017, 3 |
| 2−3 | +.074 ± .034, 30 | −.187 ± .034, 10 | −.296 ± .017, 0 |
| 4−5 | +.038 ± .031, 27 | −.221 ± .031, 10 | −.217 ± .018, 1 |
| 2−5 | +.025 ± .031, 27 | −.209 ± .031, 9 | −.159 ± .020, 4 |

The primary result exceeded the
planned two-standard-error mark.
On the actual sampled labels the
corresponding differences in the
primary arm were +.464, +.074,
+.037 and +.024 points, with
standard errors .037, .035,
.033 and .033. The sign of each
mean was unchanged.

### Why the gap shrank

On primary paths, moving from
rule 0 to 2 improved the adaptive
reader by .133 points. Moving
from 1 to 3 improved the fixed
reader by .512 points. The latter
changes retention as well as the
threshold. The narrower comparison
from 3 to 5 holds retention and
updates fixed and improves the
fixed reader by .049 points.
This leaves only .025 points
between 2 and 5. The paths cannot
reliably separate these two.
Equality remains unproved.

When dwell falls to 128 steps,
v still keeps about 94% of its
old weight over that span. That
lag makes a stale cue plausible.
All four contrasts lose there.
These arms test transfer without
retuning. They do not identify
an optimal fixed or adaptive rule.

## Two simpler controls

Use the supplied wave values from
[654](../654-pointer/) at h=1/64.
Compare [668](../668-attenuator/)'s
linear receiver at identical levels,
contact durations and timing.
Its equation in contact with level
L is C″=−2(C−1)−.02L. The first
rectangular response reverses over
half a period. The two velocity
responses sum to a scaled difference.
Free rotation through one quarter
period gives the same value in the
position channel,

    D = W = d sin(√2 h)/(√2 h).

Keep the cosine write, nonlinear
retention law, squared cue and
readouts. This intervention tests
the need for the nonlinear receiver
alone. It leaves other nonlinear
parts of the system intact.

The linear control's primary
contrasts were +.450, +.072,
+.036 and +.022 points in the
same order as above, with paired
standard errors .036, .034,
.031 and .031. Every contrast
had the same sign as its wave
counterpart in each arm. Across
all 18 comparisons of individual
scores, the largest difference
was below .009 points, within the
planned .05-point tolerance. The
largest fraction of individual
answers that differed was .0565%
by fresh weight, so agreement of
scores does not mean identical
decisions.

An arithmetic control carries
probabilities for four hidden
combinations of rate and law.
It uses only parity history and
the current exact d. Start with
equal probabilities. Predict from
d+.75 when prior odds of A exceed
two and from d otherwise, using
the same cuts. Then multiply the
weights by the likelihood of the
observed parity, normalize, mix
rates and finally mix laws using
the new rates.

This shift changes d=−1,0 by
one label upward. The two changes
together gain 20 correct units
in A but lose 40 in B out of 120.
Hence the odds cutoff. This is
optimal among those two actions
when the rates and dwell law are
known. We test both the matched
model and a reader that always
assumes the primary model. No
wave preparation is needed given
exact d, but these readers get
the observation model, stored
probabilities and arithmetic.
The matched probability reader
beat rule 4 by .473 points on
the primary arm, paired standard
error .029 with 47 wins in 48.
Only parity enters its memory
update. The wave write
can also carry small deviations
from parity, so this benchmark
does not bound every wave reader.

## Counting and error allowances

Each seed group consists of four
paths of length 16,384. Use all
starting combinations of law
and rate. Within a seed the paths
and all three arms share the
random draws in the [plan](PLAN.md).
At every time each arm contains
all four combinations once. The
clock therefore cannot identify
the current law or rate.

At a given history and level Y,
count correct predictions across
all 120 fresh label and noise
tickets in the actual law. Feed
only the sampled d back to the
reader. These conditional scores
average over the current draw
while still sampling the histories.
We also count sampled hits.

Because |m|≤1 and D differs from
d by less than .000651, only
d=−1 and d=0 can change answer.
Indeed 1/32≤τ≤1/8, so the total
score minus d lies strictly
between −.064 and .986 even with
the small score allowance below.
Every d≥1 stays above .5 and
every d≤−2 stays below −.5.
The other two inputs each have
one reachable cut.
For either, the higher label is
chosen exactly when

    m − τ + 2(D−d) > 0,

with ties scored as misses. The
remaining d contribute 40 correct
tickets under each law. For each
of the two vulnerable inputs, the
low and high responses contribute
6 and 16 in A, or 24 and 4 in B.

All 56 stored D,W fall inside
[659](../659-enclosure/)'s
intervals. Each differs from the
true signal by at most 1.5·10⁻⁷.
For W within .001028 of an integer
throughout the interval, the
cosine write error is bounded by

    π² · .001028 · 1.5·10⁻⁷ < e = 1.523·10⁻⁹.

The convex average u inherits
error ≤e, and v error ≤2e since
|u|≤1. At fixed retention, m
error is ≤e. For adaptive a the
largest slope with respect to v
is L=1.5·.046875/.016. A new m
error is bounded by a times the
old error plus (1−a)e+4Le.
The last term uses |m−x|≤2.
Since 1−a≥.003125, induction
gives m error ≤(1+4L/.003125)e.
The resulting score error at
fixed threshold is below .000005.

Allow either group when the stored
v is within 3.1·10⁻⁹ of .026,
except the exact initial state.
Then allow ±.000005 on the score.
For each uncertain d count zero
successes below and all possible
successes above. This bounds the
effect of the input tables in
the ideal recurrence. It does
not include timing, coupling or
sensor errors in a physical device.
The evaluations of the recurrence
are numerical.

The [cue counts](controls.csv)
found 1, 0 and 2 histories within
the allowance in the three arms,
respectively. Across all arms
and rules neither endpoint moved
the pooled score by .00076 points
or more. Subtracting the opposing
endpoints gives a primary 0−1
gap between .4531 and .4553 points,
rounded outward. This compares
input uncertainty on the sampled
paths only. Seed variation is
materially larger.

## Independent verification

The [driver](replication.py)
compares the two moving cuts
directly and counts changes from
the sign rule. The [checker](check.py)
derives the ticket scores from
s,q, builds decision intervals
and tracks the possible high
actions at each end. It generates
bounded draws from raw random
bits, uses a centered cubic for
the retention and evolves signed
probability differences in the
Bayesian control. Both programs
use the stored 654 and 659 data.
Neither imports the 671 code
or trial counts.

All [2,016 scores](tests.csv)
and 864 control rows agreed
exactly. No decision or allowance
triggered the 10⁻¹² check, with
the initial cue tie excluded by
design. Divide hits by cases and
the other score columns plus
disagreements by 120 times cases.

    python run.py 672
    python -B experiments/672-replication/check.py --details

The test grants exact phase timing,
preparation, inverse impulses and
passive reads as in 671. It does
not measure the energy or hardware
cost of obtaining these inputs.
The readout choices came from
earlier data. The reader never
had to discover its own settings.

[Topic guide](../../FORGETTING.md) · [Sources and methods](../../SOURCES.md#study-672)
