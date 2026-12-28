# 671 · Changing loss when both rates reward history

**The changing memory won the
planned comparison on five of
six primary seeds. Let both
readers adjust the decision
threshold and the advantage fell
from 0.494 to 0.102 percentage
points.** The smaller difference
was below one paired standard
error. It reversed on unseen
switch rates. With short dwells
the changing memory lost even
the original comparison.

## A different prediction problem

The variable-loss pointer in
[668](../668-attenuator/) lost to a
simpler fixed memory. Its fast law
switched with probability .20,
above the [658](../658-ceiling/)
limit for parity history. The project proposed a new problem,
with both switch probabilities
well inside the useful region,
longer dwells and a different
coupling. This changes several
things together. It cannot tell
us which change alone would have
altered 668.

Use the [plan](PLAN.md)'s hidden
noise laws A and B with equal
starting weights. A new observation
is d=Y−X=s−q. The goal is to
predict the true change s despite
noise q. The law switches with
probability H independently per
step conditional on the current
rate. The rate itself changes
without notice. The reader has
only the waves and its memory.
An oracle control gets the rate.

| Stream | Slow H | Fast H | Mean steps per dwell |
|---|---:|---:|---:|
| Training and primary | .00025 | .020 | 8,192 |
| Unseen rates | .00050 | .015 | 8,192 |
| Short dwell | .00025 | .020 | 128 |

A dwell is time at one **rate**.
It can contain many changes of
**law**. The primary slow law has
an expected run of 4,000 steps if
the rate stays fixed. The fast one
has a run of 50.

## What the control signal measures

As in 668 the fresh receiver gives
D near d from velocity and W near
d from position a quarter period
later. Set x=cos(πW), near +1 for
even d and −1 for odd d. At each
release the apparatus has three
stored numbers.

    predict from D + .5 + (m−τ)/2 with cuts ±.5
    t = clip((v−.019)/.016, 0, 1)
    a = .95 + .046875*t*t*(3−2*t)
    m = a*m + (1−a)*x
    u = .99*u + .01*x
    v = .9995*v + .0005*u*u

The last line uses the new u.
Start m=u=0, v=.026. The time
to reduce an old input's weight
by about a factor e at the two
retention extremes is 19.5 or
319.5 steps. For a constant x
both equilibria give m=x. Earlier
readers with fixed input gain
had different equilibria at
different losses.

The moving average u measures
recent imbalance of the parity
sign. The average of its square,
v, measures the size of those
excursions, regardless of sign.
Using [664](../664-volatility/),
at fixed H the ideal parity signs
have correlation .04(1−2H)ʲ at
positive lag j. Summing products
of the geometric weights in u
gives the stationary means

    z=.99(1−2H)
    E[v]=E[u²]=(.01/1.99)(1+.08z/(1−z)).

Indeed the diagonal terms sum to
.01/1.99 and the two terms at each
positive lag add .08zʲ times that
sum. The means at the primary
rates are .04293 and .01273,
at the unseen rates .04120 and
.01475. These are fixed-rate,
ideal parity predictions. No rule
says v has already settled after
a rate change. Its own smoothing
time is about 2,000 steps.

## What was supplied physically

Reuse the exact harmonic flow from
668 with the same timing. At release
(M,p_M)=(m,0), (U,p_U)=(u,0)
and (V,p_V)=(0,Ωv), with Ω=√2.
For fixed τ replace the read
impulse by

    2S(C−1)(.5 + (M−τ)/2),   S=.01/64.

This shifts the velocity score
by the required amount. As in
668 immediately apply the exact
inverse, with passive measurement.
At P/4 the positions M and U are
zero, V=v. Mix M,U with two
blank oscillators with retained
amplitudes a(V),.99 by the same
Hamiltonian rotations as before.
The generator's angular factor
is zero at the prepared states,
so there is no reaction on V.
Use the new write potential

    Ω[(1−a(V))M + .01U] cos(πW).

The additional force on V is
Ωa′(V)M cos(πW), exactly zero at
this phase. The force on C is
also zero. The M and U momenta
become −Ωm_new and −Ωu_new.
At P/2 the positions are
−m_new,−u_new and V=0.
Mix V into its own blank with
retained amplitude .9995. The
potential .0005Ω V U² then adds
−.0005Ω u_new² to p_V, leaving
U alone. A half turn restores
the prescribed release phases.
Thus the recurrence is exact
in this ideal apparatus. We use
it directly in both computations.

Every update still consumes a
fresh receiver, two prepared
inputs and three blank modes.
The outgoing M partner carries
energy (1−a²)m². The M write
adds m_new²−a²m², with analogous
terms for U and V. Changing
retention also changes the drive.
The schedules, nonlinear couplings,
clock, preparation, precision and
loss channels are explicit costs.
The optional two-threshold comparison
uses an outside reader with access
to the v group. The simulated
oracle uses an additional true-rate
input. Neither is included in the
fixed-τ apparatus.

### Does v change anything beyond a threshold?

Block the drive for a prepared
m=.13. At v=.019 the next amplitude
is .1235, at v=.035 it is .12959375.
At τ=1/8 and d=0 these give
different decisions even with
|D|<.000651. The difference in
amplitudes exists before the next
read. With drive restored, setting
the two control positions in
copies at the write gives a next
score difference of

    .046875(m−x)/2.

Here m is the old value and x the
same sampled input in both copies.
Feed neither probe back. Over
[all next comparisons](controls.csv)
except the first on each path,
the fresh answers differed on
3.558%, 3.726% and 3.683% of
the primary, unseen and short
dwell ticket weight. The probe
calculations confirm a causal
change in the equations. They
do not establish that varying
retention was needed to predict
well.

## Predicted comparison and calibration

Tune on four training seeds only.
The [prespecified grid](PLAN.md)
has 21 fixed retentions from .8 to
.9984375. Every method can use the
same thresholds τ=i/32 from 0 to
.375. For each setting sum the
correct conditional ticket weights
over training seeds. Take the
largest sum with the planned tie
rule. Keep those settings frozen
in every test. The two-threshold
choice uses i_low when v≤.026
and i_high otherwise. At any
fixed retention the two indices
can be trained separately using
the two columns of [tests.csv](tests.csv).

| Comparison | Changing retention threshold indices | Fixed retention | Fixed threshold indices |
|---|---|---:|---|
| Primary, τ=1/8 | 4 | .96875 | 4 |
| Train one threshold each | 2 | .975 | 2 |
| Train two each | 3, 2 | .975 | 3, 1 |

Here are percentages of correct
fresh predictions. The baseline
without memory is 58.333%.
All first three comparisons and
both named controls were planned.

| Reader | Training | Primary | Unseen | Short |
|---|---:|---:|---:|---:|
| Changing, τ=1/8 | 62.781 | 62.651 | 62.523 | 61.851 |
| Fixed, τ=1/8 | 62.275 | 62.158 | 62.376 | 61.975 |
| Changing, train one | 62.991 | 62.743 | 62.688 | 62.075 |
| Fixed, train one | 62.808 | 62.581 | 62.852 | 62.283 |
| Changing, train two | 63.000 | 62.765 | 62.686 | 62.046 |
| Fixed, train two | 62.873 | 62.662 | 62.891 | 62.186 |
| Reverse cue, τ=1/8 | 61.168 | 61.243 | 61.311 | 60.890 |
| Supply current rate, τ=1/8 | 62.884 | 62.745 | 62.520 | 61.458 |

The primary numerator improved
from 29,329,620 to 29,562,650
of 47,185,920. On short dwells
the same design lost on all six
seeds. A fixed retention with
a trained threshold nearly closes
the primary gap, then beats the
changing design on unseen rates.
This reversal limits the evidence
for a general advantage.

### How much variation?

Every seed contains four matched
paths of 16,384 observations.
At each step the four paths use
the same random quantiles with
different initial law and rate.
Together they always include each
combination once. Compute the
difference between reader scores
within each seed. The following
are means ± sample standard
deviation divided by √6, in
**percentage points**. Parentheses
give numbers of positive seeds.
Positive favors changing retention.

| Comparison | Primary | Unseen | Short |
|---|---:|---:|---:|
| τ=1/8 | +.494 ± .152 (5) | +.147 ± .166 (4) | −.124 ± .028 (0) |
| Train one | +.162 ± .130 (5) | −.164 ± .162 (2) | −.207 ± .039 (0) |
| Train two | +.102 ± .119 (5) | −.205 ± .157 (1) | −.140 ± .034 (1) |

We used the six fresh seeds again
across test arms. Training-set
uncertainty is outside these
error summaries. Within a seed
we averaged over 120 possible
fresh tickets at each sampled
history and Y. Only the actual
pair entered the next update.
Steps, paths and tickets do not
provide independent repeats.
For example, the primary τ=1/8
differences by seed in order were
+.494, +.729, +.927, +.594,
+.379 and −.160 points.

### Hindsight and failed transfer

To see what was available in this
grid, the plan also called for a
search on each test set separately.
These descriptive maxima benefit
from hindsight. They played no
part in the frozen evaluations.

| Setting | Primary | Unseen | Short |
|---|---:|---:|---:|
| Fixed, τ=1/8 | 62.158 | 62.376 | 62.010 |
| Changing, best single threshold | 62.752 | 62.688 | 62.075 |
| Fixed, best single threshold | 62.581 | 62.852 | 62.339 |
| Changing, best two thresholds | 62.765 | 62.688 | 62.075 |
| Fixed, best two thresholds | 62.667 | 62.903 | 62.339 |

The rule v>.026 for guessing slow
matched the actual rate on 87.71%,
87.16% and 51.41% of steps. The
cue still detects the rate well
on unseen long dwells, yet a fixed
memory can give better predictions.
At short dwells this cue barely
beats chance. Even the supplied
rate lost to the fixed memory
here. This oracle plugs the rate
into two preset retention values.
It provides no upper bound on an
optimal reader. An abrupt shift
to a longer memory also prolongs
the influence of the preceding
regime.

The original failure in 668 stands.
The present system has a designed
response to one feature of recent
inputs. We have no evidence that
it discovers the update itself.
A [separate replication](../672-replication/)
can test the frozen choices on
fresh streams.

## Error and independent verification

The planned extra .01 final
score error on rule 0 at τ=1/8
left at least 61.580%, 61.359%
and 60.663% on these histories.
This counts a vote only if all
allowed read errors give the
correct answer. The writes still
use the recorded W.

An additional sensitivity check
after the trials uses the same
[659](../659-enclosure/) input
enclosures as 668. For an exact
recurrence driven by the stored
values versus the exact receiver,
each D error is below 1.5·10⁻⁷
and each x error below
e=1.523·10⁻⁹. The u and v errors
are at most e and 2e by convexity
and |u|≤1. The slope of a(v)
is at most 4.395. For the next
m error the effects of a changing
coefficient are multiplied by
|m−x|≤2. Thus for rule 0

    error_new ≤ .996875 error + (.05+4·4.395)e.

The steady bound, dividing the
last term by .003125, gives score
error below .0000045 including D.
This is for fixed τ. Changing the
threshold when v crosses .026 can
introduce a jump. This argument
also does not bound error from
floating-point evaluation, timing,
imperfect reactions or controller
rounding.

At all listed thresholds |m|≤1.
At d=1 the score stays above
.811, and at d=−2 below −.999,
using |D−d|<.000651. Other more
extreme d stay farther outside.
Only d=−1 and d=0 can change
answers, even with .01 score
error. Each can move up by one
step. Their respective high
answers gain 10 tickets each
in A and lose 20 in B.

Run `python run.py 671` and
`python -B experiments/671-timescales/check.py --details`.
The [driver](timescales.py)
bins the number of thresholds
crossed and sums the two marginal
benefits. It checks proximity to
each decision, safety and group
boundary and the exact probe
formula numerically. The
[checker](check.py) uses raw
random bits with rejection,
a centered cubic, individual
threshold lists and a fresh
enumeration of label votes.
The checker counts affected and
unaffected votes separately.
Both use the same saved wave
signals, the standard Python
random generator and the derived
release map. Neither repeats the
field integration. All 6,864
rows and 22 control totals agreed
exactly. No unplanned close
boundary triggered the 10⁻¹²
diagnostic.

[Topic guide](../../FORGETTING.md) · [Sources and methods](../../SOURCES.md#study-671)
