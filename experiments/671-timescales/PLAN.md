# 671 · When both rates reward history

The project proposed a **new**
test following [667](../667-switchboard/)
and [668](../668-attenuator/).
In their fast law, switches at
.20 removed even the theoretical
benefit of parity history. Here
both rates allow gains and the
drive scales with the loss. This
leaves the earlier negative
comparison intact.

## Design before trials

Use the ideal phases, exact read
inverse, reciprocal rotations and
fresh wave inputs of 668. Here
the target recurrence is

    m = u = 0
    v = .026
    t = clip((v−.019)/.016,0,1)
    b = t²(3−2t)
    a = .95+.046875 b
    score = D+.5+(m−τ)/2
    x = cos(πW)
    m_new = a m+(1−a)x
    u_new = .99u+.01x
    v_new = .9995v+.0005 u_new²

Initialize once, then use old
values except for u_new in the
last line. Score before updating.
Use cuts ±.5, ties miss. Use
the 56 short-width (D,W) readings
from 654 as supplied data and
check against 659's certificates.
Derive the exact mechanical map
including reaction from the
state-dependent drive. The input
has constant equilibrium response
at every retention. The current
wave alone, pointer decay, control
coupling, precision and clock will
be accounted for separately.

### Streams

Use 16,384 steps per path and
all four starting combinations
of law (A,B) and rate (slow,fast)
per seed. Restart random.Random(seed)
per path. At every step including
zero draw in this order

    rate_flip = randrange(8192)
    law_flip = randrange(4000)
    Y = 4.31 + randrange(8)
    s = randrange(3)−1
    ticket = randrange(40)

At every step after zero first
flip the rate if rate_flip<j,
then flip the law if law_flip
is below the current rate in
units of 1/4000. Map the ticket
to q=−2,…,2 in order according
to masses (1,16,6,16,1) in A
and (4,4,24,4,4) in B. Present
X=Y−d, Y with d=s−q. All streams
within a seed share draws.

| Arm | Purpose | j | Rates in 1/4000 | Seeds inclusive |
|---:|---|---:|---|---|
| 0 | Train fixed settings | 1 | 1,80 | 671101…671104 |
| 1 | Primary test | 1 | 1,80 | 671201…671206 |
| 2 | Unseen rates | 1 | 2,60 | 671201…671206 |
| 3 | Short dwell | 64 | 1,80 | 671201…671206 |

The expected dwell is 8,192
steps for arms 0–2 and 128
for arm 3. Hide all laws, rates,
draws and labels from the readers
except the supplied rate in the
oracle control. At each sampled
history and current Y and law,
average hits over the 120 fresh
tickets. Advance only with the
single observed input pair.

### Readers and comparisons

Use 24 update rules and the same
13 read thresholds τ=i/32,
i=0…12. All use the wave signals.
For every rule use the same u,v
to split scores into two groups,
v≤.026 and v>.026 before update.
The split lets us change thresholds
while keeping all dynamics fixed.

* Rule 0 uses a(v) above.
* Rule −1 uses .996875 in slow
  and .95 in fast, supplied.
* Rule −2 uses 1−b in place of b.
* Rules k=1,2,3,4,5,6,8,10,12,
  16,20,24,28,32,36,40,48,56,64,
  80,128 use fixed a=1−k/640.

For every positive rule the same
initial m and update apply, with
the input coefficient still 1−a.
A reset or blocked reader with
the original τ=1/8 gives 7/12.

1. Primary prediction is that rule
   0 with fixed τ=1/8 beats the best
   training-selected positive rule
   at that same threshold on arm 1
   in pooled conditional hits.
2. Separately train τ for rule 0 and
   the best fixed (k,τ). Then allow
   a threshold in each of the two
   groups for both choices. Keep
   every setting from arm 0 frozen
   on arms 1…3. Break ties by
   smallest (k,i) or (k,i_low,i_high).
   Also report the best test-set
   grid results in hindsight.
3. Check whether differences hold
   at new rates. Expect shorter
   dwell to reduce any advantage.
   Compare reversed and oracle
   control at τ=1/8. No claim of
   beating all possible fixed or
   statistically optimal rules.
   Report paired variation across
   seeds. Timing steps within a
   path are dependent.
4. Repeat the one-step 668 probes
   for the nominal rule. Force v
   to .019 or .035 at the write on
   copies of each encountered state.
   Use the same sampled input.
   Compare the two answers at the
   following release with τ=1/8,
   over all fresh tickets there.
   No probe feeds back. Predict
   score difference .046875(m−x)/2
   and changed decisions. Include
   a blocked drive test in the
   derivation to isolate retention.

## Outputs and independent checks

In tests.csv store 6,864 rows
in arm,seed,rule,i order with

    arm seed rule i low high

Low and high are hit weights in
the respective v groups. In
controls.csv store one row per
arm,seed with

    arm seed first second matched safe probe_low probe_high differ

First and second are step counts
in those groups, summing to
65,536. Matched counts steps
with slow and v>.026 or fast
and v≤.026. Safe counts the
rule 0 guaranteed hit weight at
τ=1/8 against final score error
±.01 with unchanged writes.
Probe columns give the two hit
weights and answer disagreements
on 65,532 comparisons. All hit
and disagreement denominators
are 120 times the relevant number
of comparisons.

Use independent bounded draws,
updates and counting methods.
Require exact agreement on all
integers. Check the probe formula
within 10⁻⁹. Check distances to
decision, safety and group cuts,
excluding the initial v tie.
Investigate any within 10⁻¹².
Report failures without retuning.
