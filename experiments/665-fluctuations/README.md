# 665 · Where the random bit comes from

**A fresh thermal oscillator can
supply the needed random choice
in an ideal model. A single
oscillator sampled repeatedly can
turn the gain into a loss.** At
2% switching, a fresh draw gets
58.3497% versus 58.3333% without
memory. Keeping the same phase
gets 58.2505%. We designed the
gate, the bit operation and the
answer table.

A clock can also do this particular
job. Opening every 32 steps even
beats independent randomness of
the same frequency. The clock
adds state. An independent timing
pattern of any kind still faces
a strict limit for this update.
At a switch probability of 1/27
through 1/2 it cannot improve
average accuracy from a blank bit.

## The device

Use the [663](../663-coin/)
one-bit rule. As in
[660](../660-counter/), start
in A or B equally and flip after
each query with probability r.
The [plan](PLAN.md) gives the two
noise laws. A new uniform change
s=−1,0,1 and independent noise q
supply just d=s−q. Only parity
can enter the state update.

    bit = false
    for each d:
        answer = sign(d)
        if bit and abs(d) == 1: answer = 0
        if bit and d == 0: answer = +1
        emit(answer)

        gate = source_open_now()
        if d is odd: bit = false
        else if gate: bit = true

The source runs even when ignored.
The bit means at least one gate
opened in the current run of evens.
The reader never sees the true
changes, previous noise or regime.
Two deliberate violations below
test the last condition.

### Physical model and supplied inputs

Take a classical unit-mass oscillator
with displacement x, momentum p,
frequency ω and energy

    E = (p²+ω²x²)/2.

At positive temperature T prepare a
canonical draw with density proportional
to exp(−E/K), K=k_B T. In the plane
(ωx,−p) this gives two independent
normal coordinates of variance K,
mean energy K and a uniform phase.
See the [Caltech notes on classical
oscillators](https://www.its.caltech.edu/~mcc/Ph127/a/Lecture_7.pdf)
for the underlying ensemble. The
uniform phase follows from rotational
symmetry.

Free motion rotates this plane at
rate ω. The existing comparison
interval P advances it by 1+v/64
turns. Test whether the phase is
in [0,w/64) turns. Two comparisons
against fixed lines through the
origin implement this sector.
For angle α=2πw/64 use

    −p ≥ 0 and (ωx) sin α + p cos α > 0.

Boundary choices have probability
zero for the ideal draws. At w=2
the open probability is 1/32,
independent of T. Width zero is
always closed.

Use a fresh independent mode per
query for the independent case.
One ideal coupling to exchange two
identical oscillators is a pulse
with integrated Hamiltonian
(π/2)(x p₂−x₂ p). It rotates both
coordinate and momentum pairs by
a quarter turn, sending oscillator
two into one up to sign. This
preserves their total free energy.
The sign leaves the thermal law
unchanged. Each incoming mode still
needs preparation and the old mode
leaves with its energy and state.

For partial renewal, assume a
Poisson stream of such exchanges at
rate ν. At least one in an interval
has probability c=1−exp(−νP).
After an exchange, even the unknown
amount of subsequent rotation
leaves phase uniform. We replace
the **whole** mode in this model.
A related thermostat in the
[OpenMM theory guide](https://docs.openmm.org/7.4.0/userguide/theory.html)
refreshes velocities. A velocity
refresh alone would preserve x
and needs different calculations.

Partition the plane into 64 equal
sectors. Without exchange, move
an exact integer v sectors modulo
64. With exchange, draw a uniform
sector. This projection is exact
because every aperture and motion
respects the same boundaries.
No time discretization or random
samples are needed.

Mode 0 requires no extra observation
of the input stream and no counter
beyond its scheduled comparisons.
It does require a bath, fixed
source comparisons, pulse timing
and an assumed passive sensor.
The Poisson variants also assume
a collision process. With no
renewal, the persistent oscillator
carries phase from one query to
another. It acts as a clock. None
of these designs generates fresh
randomness from the deterministic
particle-number equations. This
study does not model backreaction
of the gate or the cost of bit
logic and reset.

## Results

Time-averaged expected accuracy
in percent, rounded to four decimal
places. The baseline is 58.3333%.
All ordinary oscillator rows
through mode 7 have the same
marginal opening probability 1/32.

| Mode and gate | r=0 | r=.02 | r=.10 |
|---|---:|---:|---:|
| 0 Fresh, 1/32 | 58.3828 | 58.3497 | 58.2396 |
| 1 Frozen phase | 58.2552 | 58.2505 | 58.2318 |
| 2 Synchronized, c=1/8 | 58.2724 | 58.2639 | 58.2330 |
| 3 Synchronized, c=1/2 | 58.3217 | 58.3023 | 58.2363 |
| 4 Two consecutive per 64 | 58.3268 | 58.3063 | 58.2371 |
| 5 Once every 32 | 58.3984 | 58.3620 | 58.2424 |
| 6 Half-turn alternation | 58.2708 | 58.2594 | 58.2154 |
| 7 As 5 with c=1/8 | 58.3934 | 58.3581 | 58.2413 |
| 8 Fresh, 1/64 | 58.3619 | 58.3445 | 58.2871 |
| 9 Fresh, 1/16 | 58.4048 | 58.3443 | 58.1410 |
| 10 Fresh, 1/8 | 58.3839 | 58.2824 | 57.9335 |
| 11,12 Replay every 32 | 58.3984 | 58.3620 | 58.2424 |
| 13 Leak, 1/16 in A only | 59.4048 | 59.2889 | 58.9011 |
| 14 Leak, 1/16 in B only | 57.3333 | 57.3880 | 57.5689 |

The predictions in the plan held.
Modes 5 and 6 also have the same
probability of two adjacent openings,
zero. Yet at 0 and 2% their gains
have opposite signs. Mode 6 opens
every other query in 1/16 of
realizations and stays shut in the
rest. At 2%, replay beginning at
index 0 gives 58.3620% over the
first 128 queries versus 58.3549%
beginning at index 31. At index
128 alone they give 58.3333%
and 55.6833%. Averaging over a
full subsequent cycle removes the
offset dependence.

The two leaks also open 1/32 of
the time in expectation. Their
adjacent opening probabilities are
identical to each other. Changing
the aperture according to the
hidden law supplies outside
evidence. It can produce a false
success even at 10%. Checking the
source histogram alone cannot
exclude this defect.

## Why spacing matters

Among queries under law A, let a
be the conditional probability the
bit is true before the fresh pair,
and b the analogous probability
under B. At each d=−1,0,1 the high
answer gains 10 tickets in A but
loses 20 in B, out of 120.
As in 660, expected accuracy is

    7/12 + (a−2b)/8.

If the last opening was j queries
ago, the bit is true exactly when
the last j observations were all
even, including the one at that
opening. This holds even if the
bit was already true then. Assume
the entire gate process independent
of the stream. The two conditional
probabilities of j evens are

    (aⱼ,bⱼ)ᵀ = Uʲ (1,1)ᵀ,
    U = [ 3(1−r)   2r     ] / 5
        [ 3r       2(1−r) ].

The factors 3/5 and 2/5 are the
even probabilities. Equal initial
law weights and symmetric flips
let us condition backwards one
step on the previous law.

Set Rⱼ=aⱼ−2bⱼ and Sₖ=Σⱼ₌₁…ₖ Rⱼ.
Right after an opening, one even
is too weak a reason to prefer A.
The first contribution R₁=−.2−.6r
is negative. Enough additional
evens can justify a change, but
old uninterrupted runs are rare.
Frequent openings put much of
the weight on short runs.

### Cutoff for any independent gate

In a stationary source let pⱼ be
the probability of an opening j
queries ago with no opening since.
These weights are nonincreasing.
They are the probabilities of
an opening at zero followed by at
least j−1 closed gates. The gain
is Σ pⱼRⱼ/8 with zero contribution
if there was never an opening.
Starting blank after n earlier
queries truncates this sum at n.

The odds aⱼ/bⱼ start at one and
are nondecreasing. One step applies

    z ↦ [3(1−r)z+2r]/[3rz+2(1−r)],

which is nondecreasing for r≤1/2
and takes one to at least one.
Thus Rⱼ can only change sign from
negative to positive. Since U has
row sums at most .6, the series
converges. Inverting I−U gives

    S∞ = (1,−2) (I−U)⁻¹ U (1,1)ᵀ
       = (1−27r)/(6+13r).

When r≥1/27 all finite Sₖ are
strictly negative. They first
decrease and can recover only
toward a nonpositive limit.
At equality the positive tail
cannot terminate since the odds
map is strictly increasing and
starts by increasing. Thus even
a nonincreasing weighting of the
terms cannot give a positive
sum. For example, write the
finite weighted sum as

    pₙ Sₙ + Σⱼ₌₁…ₙ₋₁ (pⱼ−pⱼ₊₁) Sⱼ.

Below the cutoff some Sₖ is
positive, so spacing openings k
steps apart can help.

### After-plan extension to arbitrary independent tapes

Condition on any pattern of
openings independent of the task.
An opening at i, with the next
at i+k, controls predictions
i+1 through i+k. The last of
these precedes the new update.
Their total expected gain equals
Sₖ/8. For an unfinished final
span use just its observed length.
Queries before the first update
have no gain from the blank bit.

Thus the cutoff holds for every
prefix average even for an
independent, nonstationary tape.
Individual selected queries may
still benefit. This uses the same
fixed read and update throughout.
A rule using the tape's timing
as another input could behave
differently.

### Best spacing at the given opening rate

For all three tested r, the
[integer checks](controls.csv)
give R₃,R₄>0 and

    Sₖ ≤ S₃₂ + (k−32) R₃₂

for every k=1…32. Later Rⱼ stay
positive by the odds argument.
The two-by-two matrix identity
for U gives

    Rⱼ₊₂=(1−r)Rⱼ₊₁−.24(1−2r)Rⱼ.

Consequently Rⱼ decreases from
j=4 onward. All further terms
are below R₃₂, so the inequality
extends to every positive k.

Over N predictions indexed 1…N
let B be the number of openings
in updates 0…N−1. Summing the
bounds over their B spans, whose
lengths total at most N, gives
a total expected improvement at
most

    [B S₃₂ + (N−32B) R₃₂]/8.

The same bound uses expected B
for a random source. For opening
density tending to 1/32 the
limiting upper bound per query
is S₃₂/(8·32), attained by
mode 5 and the replays. At 10%
this is the smallest loss at that
density. Keeping the gate shut
does better.

**After the checks**, we also
dropped the opening-rate constraint.
No span beats the best Sₖ/(8k)
when positive. Comparing the first
32 rows per rate gives the peaks
below. The neighboring inequalities
and decreasing Rⱼ suffice to
verify the winning lengths. The
running average decreases once a
new term lies below it in the
decreasing part of the sequence.
The earlier entries with k≤3
are negative.

| r | Best spacing | Rₖ | Sₖ/k | Rₖ₊₁ | Accuracy |
|---|---:|---:|---:|---:|---:|
| 0 | 7 | .024717 | .018123 | .015485 | 58.55987% |
| .02 | 9 | .007302 | .006968 | .004378 | 58.42044% |
| .10 | Never | — | — | — | 58.33333% |

Seven comes from this particular
trade between early losses and
later gains. Changing the switch
rate changes the best spacing.
A schedule of period seven or nine
requires a timing resource. The
result gives no one-bit
deterministic exception to
[662](../662-cutoff/).

## Precision and timing

A constant aperture wider than
intended can reverse the gain in
mode 0, as mode 10 shows at 2%.
A static angular offset shared by
both boundaries leaves the phase
statistics unchanged by symmetry.

For a conservative tolerance take
errors of at most ε turns on each
source reading. A gate can differ
only within ε of a boundary,
probability at most 4ε for a
uniform ideal phase. A gate error
j queries back matters only if
all j observations since, including
that one, were even. This event has
probability at most .6ʲ and is
independent of the ideal source.
Summing over j≥1 bounds bit
disagreement by 6ε. With no leak,
the worse of the changes in
conditional accuracy for a wrong
bit is 60/120 in B. Thus the
accuracy change is at most 3ε.
For mode 0 at 2% switching,
ε=.00005 turns is sufficient to
keep a positive long-run gain.

Small amplitude makes phase
sensitive. Instead bound errors
in each of ωx and −p by η√K.
A wrong gate needs a crossing
of one of the two boundary lines.
The signed distance to either
line in thermal units is standard
normal. Its density is at most
1/√(2π). The movement is at most
√2 η, so either crossing has
combined probability at most
4η/√π. The preceding argument
bounds the accuracy change by
3η/√π. This assumes the errors
affect comparisons alone.

For the free rotation of mode 5,
allow a constant frequency error
equivalent to δ turns per step.
Compare at a fixed query by coupling
the actual and ideal source phases
to be equal **now**. This works
in distribution since each is
uniform and independent of the
stream. Looking back j steps, the
phases differ by at most j|δ| turns.
The analogous accuracy bound is

    2|δ| Σⱼ₌₁…∞ j·.6ʲ = 7.5|δ|.

At 2%, .00003 turns per query
still preserves a gain on average.
This bounds one expectation at
a time. It does not require
the two oscillators to track
each other forever. A full change
to v=1, one sector slower, already
gives a loss. A disturbance that
changes the inputs as well as the
source clock needs a different test.

## Independent checks

Run `python run.py 665` then
`python -B experiments/665-fluctuations/check.py --details`.
The [driver](fluctuations.py)
propagates surviving phase masses
from an opening through closed
gates. It mixes the run probabilities
using their ages. For replays it
computes the last opening directly.
For a leak with law-dependent
opening probabilities x,y use

    (a_new,b_new)ᵀ = U (x+(1−x)a, y+(1−y)b)ᵀ.

The [checker](check.py) reconstructs
all fresh outcomes and follows the
joint law of 64 sectors, the two
hidden regimes and both bit values.
It implements replay via a different
initial phase. It also checks every
run surplus and supporting line
using integer forward masses.
All 45 [source rows](tests.csv)
and 96 run checks agreed exactly
at the planned precision.

For the long-run table use the
average over query indices 128…159.
It differs from the corresponding
limiting average by at most .6¹²⁸,
apart from storage rounding below
10⁻¹². Indeed, couple the blank
bit to the one with any earlier
history on the same source and
stream. One odd d makes the bits
agree forever. The probability of
no odd among 128 observations is
at most .6¹²⁸. The source and law
are stationary in distribution,
including the law-dependent leaks,
or periodic with period 32 for
the two replays. This establishes
expectations over the specified
preparations and histories. A
single realization of the frozen
source can be permanently closed.

[Topic guide](../../FORGETTING.md) · [Sources and methods](../../SOURCES.md#study-665)
