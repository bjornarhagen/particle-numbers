# What can replace memory?

A one-bit memory with fresh random draws can do something
that a deterministic one-bit memory cannot do on this
task. It can make a useful guess about
how long a run has lasted. The gain is real, small and easy
to destroy. Even the best randomized bit loses its advantage
if the environment changes often enough.

We also built a wave model that changes how long it holds
on to evidence. Recent inputs control its rate of loss.
Changing that rate helped on one task. Most of the lead
disappeared after calibrating both the fixed decay and
the readout.
An ordinary linear receiver worked just as well with the
same control circuit.

The [study index](EXPERIMENTS.md#what-can-replace-memory)
links to the plans, programs and results.

## What is the program allowed to see?

Use the [earlier prediction task](ADAPTATION.md). Each
comparison has a fresh true change s, equally likely to
be down, same or up (−1, 0 or +1). The observed difference
d equals s minus a random error q. The law of q can be A
or B. Each row gives 40 equally likely tickets.

| Error | −2 | −1 | 0 | +1 | +2 |
| --- | ---: | ---: | ---: | ---: | ---: |
| A | 1 | 16 | 6 | 16 | 1 |
| B | 4 | 4 | 24 | 4 | 4 |

The laws start equally likely. After each comparison they
can swap with probability H between 0 and 50%. We call H
the switch rate. Both the law and any switch stay hidden.

Read all of the **current** d. After predicting, the digital
memory can use only its own state and whether d was even.
No correct answers, step number, raw levels or future inputs
enter the update. For fresh randomness we additionally
permit independent draws, with no shared state. This last
condition matters when we compare a clock with a coin.

## A randomized bit

An exploratory project note proposed this program after
[662](experiments/662-cutoff/) ruled out a sustained gain
for deterministic one-bit updates.

    bit = false
    for d in observations:
        predict using high if bit else low
        if d is odd:
            bit = false
        else if five fresh fair bits are all zero:
            bit = true
        # Otherwise keep the previous value.

Low returns the sign of d. High changes both +1 and −1 to
unchanged, and 0 to up. All other answers stay the same.
Under A each of the three changes gains 10 correct tickets
out of 120. Under B it costs 20. High is worth using only
if the earlier evidence favors A by more than two to one.

An even difference is more common under A (60%) than under
B (40%). One even only gets us to 1.5 to 1. A run of n
evens gives the bit n opportunities to switch on. Longer
runs are more likely to light it. The bit never stores n.
This explains why the instruction to **keep** the bit after
a failed draw matters.

### Reproducing the proposed result

[663](experiments/663-coin/) checked the proposed fractions
by counting transitions between four joint situations, A or
B crossed with off or on. It checked startup separately by
iterating from an empty bit. Here are the long-run results.

| H | Correct fraction | Extra correct per 100,000 over always using low |
| ---: | ---: | ---: |
| 0 | 46001/78792 | +49.50 |
| 2% | 24913/42696 | +16.39 |
| 10% | 68951/118392 | −93.76 |

At 2%, the bit is on only about 3.24% of the time. When
it is on, the odds favor A by 233 to 113. Just enough.
The comparison is with the best possible answer from the
current pair alone, 7/12 or 58⅓%. An ordinary short sample
can easily obscure such a small difference.

The exact cutoff for a 1-in-32 draw is H = 13/426, about
3.05%. Changing the draw probability helps a little. At
2%, the best probability is about 3.835%, giving 16.94
extra hits per 100,000.

Here are the best long-run gains per 100,000 from
[660](experiments/660-counter/) and 663 with identical
access to current d and past parity. Each reader can
always ignore its memory.

| Update | States | H = 2% | H = 10% |
| --- | ---: | ---: | ---: |
| Fixed deterministic | 1 | 0 | 0 |
| Fixed deterministic | 2 | 0 | 0 |
| Fresh independent draws | 2 | 16.94 | 0 |
| Fixed deterministic | 3 | 291.29 | 0 |
| Fixed deterministic | 4 | 1,497.06 | 165.71 |

Barely improving on a reader with no memory costs fewer
stored states with a random source. If two ordinary binary
bits are available, a deterministic table is far better
than the one-bit shortcut at both of these rates.

**Optimality claim.** For one bit there are four probabilities
to choose. How often should the bit turn on given an even or
odd, and how often should it turn off given each? Relabel
the states so that high, if useful, is used in the on state.
The stationary odds calculation shows that a positive gain
can only improve or stay equal when we remove odd activations
and even deactivations, then speed up both remaining
transitions until odd always clears. That leaves exactly
the proposed family. This gives a sharp cutoff of **1/27**
for any fixed randomized one-bit parity update. At or above
it, ignoring the bit is optimal. This is an algebraic bound
on all four probabilities. The 19,208 grid checks were an
attempt to find mistakes in the argument.

### What did the coin cost?

A 1-in-32 opening needs five independent fair bits if we
always draw a complete word. Testing bits until the first
one costs 1.9375 bits on average per attempted draw. With
balanced laws only half the observations are even. Using
the shortcut exposes a variable execution time, which we
keep out of the next update. A pseudorandom generator also
has persistent state somewhere. Drawing a random fixed
deterministic table just once cannot help. That averages
the performances of tables that each fail.

The general distinction has precedent. [Hellman and
Cover](https://isl.stanford.edu/~cover/papers/paper020.pdf)
studied how randomization can save memory in hypothesis
tests. [Monte and Said](https://www.microsoft.com/en-us/research/wp-content/uploads/2010/06/BoundedMemory.pdf)
study bounded memory when the target changes, including
settings in which a deterministic symmetric rule can be
optimal. Here the two actions have unequal costs and the
bit updates after prediction. We make no claim of priority
for randomization as a source of memory savings.

### Does the random source matter?

[665](experiments/665-fluctuations/) models a thermal
harmonic oscillator. Its phase is uniform. Open a gate on
a sector of 1/32 of a turn. A fresh independent thermal
state on every step recovers the coin calculation. That
costs a source of prepared states. A free oscillator keeps
its phase information, so the next gate can be predictable.

At H = 2%, all of these gates are open on average 1/32
of the time. The figures are expected long-run differences
from always choosing low per 100,000 predictions.

| What opens the gate | Extra hits |
| --- | ---: |
| Fresh independent phase | +16.39 |
| Same phase repeated | −82.81 |
| Once every 32 steps | +28.70 |
| Alternating half turns | −73.97 |
| Secretly using the hidden law | +955.55 |

The last row is a deliberately broken control. The opening
rate is twice as high in A as the nominal value, and zero
in B. Checking only the overall frequency misses this leak.
Even checking the chance of consecutive openings does not
settle the issue. Both the 32-step clock and half-turn
oscillator have zero adjacent openings.

A clock can do better because every opening pays an
immediate cost. At the next prediction, one even input
is weak evidence. The benefit arrives later if the run
continues. Regular spacing avoids wasting the chance to
collect that benefit. With no constraint on opening rate,
the best spacings among independent schedules for this bit
are seven at H = 0 and nine at 2%. At 10% the best choice
is never to open. A free-running clock carries state beyond the
bit. This comparison does not overturn the one-bit bound.

The clock result is stronger than the examples suggest.
Split any independent tape into gaps between openings. A
gap of k steps buys exactly the sum of the expected gains
from checking one through k consecutive evens. At or above
H = 1/27, every such sum is negative. Even a nonperiodic
tape cannot rescue this update on average from a blank start.
The proof in 665 includes the final incomplete gap. It
does not cover a clock that also controls which predictions
to report.

## How far can more memory go?

[666](experiments/666-flux/) extends the question to any
finite number of states. A tiny counter nearly reaches the
largest possible odds of A. Reset to zero on odd, advance
with probability p on even and stop advancing at the top.
Use high only at the top. A small p favors long strings
of evens. It also makes reaching the top very rare.

| Persistent states | Deterministic cutoff | Fresh randomized cutoff |
| ---: | ---: | ---: |
| 1 | No gain | No gain |
| 2 | No gain | 3.704% |
| 3 | 4.696% | 13.484% |
| 4 | 11.916% | 15.653% |
| Unlimited parity history | 16.667% | 16.667% |

A cutoff is the boundary **below** which some fixed update
can beat the best reader with no history. The rates are
rounded. The best update can depend on that rate. The
[deterministic enumeration](experiments/662-cutoff/) and
[unlimited-history bound](experiments/658-ceiling/) use the
same information rules.

The randomized bound sorts states by how much they favor A.
Look at the flow into and out of the most A-favoring group.
Incoming observations can improve the odds by at most 1.5
before a switch. Departures can favor B only so much, even
if every odd observation sends the machine out. The flows
must balance after allowing for the law changing while the
memory stays in place. This bounds how much better the
next state can be. Iterate that bound once per extra state.
Making advances rare brings the counter arbitrarily close
to that odds bound. This proves the cutoff. It does not
optimize the number of correct answers.

For example, use three states at 10% switching. With a
1-in-32 draw the wait for the first activation averages
1,982 updates. Only 6.17% of runs see it by update 128.
The long-run benefit is about **2.58 extra hits per 100,000**.
Switch to 1 in 4 and the evidence when active is weaker,
yet the counter reaches the top often enough for **50.60
extra hits per 100,000**. Advancing on every even loses
525 hits per 100,000. This counter uses two bits of storage
in an ordinary binary implementation, with a fourth code
unused. At 10% a deterministic counter that uses all four
codes beats both of those randomized examples.

### Does a more complicated deterministic program help?

[673](experiments/673-basin/) gives a sharp answer for
the cutoff. With k states, count consecutive evens up to
k−1, reset on odd, and use high only when full. If this
counter cannot beat low, **no deterministic parity update
with that many states can**. For k≥3, at the cutoff only
this counter, up to renaming states, can even reach odds
of two to one. That tie earns no improvement.

The proof starts at the state most favorable to A and
works backwards. Mark every state that can get there on
one even. Repeat. A new layer costs at least one state.
Each step toward the marked state can increase the odds
by only so much. What if some states can never get there
on evens alone? The proof bounds the extra information
that can enter the marked set on odd inputs. Even with
one state left outside, it cannot buy another layer.

Two separate programs checked 480 graph and rate
combinations through 16 states and cutoff brackets through
64 states. The argument supplies the extension to all
finite sizes. A different objective gives a different
answer. At 10% switching the four-state counter scores
58.485%, while a program in 660 that partly remembers
its progress after an odd scores 58.499%.

## Can the wave tell how quickly the world is changing?

We next hide H itself. Distinguish a world that flips
between A and B rarely (0.2% per step) from one that flips
often (20%). Before changing any motion we checked how much
the inputs reveal. The two worlds give exactly the same
probability of a single even observation. Even the chance
that adjacent observations agree is only 51.992% versus
51.2%. Repeated observations farther apart carry information
at the slower rate.

[664](experiments/664-volatility/) counts all short histories.
With eight parity observations, even the best program gets
only 52.62% of these rate guesses right. With sixteen,
55.76%. These numbers score the **rate guess**, a different
task from predicting the change s.

A simple counter works better with more time. Split 1,024
observations into 16 blocks. Mark a block if the counts
of evens and odds differ by at least 12. Guess slow when
more than 3/8 of the blocks are marked, breaking ties at
random. That scores 94.09% if the rate stays fixed. Reverse
the order of a slow half and a fast half and the summary
has the same distribution. It now gives no information
about which rate is current.

### A design that uses motion

The rate changes without warning. At a given rate the
underlying law still switches independently on each step.
No rate or labels reach the apparatus.

[667](experiments/667-switchboard/) tests the following
design in arithmetic. [668](experiments/668-attenuator/)
uses an incoming wave and three oscillators. The signal x
is +1 for even d, −1 for odd d in arithmetic. A cosine
of a scaled receiver position supplies its physical version.

    m = 0          # evidence for choosing an answer
    u = 0          # a short running average of x
    v = 0.040      # a slow average of the square of u
    for each pair:
        read receiver velocity shifted by 7/16 + m/2
        classify using the cuts -0.5 and +0.5
        a = retention(v)
        m = a*m + 0.0125*x
        u = 0.95*u + 0.05*x
        v = 0.998*v + 0.002*u*u

If one law persists, u has time to drift away from zero.
Squaring treats positive and negative drift the same.
The expected square is about 0.0617 at the slow rate
and 0.0284 at the fast rate. We designed a smooth ramp.
It keeps 80% of m at or below 0.030 and 98.75% at or
above 0.050. These percentages leave half a disturbance
after about 3.1 and 55.1 comparisons respectively if held
fixed. We chose the timescales and the response curve.

The physical model directs a fraction of each oscillator's
motion into an initially still partner. The position of the
third oscillator sets the mixing angle for the first. No
outside program measures v and tells the apparatus how to
behave. We supply the interactions, their timing, the
discarded modes, fresh preparations, a passive velocity
sensor and an immediate reversal of the read interaction.
Energy in the discarded modes is part of the cost.

### Does changing retention help?

**Our first prediction failed.** The arithmetic design
beat a blank instrument but lost to an ordinary fixed running
average on the main comparison. Its deficit grew when the
rate itself changed more quickly.

We used 16 training seeds and 16 fresh seeds, each with
four linked paths of 4,096 comparisons. At every step we
tested every possible fresh input with its correct weight
at the same level. The instrument then continued with just
one sampled observation. Four paths shared the draws but
differed in their starting law and rate. All four law and
rate combinations were present at each step. The reader saw
only its own path. We used seed groups as the independent
units when describing uncertainty.

| Reader on fresh streams | Mean rate duration 2,048 pairs | 128 pairs |
| --- | ---: | ---: |
| Ignore the past | 58.333% | 58.333% |
| Three consecutive evens | 58.507% | 58.506% |
| Change retention using v | 60.189% | 58.860% |
| Same retention rule told the active rate | 60.809% | 59.995% |
| Fixed memory with a changing threshold | 60.273% | 59.043% |
| Best fixed memory selected on training | 60.562% | 59.944% |
| Probability update from parity | 61.059% | 60.019% |
| Probability update from complete d | 61.330% | 60.400% |
| Told the current law | 66.667% | 66.667% |

These readers all have the same two available actions.
The positive shift changes only the answers at d = −1
and 0. It cannot change +1 to unchanged. This explains
the lower ceiling than for the full bit policy above.
The probability programs know the two possible rates and
how often to expect them to change. They carry probabilities
for four combinations of rate and law. This follows the
general idea of [estimating changing hazards from
experience](https://pmc.ncbi.nlm.nih.gov/articles/PMC2966286/).

The first fixed comparison selected one of 60 configurations
on training histories for each mean duration. At the longer
duration the changing design lost by 0.373 percentage points
with a paired standard error of 0.099 points. It won only
three of 16 seed groups. It also lost on the two unseen
rate pairs, 0.5% versus 15% and 1% versus 30%.

The cue was often right but late. Its rate guess was
correct 83.41% of the time overall in the main comparison
and only 8.40% in the first 32 steps after a rate change.
A second problem is that memory strength also changes.
At v = 0.040 the retention is 0.89375. Hold that setting
fixed and even a continuous run of evens from zero takes
m only toward 0.11765. The decision needs more than 0.125.
Reducing the influence of old evidence also makes it hard
for new evidence to register.

### Did the mechanism really change retention?

Yes, in the model. We interrupted identical histories and
changed only the control coordinate for a single update.
We then presented the same next input. At the two extremes
of the cue the measured scores differ by 0.1875 times
the previous m divided by two. Changing how much of a
stored signal survives one step affects the next reading
even if the intervening input drive is blocked.

In [668](experiments/668-attenuator/) this changed about
1.13% of weighted next answers on the four long-duration
seed groups. On this subset the wave scored 59.977%,
the arithmetic update 59.980%, a driven linear receiver
using the same external interactions 59.981%, and the
fixed-retention wave 60.354%. Uniformly shuffling the four
pointers for the read gave 57.315%. Resetting gave 58.333%.
The close match with the linear receiver leaves little
case for needing the original nonlinear wave here.

### A numerical alarm with a physical explanation

One of the checks in 668 stopped. A control rounded v to
steps of 1/4096 and came within a trillionth of a rounding
boundary. Repeating the affected histories at 52 and 80
decimal digits put all three close cases on the same side
as the original computation. This check concerns the saved
input values. It does not make the apparatus insensitive
to changes in preparation.

Look at the update when v is exactly 250 steps above zero.

    0.998 * 250 = 249.5

The squared input can only add to this. Rounding to the
nearest step, upward at a tie, cannot move v down here.
Below 250 steps the loss per update is even smaller.
Above that level the update can fall only as far as 250
or higher in a single step. Once v reaches 205 steps,
it stays above 0.050 and permanently selects the largest
retention. With a long enough run of even inputs that
level is reachable.

The finer rounded device scored **60.272%** on the long
streams, better than the unrounded design. It can get
there by losing the ability to change its memory time.
At 1/256 resolution the control freezes after its first update
and the reader scores 58.333%. More accurate arithmetic
and better prediction are different goals.

### Could a better read threshold do the job?

[669](experiments/669-tuning/) let a fixed memory choose
both its retention and its read threshold during calibration.
We chose from 39 retention settings and 66 thresholds. We
also let a second reader choose a pair of thresholds for
one fixed memory, with v deciding which threshold to use.
Both used training outcomes to calibrate. The wave design
had no such optimization. Neither reader received fresh
answers or switch times during use.

On 16 additional seed groups at the longer duration,
the original adaptive rule got 59.904%, the calibrated
fixed rule 60.533%, and the two-threshold reader 60.726%.
Both alternatives beat the original in all 16 groups.
At the shorter duration the order of the two alternatives
reversed, 59.707% for fixed versus 59.624% for two
thresholds. An improved decision after a change in the
world can come from how memory is read.

## When a single number for the switch rate misleads us

[670](experiments/670-bursts/) connects the two questions.
Take an unchanging one-bit program, now with a 1-in-256
draw. Let H alternate unpredictably between 0.2% and
7.5% in equal proportion. The average is 3.85%, above
the 1/27 cutoff for a constant rate.

| How often H changes | First 128 predictions | Long-run gain |
| --- | ---: | ---: |
| On average once in 2,048 steps | −2.605 | +0.746 |
| Redraw the rate independently each step | −7.663 | −4.556 |

Entries are expected extra hits per **million** over always
using low. The rare positive effect is visible in exact
arithmetic. In the persistent case the first 4,096 decisions
average +0.641 per million. A short startup cost can hide
even the direction of the difference.

The rate changes are independent of the program. The bit
never computes a rate estimate. A long run of evens favors
a quiet stretch, so the times when it turns on can sample
the two rates unequally. Under independent redraws that
information has no value for the next rate. A positive
gain under changing conditions can arise with the exact
same retention rule throughout.

Study 670 also derives an exact test for whether **any**
fixed randomized parity bit can help when the two rates
and their switching probability are given. It reduces the
stationary success calculation for each program to a
constant-rate one. That equivalent rate depends on the
program. It does not make the two input streams identical.
For the three pairs of rates actually used in 667 the test
rules out a benefit from any such bit at every tested
duration and throughout the range between them.

## Another test where both rates reward remembering

In the first experiment the fast rate alone was enough to
make parity history useless. [671](experiments/671-timescales/)
tried a **new problem**. We changed the two rates to 0.025%
and 2% per pair, with a mean of 8,192 pairs before the rate
changes. We also slowed the rate sensor and changed the drive.

    a = retention(v)               # from 0.95 to 0.996875
    m = a*m + (1-a)*x
    u = 0.99*u + 0.01*x
    v = 0.9995*v + 0.0005*u*u

A sustained constant x now attracts m to the same value
at every setting. Changing a still changes how quickly it
gets there. In the physical model the same control coordinate
sets the write strength and the rotation into the loss mode.
The predicted half-life with the control held fixed ranges
from 13.5 to 221.5 comparisons.

We started with a common decision threshold of 1/8.
On six fresh seed groups, variable retention got 62.651%
versus 62.158% for the training-selected fixed retention.
The gain fell from 0.494 percentage points to 0.162 when
both could calibrate the read threshold. With two thresholds
selected by the same cue, it fell to 0.102 with a paired
standard error of 0.119. That last comparison does not
settle the question. On shorter episodes the design lost
all six seed groups at the original threshold.

### Freezing the settings and trying again

[672](experiments/672-replication/) used all six readers
exactly as selected in 671. For each of 48 new seeds we
ran four paths of 16,384 comparisons on each of three
tasks. That is 9,437,184 steps. The paths and tasks share
draws. The 48 seed groups are the independent units.

Here is the accuracy of changing retention **minus** fixed
retention, in percentage points. Each uncertainty is one
paired standard error across seeds. It excludes uncertainty
from the original training and choice of task.

| Readout | Original long episodes | Unseen rates | Short episodes |
| --- | ---: | ---: | ---: |
| Same threshold 1/8 | +0.454 ± 0.036 | +0.161 ± 0.036 | −0.166 ± 0.017 |
| One threshold chosen in training | +0.074 ± 0.034 | −0.187 ± 0.034 | −0.296 ± 0.017 |
| Two thresholds selected by v | +0.038 ± 0.031 | −0.221 ± 0.031 | −0.217 ± 0.018 |

On the original long episodes the primary comparison
replicated. At 1/8 changing retention scored **62.692%**
against **62.237%**, winning 47 of 48 groups. Allowing
both readers to use v to choose a threshold gave **62.836%**
against **62.799%**, with 27 wins. The last difference
is too small here to draw a firm conclusion. A fixed
memory with this readout also outscored the original
changing design with its threshold of 1/8.

One detail matters when interpreting the shrinking gap.
Training a single threshold also changed the selected
fixed retention from 0.96875 to 0.975. We can isolate the
effect of readout in the last two rows. Both fixed readers
keep 0.975. Allowing the threshold to depend on v improved
their score by 0.049 points on the original long episodes.
That extra logic sits in the decoder. It needs the two
additional stored values u and v even with fixed retention.

The unseen rates were 0.05% and 1.5%. Short episodes kept
the original rates but shortened their mean duration to
128 pairs. Both challenges reversed the ranking with
calibrated thresholds. Even a sensor that often detects
the active rate can steer memory in an unhelpful direction.

We also replaced the incoming wave by a **linear**
oscillator. We kept the nonlinear interactions in the
control circuit. Across all 18 comparisons the differences
in accuracy were smaller than 0.009 percentage points.
A program that tracks probabilities from parity with the
correct distribution of rates scored 63.310% on the
original task. It knew the possible rates and how often
they change. It never saw which was active.

The evidence supports a designed form of adaptation.
A stored quantity controls how much of another quantity
survives. Its value can improve fresh decisions in a
restricted setting. We supplied the timing, the rule,
the loss channels and the calibration. The model does
not demonstrate learning those rules or a special benefit
from the particle-number receiver.

## Check the work

Each study has a plan, driver, two result tables and a
separate checker. For example, from the project root run

    python run.py 663
    python -B experiments/663-coin/check.py --details

The first command makes a new calculation in a build
directory. The second verifies the saved study data.
Use 672 and the folder `672-replication` for the larger
test. The wave studies use earlier receiver values and
their error bounds. Agreement between programs cannot
exclude an error shared by the underlying physical model.

**TLDR.** Fresh randomness can save one state at a very
small payoff. Counting evens reaches the deterministic
switching limit at any memory size. Our oscillator model
changes how quickly it forgets. The gain depends on the
task and shrinks with better fixed controls.
