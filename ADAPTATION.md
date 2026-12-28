# When does experience help?

**The same two input values can call for different answers.**
That happens when an earlier sequence reveals something about
the kind of errors the instrument is making. We found an
example where the best possible reader of the current pair
gets 58.33%. Give a statistical reader 64 earlier comparisons
from the same environment and that rises to 69.96%. None of
those comparisons comes with the correct answer.

We also built an oscillator that uses its earlier motion to
change a later prediction. A simple weighted average explains
almost everything it does. Its advantage disappears when the
environment changes too often. We supplied the way to gather
evidence and the rule for acting on it.

## First, a shortcut in the old experiment

The [previous study](experiments/647-decoder/) showed how
badly one decision rule could fail if we changed the noise.
It left open whether we could write **one rule that always
achieves both best counts**. An exploratory project note
suggested checking which answers the two laws actually require.

[649](experiments/649-universal/) checked the old experiment
at a common length of three examples. Write d for the fresh
level minus the average of the earlier levels. The original
errors are ±1 and the changed errors are ±0.2 or ±1.4,
with independent uniform choices. The two noise
laws share 11 possible values of d. At each of those 11,
at least one answer is optimal under both laws. Even a lookup
table is optional.

    k = round(15 * d)
    if k is odd then return unchanged
    if k > 0 then return up
    return down

This works because multiplying each possible error by five
gives an odd integer. Three of those sum to an odd integer.
The detailed counts settle which sign to prefer in ambiguous
cases. The rule still uses knowledge of both sets of possible
errors and the number of examples.

| Observation | Original noise | Changed noise |
| --- | ---: | ---: |
| Exact average, one fresh level | 23/24 | 187/192 |
| Wave velocity, four fresh levels | 92/96 | 748/768 |
| Wave velocity, examples spaced 0.1 later per interval | 53/96 | 463/768 |

The nominal wave test at contact width 1/32 recovered the
required integers even with an extra 0.02 error in the scaled
velocity. For exact arithmetic the sharp error radius is 1/30,
excluded. Errors that large can merge observations requiring
opposite choices about whether there was a change. Rounding to
0.2 instead of keeping exact d produces three conflicts. With
one repeated error instead of three independent draws, the
correct direction at d = 0.4 can reverse.

The shortcut solves the old average problem under the stated
conditions. It gives no evidence that the observer has to
learn which noise law is active.

## A task with genuinely conflicting answers

An exploratory project note proposed two new error generators.
Each row below has 40 tickets. Pick one at random. Keep the
generator hidden. The two rows have the same possible errors,
mean zero and variance one.

| Noise q | −2 | −1 | 0 | +1 | +2 |
| --- | ---: | ---: | ---: | ---: | ---: |
| A | 1 | 16 | 6 | 16 | 1 |
| B | 4 | 4 | 24 | 4 | 4 |

Choose the true change s uniformly from down, same and up,
represented by −1, 0 and +1. Choose fresh level Y independently.
The first level X includes the noise.

    X = Y - s + q
    d = Y - X                  # the visible difference

The task is to recover **s**, not simply the sign of d. One
unit denotes 0.01 of physical intensity in the wave tests.
Each comparison gets a new s, q and Y. The noise generator can
persist or switch between comparisons. No past s or q is shown.

Take X = 7 and Y = 8. The visible difference is +1. Which
answer should a program give?

| Hidden generator | Down | Same | Up | Best answer |
| --- | ---: | ---: | ---: | --- |
| A | 1/23 | 16/23 | 6/23 | Same |
| B | 4/32 | 4/32 | 24/32 | Up |

Under A, choosing same gains 10 tickets over up. Under B,
it costs 20. With initially equal odds, the evidence **before
the current pair** must favor A by more than two to one to
justify changing the decision. The unequal denominators above
also tell us how likely this current difference is under each
generator. Comparing the ticket counts includes that evidence
exactly once.

### What can a perfect program do?

For equal starting odds, no program given just the current
X and Y can beat 7/12 on average. Y is independent and gives
no additional clue once d is known. Every other current-only
measurement generated from those same inputs with a common
schedule and blank instrument inherits this bound. It includes
the position, velocity and departed sources. It would fail if
we encoded the regime in the launch timing, the choice of Y,
an initial phase or a row identifier. A programmer with access
to the random seed or the other stream could also cheat.

Knowing the generator gives an upper bound of 17/24. The
fresh noise still prevents perfect recovery. Here is the full
result for a persistent generator, from exact weighted counts
in [650](experiments/650-evidence/).

| Earlier pairs | Best use of all differences | Best using only even versus odd |
| ---: | ---: | ---: |
| 0 | 58.33% | 58.33% |
| 1 | 58.54% | 58.33% |
| 8 | 62.61% | 61.42% |
| 16 | 65.22% | 63.73% |
| 32 | 67.95% | 66.47% |
| 64 | 69.96% | 68.99% |

The evidence is in how often particular differences appear.
For instance, the absolute difference 2 occurs 34 times in
120 under A and 16 times in 120 under B. Seeing it once
changes the odds by 17/8, just enough to cross the decision
threshold. A single even difference only multiplies the odds
by 1.5. Switching the rule on every even difference drops
accuracy to 55.83%. Getting the most likely environment right
and maximizing the number of correct predictions are different
objectives.

## Where did we put the calculation?

We tried three ways to use earlier inputs. They make very
different demands on the reader and on the clock.

### 1. Let the reader extract an earlier input

In [651](experiments/651-history/) we shorten the first
pair of contacts by a factor of eight. The final velocity,
after scaling, is close to

    d + previous_d / 8

Both differences are small integers. Round once to get d,
then multiply the remainder by eight and round to get the
previous difference. The reader changes its decision only
when the old difference has magnitude two. This gets one
extra answer right per 480 predictions. An ordinary driven
linear oscillator works just as well. A program given the
raw pairs needs to save only one bit.

At width 1/32, an error of 0.02 in that score still permits
recovery on the test grid. At 0.07 an adversary can erase
the entire advantage by making different histories look
identical, even if we redesign the decoder.

### 2. Let the original receiver act on the evidence

[652](experiments/652-rotation/) uses ordinary cuts at
−0.5 and +0.5. The period of the free wave depends slightly
on how strongly the old pair excited it. Wait long enough
and a previous difference of three rotates almost completely
out of view. A difference of two still shifts the answer.
That gives one extra correct prediction per **720** on
average. At width 1/32 the wait is **1,185,185 periods**.
We chose that wait using the equations. The simulation
skipped complete turns using the amplitude-dependent period
and checked the shortcut on short runs.

A score linear in the two differences with ordered cuts
cannot do this. For a fixed current d its answers have to
move in one direction as the old value increases. Changing
an answer at two without also changing an expensive endpoint
at three requires bending back. A program with both numbers
can just use `d + old * (9 - old * old) / 18`. It makes
the same nominal decisions. The wave result needs a stable
environment, controlled timing and negligible friction.

### 3. Build an extra oscillator that changes the next answer

[654](experiments/654-pointer/) adds a damped oscillator
called the pointer. Here is the short-contact approximation
that explains its operation.

    m = 0
    for each pair:
        score = d + 7/16 + m/2
        predict down below -0.5, up above 0.5, same inside
        m = 0.95 * m + 0.05 * (+1 if d is even else -1)

The physical simulation receives two waves per comparison.
A fresh receiver converts their difference into motion. An
interaction with the pointer shifts that receiver's velocity.
The reader observes this one velocity and applies the cuts.
Exact ties count as misses. We immediately reverse the read
interaction. A quarter period later the receiver's position
sets the force that writes to the pointer. The next pair
arrives on a fixed schedule. No label or answer selects a
force.

**We designed the even/odd test.** The write force contains
a cosine that repeats every two difference units. Even
differences occur 60% of the time in A and 40% in B. The
damping makes recent evidence count more. A strong enough
positive memory moves the answer up one step at d = −1 or
0. This one-sided shift misses the opportunity at +1. Even
with perfect information about the generator, this design
tops out at 66.67% in the arithmetic limit.

For example, hold X = 9, Y = 8 fixed. A blank pointer says
down. Three even differences in a row move m from zero to
0.142625. That crosses 1/8 and the next answer becomes
unchanged. The same inputs with three odd differences still
give down. This is a test of what stored state can cause.
It takes the distribution of **fresh** answers to tell us
whether that effect is useful.

## Can the pointer keep up?

After each pair the hidden generator can switch with a fixed
probability H. The instrument gets no notice. We used the
same first 16 paired seeds in [653](experiments/653-switching/)
and [654](experiments/654-pointer/), with 512 steps per
path. These are percentages correct. The wave width is 1/64.

| Reader | H = 0 | 2% | 10% | 50% |
| --- | ---: | ---: | ---: | ---: |
| Current pair alone, reset or blocked write | 58.33 | 58.33 | 58.33 | 58.33 |
| Told which generator is active | 70.83 | 70.83 | 70.83 | 70.83 |
| Statistical update given both laws and H | 70.41 | 62.88 | 58.90 | 58.33 |
| Arithmetic even/odd average with the shift | 63.82 | 60.86 | 57.98 | 56.59 |
| Wave with pointer | 63.82 | 60.85 | 57.98 | 56.61 |
| Wave with adverse final score error up to 0.01 | 62.82 | 59.56 | 56.62 | 55.17 |
| Read the opposite path's pointer | 46.88 | 50.82 | 54.92 | 56.59 |
| Replace the cosine with a linear write | 57.98 | 58.08 | 58.03 | 58.13 |

Each pair of paths had opposite generators, shared random
quantiles and identical schedules. At each step we held each
history fixed and tested all possible current changes and
errors with their true weights at the same Y. This lets us
compare responses to identical X and Y. Only a single sampled
pair enters the next state. Replaying many possible fresh
inputs does not create extra independent histories. The
pointer beat 7/12 in 16, 16, 6 and 0 of the 16 seed pairs
respectively.

A fair random shuffle of the two memories before a test
read gives equal weight to keeping and swapping them. That
makes its exact expected score the mean of the pointer and
opposite-path rows, or 55.84% at H = 2%. This is an
independent diagnostic read. The next step keeps the original
state in each path.

The current-only, informed and arithmetic counts matched
exactly between the two studies for the same seeds. Our first
cross-check also asked the arithmetic and physical versions
of the opposite-path control to match. That check failed.
They use different signals. We kept both controls separate.
Even with no switches the two rounded 63.82% entries differ
by 140 correct tickets out of 1,966,080.

The statistical program keeps one odds ratio. It multiplies
by the likelihood ratio for the last d, then transfers a
fraction H of each side's probability to the other. The
calculation here uses growing integers to keep the threshold
test exact. The wave pays for preparation, timed interactions,
discarding receivers, a calibrated force, damping and a passive
sensor. At this width 0.01 of score corresponds to 0.000003125
in velocity. Equal pairs and time steps do not establish equal
implementation cost.

**What goes wrong at a switch?** In the larger 64-seed test
at H = 2%, the arithmetic approximation scored 51.16% on
the switch, 53.84% one to seven steps later, and 60.10%
eight to 31 steps later. Old evidence now favors the wrong
answer. The statistical program also paid a switching cost.
Telling it there would never be a switch reduced its overall
score to 56.49%.

## Could the sampled histories have fooled us?

For the original pointer we can bound the chance of getting
the **next** answer right, averaged over all histories drawn
from the model. That is a different claim from guaranteeing
any one run. Start the hidden generator with equal chances.
Allow any pointer position in its operating range at the
start of the last 128 pairs, with the prescribed velocity.

| Switch probability | Lower bound | Upper bound | Compared with 58.33% |
| --- | ---: | ---: | --- |
| 0 | 63.413% | 63.969% | Better |
| 2% | 60.156% | 60.855% | Better |
| 10% | 57.354% | 58.179% | Worse |
| 50% | 56.057% | 56.943% | Worse |

Two separate calculations support these outward-rounded bounds.

1. [659](experiments/659-enclosure/) bounds the wave's
   differential equations by carrying intervals that include
   rounding and the missing terms in each integration step.
   Two implementations used different coordinates. At width
   1/64, the velocity signal differs from d by at most
   0.0006501 and the later position signal by at most
   0.0010276, both in normalized units. This checks all
   seven differences at eight levels from 4.31 to 11.31 in
   steps of one. It also checks a second width, 1/8.
2. [655](experiments/655-window/) follows an approximate
   pointer on a grid. It bounds how far the real pointer
   could be from that approximation and counts the exact
   probability of every grid position. For the lower bound
   it charges every uncertain decision against us. At 2%,
   adding another 0.01 error to **both** signals still gives
   at least 58.87%. With that extra error at 10%, the bounds
   leave the comparison open.

These are computer-assisted bounds for the specified
mathematical model. They rely on exact timing, an immediate
inverse, the specified grid of inputs and the stated motion
between interactions. A real clock or a finite-duration
read would need separate tests.

### What if we cannot undo the read?

[657](experiments/657-feedback/) found a failure that a
short run could easily understate. Drop the inverse and the
receiver writes part of the pointer's own shift back into
memory. As the pointer nears the switching threshold, that
shift approaches half a unit. The cosine then approaches
zero. Even the most favorable update cannot push hard
enough to overcome damping. Starting from rest, **every
sequence on the width 1/64 grid gives the memoryless
decisions**. The study derives this first for ideal pulses
and then bounds the finite-width error.

A second design writes first and reads half a period after
release. That removes the inverse, changes the sign of the
velocity we read and includes the current pair in the
average. It needs overlapping receiver channels. On **one**
paired seed with no switches the original scored 64.05%,
omitting the inverse scored 58.33%, and reading later scored
63.75%. Alternating the write time by ±0.01 time units
reduced the last result to 59.24%. Suppressing the read's
reaction on the pointer changed a later velocity but left
every counted answer unchanged. Checking only decisions
would have missed that broken link.

The first numerical run failed our 0.000001 refinement
criterion with a change of about 0.000007. A mistimed write
amplifies small position errors. Finer preparation and free
flight, with position measured relative to equilibrium,
brought the change below 0.000000021. A second solver agreed
within 0.0000000017 on the stored values. We kept the
original criteria.

**Beyond the one sampled pair of streams.**
[661](experiments/661-delayed/) tracks the two different
thresholds caused by writing before we read. After 128
earlier pairs, with exact timing and the same width 1/64
grid, the delayed device scores between **60.08% and 60.64%**
at 2% switching. At 10% it scores between **57.39% and
58.05%**. At 2% even an additional 0.01 error in the final
score leaves a lower bound above 58.82%. This error is
confined to the sensor. The clocks, impulses and pointer
evolution are ideal. The bounds for the two schedules
overlap, so we cannot say which schedule is better under
these conditions.

## Is 10% too fast for any reader?

No. At 10%, even just the last eight exact differences give
an optimal 58.95%. Using only their parity still permits
58.64%. The original pointer's loss at this rate belongs
to that particular design.

For an exact limit, give the reader a sequence in which
**every** old difference has magnitude two. Each one
multiplies the odds of A by 17/8, the largest possible
factor. Before the next decision we still have to allow
for an unseen switch. With H between zero and one half the
best possible next odds are

    t = (17/8) * old_odds
    next_odds = (H + (1-H)*t) / ((1-H) + H*t)

Ask what happens right at the required odds of two. If the
update cannot move past two from there, it cannot do so
from any lower value either. [658](experiments/658-ceiling/)
proves the converse as well.

| Earlier evidence | Strict gain possible exactly when |
| --- | --- |
| One complete pair | H < 1/27 |
| As many even/odd observations as needed | H < 1/6 |
| As many complete pairs as needed | H < 3/13 |

The current pair is always available in full. A wave given
only those inputs and its own dynamics cannot exceed the
complete-pair limit. The parity bound requires the device
to retain only that one feature per pair. Tiny deviations
from the ideal cosine could encode more.

The difference between possible and useful is large.
At 23%, six earlier pairs permit a strict gain. Even
unlimited history adds **less than one third of a correct
answer per million predictions** in expectation. These
cutoffs concern unannounced symmetric switches in the range
0–50%. If the generator always alternates, old observations
become useful again.

### How little memory would a program need?

[660](experiments/660-counter/) tried every fixed deterministic
update table with up to four states. Each step can read the
full current difference. Only even versus odd can enter
the next state. There is no hidden clock, access to the
true change or future data. We score long-run average
accuracy, so a one-off improvement at startup does not count.

At H = 10% **four states are necessary and sufficient**.
One simple program stores two bits.

    streak = 0
    for each pair:
        if streak == 3:
            use the rule for A
        else:
            use the rule for B
        if d is even: streak = min(3, streak + 1)
        else: streak = 0

Rule B returns the sign of d. Rule A changes the answers at
−1 and +1 to unchanged, and at 0 to up. The streak counter
gets 58.485% at 10% switching. The best of the 65,536
four-state tables gets 58.499%. It lets a single odd value
after a strong run cost two even values to recover, instead
of three. Only 144 labeled tables permit any sustained gain.
At H = 2%, three states suffice.

The two bits cover persistent state alone. The logic and
sensor are extra. For example, we could use the unshifted
velocity in [659](experiments/659-enclosure/) and round it
to the nearest integer at either width, even allowing an
extra 0.01 of error. The program then does the work. If
the update may inspect all of d, or an outside clock stores
part of the history, the minimum above no longer applies.

The best four-state rule at 10% gives up its advantage
at about 11.75%. The simple streak counter keeps helping
until about **11.92%**. [662](experiments/662-cutoff/)
checked the continuous range from 0% to 50%. No fixed
deterministic four-state parity update can keep a strict
long-run gain beyond that point. The ceiling for three
states is about 4.70%. One or two never suffice under
these conditions.

We reduced the tables to 951 distinct groups of mutually
reachable states after removing duplicate state names.
For each state the question is whether it occurs more
than twice as often under A as under B. Two calculations
checked where the weighted difference in those probabilities
can change sign near and above each proposed limit. This
still leaves room between 11.92% and 16.67% for a reader
that stores more of the parity history.

**What if a coin is available?** The four-state theorem
requires deterministic updates. The [follow-up](FORGETTING.md)
finds a strict gain with two states at 2% and with three
states at 10% when independent random draws enter the
update. The reader still needs the random source. The
follow-up also tests whether an oscillator can change
how quickly it forgets.

## What, if anything, learned?

* **Storage.** In 651 a velocity preserves an earlier
  difference. We programmed a reader to extract it.
* **Adaptation by a fixed rule.** In 654 earlier inputs
  change the next measured velocity and sometimes improve
  the accuracy on fresh inputs. We chose the memory decay,
  force, timing, shift and thresholds. An ordinary weighted
  average predicts almost every answer.
* **Estimation from experience.** In [656](experiments/656-unlabeled/)
  a statistical program estimates an unknown noise distribution
  using four counts of signed differences and the number
  of examples. For instance,
  d = +3 is possible only when s = +1 and q = −2.
  Since +1 occurs one third of the time independently of q,
  three times the observed frequency of +3 estimates the
  probability of −2 noise. Other edge counts recover the
  remaining probabilities.

We gave the estimator that model of how the data are formed.
We withheld the actual probabilities in a new pair of laws.
After 48 unlabeled examples, the program got 58.90% on a
fresh pair. A program told the equal mixture of those laws
but given no history can get at most 50.42%. Giving the
statistical reader both candidate laws raised it to 67.71%.
Reversing the hidden law at the last moment dropped the
estimator to 33.67%. These are exact averages over the
training histories and next observation.

The new laws have an easier cue in the signed mean. A
simpler reader can use just the excess count of −3 over +3
if it knows those two laws. Also, on a separate pair of
held-out laws in 653, the generators remain distinguishable
yet **knowing the law cannot improve the answer**. Both
allow a common optimal decision. That is the same trap that
motivated our audit of 647.

The statistical estimator learns probabilities under
explicit assumptions. We have no evidence that the wave
discovers the update, learns which feature matters or
selects a memory time on its own.

## What would change the conclusion?

The strongest next test is to give the device several
environments that reward different memory times. Fix the
apparatus before choosing the environment. Keep the clock,
new levels and current pairs independent of the hidden law.
Change the law without announcing it. A device that adjusts
its own response should beat a single fixed memory time on
fresh cases. Compare it also with the best small digital
rule on the same sensor readings. If resetting an alleged
memory has no effect, look for the missing input channel
before crediting the memory.

## Background and reproduction

[Glaze, Kable and Gold](https://pmc.ncbi.nlm.nih.gov/articles/PMC4584511/)
study how evidence should be discounted in a changing
environment. [Berg, Shayevitz and Ordentlich](https://arxiv.org/abs/2005.07445)
study fixed finite-state rules for distinguishing two biases
in independent trials. Here the bias can switch and the
target is the current change. [Tanaka and colleagues](https://arxiv.org/abs/1808.04962)
review physical systems used to transform inputs for a
readout. This motivates keeping separate accounts of what the
physical state stores and what the output program supplies.
The counts, cutoffs and device designs here are specific to
our tasks.

The [study index](EXPERIMENTS.md#when-does-experience-help)
links the plans, code, tables, checks and assumptions.
These plans document project decisions, including exploratory work.
They provide no independent evidence of preregistration.
Follow-up deductions are identified in the study guides.
The checks use separate calculations. Some reuse earlier
solver code as documented. The error bounds are arguments
backed by integer checks and independent implementations.
They have no formal proof assistant verification.

From the project root, run `python run.py 654` to generate
the pointer tables under `build/` or use
`python -B experiments/654-pointer/check.py --details`
to check the saved tables. For the continuous-time bounds
on the 56 input pairs,
run `python -B experiments/659-enclosure/check.py --details`.
Keep Python assertions enabled.
