# What does the observer actually compute?

**A past input leaves motion that affects the next result.**
That is the memory claim. We chose the inputs, spacing and
thresholds. At the right time, one push nearly cancels another.
A simple linear oscillator reproduced 1,414 of 1,440 decisions
made by the wave in a test with a known reference. That includes
cases where both gave the wrong answer.

The most useful failure was in our checks. We broke one of the
two directions of an interaction. Every new classification in
that test still passed, and so did energy balance. Measuring the
departing source exposed the defect. If a claim depends on that
interaction, a test of the final answer alone is too weak.

An observer here is a variable with a position and a velocity.
It has no objective or access to the answer. We can ask whether
examples improve its decisions on a fresh input. Evidence that
it discovers a comparison rule would require a further test.

The [passive echo](#can-the-mechanism-make-its-own-reference)
shows how a fixed path can supply a third push. The
[noisy examples](#does-experience-help-on-a-fresh-input)
show how averaging can look like learning.

## The contract

Take three possible earlier intensities, 0.07, 0.08 and 0.09.
Follow each with **the same 0.08**. The answers should be up,
same and down. A function of the second input alone cannot tell
which of the three trials this is. An old push changes the
velocity that the next push encounters.

Here is the simplest version of the program. It uses units
of 0.01 for intensity. At perfect timing and in the limit of
short contacts the first two lines are signed pushes. The
remaining lines describe the proposed small third pulse and
the reader.

    state = earlier                        # 7, 8 or 9
    state = fresh - state                  # 1, 0 or -1
    score = abs(third - state)             # 0.75, 0.25 or 1.25 for third = 0.25
    if score in {0.5, 1} then return miss
    if score < 0.5 then return same
    if score < 1 then return up
    return down

In the actual test no program reads the first two numbers and
subtracts them. Each source acts on the receiver for a time h.
Between contacts the receiver swings freely. We arranged for
the starts to be half a small oscillation apart. This reverses
the previous push. The direction of motion is enough to read
the sign right after contact two. Energy drops the sign. A third
push shifts the origin before we measure the size of the motion.
After release the energy remains constant, so this reading can
wait. The third push in [636](experiments/636-reference/) was
much larger and used different thresholds.

## Does the code solve the equations?

In [637](experiments/637-audit/) two new implementations started
from the potential energy. One followed the radius of the source.
One followed its two Cartesian components with the spin reversed.
They used different time steps, update algorithms and readers.
Neither reused the original update or scoring functions.
This follows the consistency, refinement and independent
comparison approach described in
[NASA's verification guide](https://www.grc.nasa.gov/WWW/wind/valid/tutorial/verassess.html).

| Earlier study | What we reran | What matched |
| --- | --- | --- |
| [632](experiments/632-contrast/) | 783 two-contact trials including controls | Direction and change flags |
| [635](experiments/635-delay/) | 40 saved attempts to reach a specified end state | Target hit and input validity, including three outside the range |
| [636](experiments/636-reference/) | 2,025 reference trials including stress cases | Energy decisions |

All 3,671 flags agreed. The maximum difference from the saved
measurements checked was below 2.31 × 10⁻¹⁰. This checks the
saved launches in 635. It does not repeat the search for them,
check its derivatives or establish its proof. Both programs
could also share a wrong assumption about the model.

We corrupted one velocity and one answer separately in memory.
Both checks caught both changes. Then we disabled the effect
of the receiver on the source by treating its position as
always one in the source equation. With the prescribed launch
speed the source now travels in a circle of constant intensity.
The receiver feels a static potential. That is why even the
energy check passed, contrary to our prediction. At h = 1/16
the intact second source changed intensity by up to about
0.000000865. The broken model predicted zero.

| Intervention on 75 fresh cases | Direction correct | Change correct |
| --- | ---: | ---: |
| Original | 75 | 75 |
| Broken reaction on the source | 75 | 75 |
| Extra free time h, a start versus end time bug | 75 | 73 |
| Block first contact or reset the receiver | 25 | 50 |
| Cycle the earlier inputs among the three answers | 0 | 25 |

Those last two rows are checks on information flow. A reset
leaves identical inputs for three different answers. Cycling
the histories always supplies a history for a different answer.
The target is used to construct and grade trials. The readers
receive only their specified measurements and fixed parameters.
Time and fresh intensity are balanced across answers. The first
intensity can give partial information at the edges of its range.
The studies also check interior levels or quantify this leakage.

## What needs a nonlinear wave?

[638](experiments/638-oscillator/) replaced the interacting
fields with a fixed oscillator. It gets a constant force during
each contact. The same clocks and readers apply. The following
counts cover eight new fresh intensities, three labels, six
durations and ten timing pairs. We deliberately included hard
cases. They have no assumed probability in nature.

| Reader | Wave correct | Linear correct | Same decisions |
| --- | ---: | ---: | ---: |
| Velocity after two contacts | 797 | 798 | 1,431 |
| Change from energy after two | 1,095 | 1,104 | 1,431 |
| Distance using position and velocity after two | 1,035 | 1,060 | 1,408 |
| Energy after the known reference | 1,091 | 1,094 | 1,414 |

Both models got the last row right on all 432 cases with
the third pulse on time and first timing error at most 0.35.
Across the whole row the wave alone was right 11 times and
the linear oscillator alone 14 times. Reusing the two-contact
reading with different third delays gives repeated observations.
We count the grid as designed, with no significance test.

**A stronger challenge** is to vary each input separately
between low and high. Measure the effect of increasing the
first input, then repeat with the second input high. A sum
of two independent fixed responses predicts exactly the
same effect both times. [642](experiments/642-separation/)
found a small difference in the nonlinear velocity. It also
appeared when the source ignored the receiver. Even a linear
oscillator could imitate the leading difference if we let the
second input secretly move the clock. Fixed scheduling and
independent checks of the outgoing wave matter.

At h = 1/32 in the first crossed test the difference between
the full and one-way interactions was just 3.41 × 10⁻¹⁰ in
the combined velocity measurement. The theory predicts that
this difference shrinks as the **fifth power** of h. Halving
the width therefore costs about a factor of 32 in required
precision for that diagnostic in the short-pulse regime.

The clock limit from 635 survives this comparison. Two different
histories can give the same entire released state if the first
interval is sufficiently uncertain. Any common future sequence
then acts on identical states. Supplying a copy of the second
input can add information from outside that state. It changes
the question.

## Does the copy have to match?

In [639](experiments/639-copy/) the fresh level Y runs from
4 to 12 in units of 0.01. The proposal was to supply another
source with **1/32 of its intensity**. At h = 1/64 we reproduced
all four exploratory counts.

| Start interval errors | Wave correct | Linear correct |
| --- | ---: | ---: |
| Both on time | 99/99 | 99/99 |
| First ±0.02 | 194/198 | 196/198 |
| First ±0.4 | 66/198 | 66/198 |
| Second ±0.4 | 198/198 | 198/198 |

An error in the first interval rotates the whole earlier push.
An error in the second rotates what's left after cancellation.
That remainder is much smaller when the first interval is right.
With a first-interval error of ±0.4, every answer in that grid was
“down”. Balance alone explains the 66 hits.

With perfect timing **any third level strictly between 0 and
0.5 works in the short-contact limit**. For the same third
level Z the three scores are Z, 1−Z and 1+Z. The smallest
distance to a wrong decision is the smaller of Z and 0.5−Z.
It is largest at 0.25. If Z must be proportional to Y, the
endpoints 4 and 12 force a compromise. Matching their worst
margins gives the proposed 1/32 and a margin of 0.125.

On eight held-out levels and 13 timing pairs the proposed
copy got **270/312** at h = 1/64. The fixed 0.25 got 273.
Matching the average source preparation energy also gave 273.
Pairing the strongest second pulse with the weakest reference
and vice versa gave 277 with the very same set of reference
costs. Removing the pulse gave 196. The two-contact velocity
reader got 280 but needs an observation at release. None of
these counts establishes a universal ranking. Even with exact
timing the copy dropped to 22/24 at h = 7/64.

[640](experiments/640-margins/) asks what happens when the
clock is the limiting resource. For the first interval alone,
maximizing the tolerable error moves the proportional gain from
1/32 to about 0.00959. The limiting tolerance goes from 0.01980
to 0.02881 time units. Finite pulses can fail even 1% inside
a limiting threshold. See the study for gain uncertainty, both
clocks, the exact inequalities and the failed predictions.

### Why does an early pulse behave differently from a late one?

The receiver itself changes how fast it swings. There is a
useful way to see this exactly. Let C be its position, p its
velocity and I the instantaneous signal intensity. In the
following two-component state the real part is p. The other
part measures displacement in a way that includes the nonlinear
potential. Its length squared is twice the receiver energy.

    V = p + i (C² − 1)/√2
    dV/dt = C (i√2 V − 2I)

When C is positive, count time in steps of C times the usual
time step. In this clock the motion is exactly a driven linear
oscillator. This does **not** give a free simulator. Both the
new clock and the drive depend on the changing system. But it
explains why timing shifts with the first input and why a pulse
of fixed physical duration has a different effective strength.

[646](experiments/646-phase/) used this identity to predict
corrections before new runs. On the shortest control grid the
largest score error was about 0.00679 without corrections,
0.000127 with the clock alone and 0.00000386 with both. This
is an approximation to the continuous score. A preset clock
adjustment based on the middle of the intensity range improved
the count at h = 1/64 from 180 to 183 out of 189. It still
requires a clock we supply. Across 3,969 controls the simple
prediction disagreed with 163 wave decisions. After both
corrections it disagreed with three. The same leading correction
works even with no reaction on the source.

## Can the mechanism make its own reference?

There are three distinct operations.

1. **Prepare a fresh weak source.** In 639 the launch program
   knows Y. It creates the amplitude and computes a new rotation
   speed for it. Reducing the intensity by 32 reduces the
   amplitude by √32. The old and new rotation speeds differ.
2. **Use the outgoing wave.** In
   [643](experiments/643-attenuation/) a scheduled splitter
   scales both the field and its velocity. Letting the disturbed
   wave travel freely first gave 27/27 at h = 1/512 and nominal
   timing. Splitting first and then waiting gave **9/27**. A
   smaller amplitude changes how this source evolves. The
   schedule, auxiliary field, discarded branch and work needed
   for the split are part of this implementation.
3. **Build the delay into a path.**
   [641](experiments/641-echoes/) changes the source equations.
   It couples the same receiver to two ideal strings. A fixed
   joint on the second string reflects part of the outgoing wave.
   The return arrives after a round trip. There is no intermediate
   measurement, scheduled switch or newly generated third pulse.

```mermaid
flowchart LR
    X["First pulse"] -->|first string| C["Receiver"]
    Y["Second pulse"] --> J["Fixed joint"]
    J -->|transmitted pulse| C
    C -->|outgoing wave| J
    J -->|weaker echo| C
    J -->|escaping energy| F["Far string"]
    C -.->|one observation| S["Energy thresholds"]
```

The first spacing comes from the initial pulse locations. We
chose the joint distance and power reflection ratio. We pay
32/31 of the desired second pulse energy at launch because the
joint rejects part of the incoming pulse. The complete energy
account counts returning energy only once. No physical sensor
or laboratory hardware was built.

At h = 1/512 the echo gave 21/21 on the first reading. Without
reflection the same transmitted pulse gave 14/21. Keeping
the same launch energy instead changed the transmitted pulse
and gave 7/21. Suppressing the first pulse gave 7/21 and cycling
the earlier inputs gave 0/21. All 21 answers with reflection
also survived an error of 0.01 in the normalized score. At
h = 1/8 a correct unchanged answer became an incorrect increase
when we waited another 0.125 time units. The strings stay coupled,
so the receiver's energy can keep changing.

### Can the answer survive every later echo?

**Yes under explicit assumptions.** [645](experiments/645-persistence/)
gives a bound for every fresh level from 4 to 12 and all three
answers. Use the specified lossless strings, exact initial
spacing and geometry, width 0 < h ≤ 1/512 and power reflection
1/32. Once the main part of the first echo has arrived at
time 2π/√2 + h, any single reading from then on works if
the score error is at most 0.01.

The proof first bounds the error at the end of the first echo.
Then it bounds how much all remaining waves together can change
the score, even while a pulse is arriving. At h = 1/512 those
two costs are at most 0.07422 and 0.01583. Together they leave
more than 0.03495 of the original 0.125 margin. The scripts
check the inequalities with exact arithmetic. The proof is
written out, without a formal proof assistant.

The later echoes do matter. Their signs alternate and their
leading strengths shrink by 1/32 each time. The final effective
ratio in the short-pulse limit is 1/33. An error of −0.123
can leave the first answer correct and flip the next one.

There is a practical cost. At h = 1/512 the tested inputs
cost about 129 to 423 model energy units to launch. At score
one, the receiver holds only 7.63 × 10⁻¹⁰. Shorter pulses raise
the launch cost if strength stays fixed. Reducing the strength
can cap that cost, at the expense of finer measurements. The
bound excludes damping, a sensor that drains energy and errors
in the placement of the launches or the reflecting joint.

### What breaks permanence?

[648](experiments/648-loss/) adds friction proportional to the
receiver velocity. We kept every echo, including its tail.
Two new programs followed six returns and agreed on every
decision. They followed 96 trajectories, with 12 readings on
each. At both widths, 1/512 and 1/8192, the same number of
cases passed at the end of each return.

| Damping | First echo | Third echo | Sixth echo |
| --- | ---: | ---: | ---: |
| 0 | 12/12 | 12/12 | 12/12 |
| 0.001 | 12/12 | 12/12 | 12/12 |
| 0.015 | 12/12 | 11/12 | 10/12 |
| 0.03 | 8/12 | 8/12 | 8/12 |

The first two rows look identical. Their long-term behavior
differs. With **any positive linear damping** in this setup,
the total push available from the remaining echoes dwindles
and friction drains the motion. The score tends to zero.
The same reader eventually says “same” for every input. This is
a statement about that reader. A decaying signal may still
contain information recoverable with finer measurements.

After setting the plan we found an upper bound on the lifetime.
For positive damping γ up to 0.03, by time 9/γ after launch
even adding 0.01 to the score leaves it below 0.5. For example,
at γ = 0.015 the bound is 600 time units. Some decisions already
failed before time 16. This is a conservative mathematical bound
on when all answers have become identical.

There is a second failure even without friction. For Y = 4
and a decrease at h = 1/8192, subtract 0.123 from each reading.
The first two shifted scores were 1.00185 and 0.99799.
Crossing 1 flips the answer exactly as 645 predicted.

## Does experience help on a fresh input?

[644](experiments/644-examples/) poses a different task. There
is a hidden baseline. Each earlier example is one unit above
or below it. The fresh signal is the baseline or differs from
it by one. Tell which. The instrument never sees the hidden
baseline or the answer. We use equally weighted combinations of
noise signs, shorten the contacts as we add examples and space
the examples one full period apart. Their pushes now add.
The fresh signal comes half a period later.

| Examples | Fixed wave reader correct | Ordinary averaging |
| ---: | ---: | ---: |
| 1 | 16/48 | 16/48 |
| 3 | 160/192 | 160/192 |
| 5 | 576/768 | 576/768 |

The table is for h = 1/32. Both tested durations gave identical
decisions for every nominal input in the wave, linear oscillator
and arithmetic versions. Repeating the first example three times,
resetting, or crossing every replacement history with every
answer brought the three-example result back to one third.

Why did five do worse? Three noise signs have to agree unanimously
to push the average more than half a unit off target. With five,
four agreeing signs are enough. That happens more often in this
particular noise model. A decoder told the exact noise law can
already get 40/48 with one example, equalling the ordinary
three-example rate. More examples help under a fixed reading rule.
The apparent gain depends on what that reader already knows.
Total contact time for the examples is fixed. Waiting time,
source preparation and the number of switches grow.

### Try changing the noise

With an odd number of examples and noise exactly ±1, multiply
the difference from the average by the number of examples and
round. An odd result means no change. An even result usually
gives the direction by its sign. Zero is ambiguous even if
we saved every input. We noticed this rule after the first
tests and fixed it before new trials in
[647](experiments/647-decoder/).

With seven examples the rule got 1,532/1,536 on the new wave
trials. Change the possible errors to −1.4, −0.2, 0.2 and 1.4,
all equally likely. The mean and variance stay the same. On
the **same three-example task** the rule that had achieved
23/24 in exact arithmetic now gave 108/192. Plain averaging
with the original cuts gave 152/192. On the wave tests with
four fresh levels those proportions held exactly. A reader
given the new distribution got 748/768 from the wave.

In fact a single raw pair suffices under the new noise law.
The possible differences for the three answers never coincide.
Taking an average can throw away that information. This example
shows why the data given to the decoder matter as much as the
motion we simulate.

**Follow-up.** Changing the noise broke a particular decoder.
[649](experiments/649-universal/) subsequently found a single
fixed rule that reaches both three-example optima, 23/24 and
187/192, from the exact difference. It also recovers those
fractions on a fresh nominal wave grid. The reader need not
be told which of those two laws is active. [When does
experience help?](ADAPTATION.md) tests a new pair of laws
where that information changes the best decision.

## What would change the conclusion?

* **Memory.** Hold the new signal and schedule fixed. If erasing
  the old motion preserved the same varied answers with no
  replacement channel, we would suspect a leak in the test.
* **Mechanism.** To claim that source recoil is essential, show
  a task where the intact wave succeeds and matched one-way
  controls fail with the same observations and error budgets.
  Our ordinary direction task fails this standard.
* **Learning.** More examples can improve prediction here.
  The fixed instrument accumulates evidence using a rule and
  timing we chose. To show adaptation beyond that, vary the
  input law without telling the apparatus which law applies.
  Test fresh outcomes against averaging and a fixed decoder
  given the same observations, resources and preparation.
* **Hardware.** The damping result rules out permanence for
  this reader in the stated lossy model. A useful instrument
  needs a guaranteed time window with a finite sensor budget
  and a clock that can be a little early or late.

Each study has a local plan written before its trials, a driver,
a separate check, the two result tables and a guide. The
[experiment index](EXPERIMENTS.md#what-does-the-observer-actually-compute)
links all twelve. Some follow-ups reuse earlier solvers. The
guides identify those dependencies. The independent equation
test was 637. From the project root, `python run.py 637` runs
the audit in a build directory. To check the saved results
without regenerating them, use
`python -B experiments/637-audit/check.py --details`.
