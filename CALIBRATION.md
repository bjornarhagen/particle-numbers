# Can a wave learn to read another?

**An earlier signal can change how the same wave responds to
a fresh signal.** We found two ways to do that without measuring
anything in between. The first uses timing, the second uses two
fixed locations. We designed the comparison that turns this
memory into an answer. A fixed linear oscillator already matches
most of the decisions in the timed comparison. See the
[audit and broken models](OBSERVER_AUDIT.md) for what this
evidence can tell us about learning.

There is also a hard limit. A slightly detuned three-field
clock can return to **exactly the same state** after 456 peaks.
The fields alone cannot say which visit this is. A second
wave with a memory of the intervening motion could have more
information than the clock has by itself.

| Question | Evidence |
| --- | --- |
| Can a wave tell whether a signal changed? | [Two contacts](#what-does-the-first-pulse-leave-behind) and [two places](#can-we-remove-the-switches) |
| What if the timing is hidden? | [Different histories with the same final motion](#what-if-we-lose-the-clock) |
| Can the observer keep a direction? | [An unfamiliar sender](#can-a-blank-wave-acquire-a-useful-reference) |
| How can a small angle error spoil a count? | [Eight peaks](#when-does-a-wave-know-the-count) and [an exact return](#when-no-reader-can-win) |
| Which rhythm is best? | [Choosing the range](#is-the-golden-angle-a-better-clock) |
| Can we afford to read a wave in one run? | [Spatial resolution and noise](#what-can-one-finite-instrument-see) |

All results here concern classical equations. The time, energy
and precision numbers use model units. Each study has a plan,
a calculation, an independent check and tables in the
[experiment index](EXPERIMENTS.md#can-a-wave-learn-to-read-another).

## What does the first pulse leave behind?

Give identical observers different first signals. One sees an
intensity of 0.07, another 0.08 and another 0.09. After a pause
they all meet the **same fresh signal**, intensity 0.08.
The first observer should report an increase, the second no
change, and the third a decrease.

In [632](experiments/632-contrast/) each encounter gives the
observer a push. Between the two it swings freely. We arranged
for the starts to be half a small oscillation apart. By then
the earlier push has reversed, and a new push of the same size
nearly cancels it. A stronger or weaker second push leaves
motion in opposite directions. No one measures the observer
until after the new encounter.

There is a precedent in the project. In [69](experiments/69-memory/)
the spacing between four imposed pushes made a breathing cloud
add or subtract them. Here both pushes come from interacting
sources. Either source can be disturbed in the process.

We tried all three answers equally often for each new intensity.
Here are the results for the two short durations shared by
the main test and controls. All cases count, including errors.

| Earlier encounter | Correct lower, same or higher | Correct change or no change |
| --- | ---: | ---: |
| Leave the observer alone between contacts | 54/54 | 54/54 |
| Block first contact | 18/54 | 36/54 |
| Reset before the fresh signal | 18/54 | 36/54 |
| Supply the wrong earlier intensity, 0.16 minus the fresh one | 18/54 | 34/54 |
| Wait a full period between starts | 18/54 | 36/54 |

The **direction** comes from velocity at release. **Change**
comes from how much energy remains. That energy stays constant
during later free motion, so it can be read after any additional
delay. A rule that always reports change gets 36/54.
For longer contacts even the correctly prepared system made
mistakes. At duration 0.5 it got 24 of 27 directions and
22 of 27 change decisions right.

This is memory of a past input in the model. Simple
addition of two oscillations already explains the leading
effect. There is a smaller nonlinear interaction in the exact
equations. The observer uses the same rule every time. We
supply the pulse shapes, spacing, minimum change, switching
work and readout thresholds. The first and second sources
also leave with altered motion.

## Can we remove the switches?

[631](experiments/631-balance/) uses a spatial extension of
[570](experiments/570-corridor/). Two different carriers
couple to a blank receiver in separate regions. There is no
direct link between them. The earlier disturbance reaches
the second region before the fresh pulse can. Each region
pushes the receiver in a different direction. That choice is
built into the apparatus. The equations stay fixed after launch.

For any first amplitude between 0.1 and 0.2 and a second one
0.025 larger or smaller, the sign of a **single intensity
reading relative to one** identifies the larger pulse in an
early window. This is a proof for a continuum of inputs.
It allows 1% independent errors in the two interaction
strengths, limited position errors, averaging over a small
space and time window and intensity error up to 3 × 10⁻⁸.
The pulses need preparation energy that grows as they get
narrower. The fixed regions can exchange momentum with the waves.

[634](experiments/634-ringing/) follows the same apparatus
longer. The receiver oscillates after each push. The older
disturbance reverses first.

| Center of the reading window | Second pulse weaker | Second pulse stronger |
| --- | --- | --- |
| 31.5/128 | Below one | Above one |
| 1.8 | Above one | Above one |
| 2.8 | Above one | Below one |

All three rows hold at a common absolute error of 4 × 10⁻⁹.
For each fixed preparation of the first pulse and fixed sensor,
the two analog readings must agree at some common time because
their order reverses. A tighter bound puts the tie between 1.7
and 2.1. The time can depend on the preparation. Other
observations could still distinguish the waves.

## What if we lose the clock?

The two-pulse comparison depends on how far the observer swings
between contacts. When the delay can vary, the same final motion
can come from different intensities. We asked a more demanding
question in [635](experiments/635-delay/). Suppose we know the
entire position and velocity of the released observer, perfectly.
How much uncertainty in the time between starts can we tolerate?

Take a fresh intensity anywhere in [0.04, 0.12] with changes
−0.01, 0 or +0.01. Let the time between starts differ from
π/√2 by at most a fixed amount. For sufficiently short contacts
there are two sharp limiting values of that amount.

| Timing uncertainty in either direction | What is possible |
| --- | --- |
| Less than about 0.55832 | All three classes can be separated |
| Above about 0.55832 | Two different answers can produce the same state |
| Above about 0.79489 | All three can produce the same state |

These are strict comparisons with the exact limits in the
study. The boundary itself and the duration needed at a given
distance from it require separate analysis. The histories can
have **different delays** and different source intensities.
The clock and both departed sources are unavailable. Once
the released states coincide, their entire free futures agree.

The geometry becomes simple for short pulses. The fresh push
points along one axis. The older push has rotated by an unknown
angle. The distance of their sum from one fixed reference point
lies in a different range for each label when the clock is
good enough. As the delay range grows, these ranges meet.
A separate existence argument shows that exact coincidences of
the full states survive at small positive duration. In 40 finite
numerical searches 37 landed inside the specified input range.
Three found solutions outside it.

There is a finite error guarantee too. For contact duration
0.001 and a start interval within 0.25 of the intended half
period, the specified reader tolerates a combined error of
5.8 × 10⁻⁶ in the observer's position and velocity, weighting
the position error by √2 before taking the Euclidean length.

### A third pulse can keep the answer

The geometry suggested a physical way to do the last comparison.
In [636](experiments/636-reference/) we send one more wave of
known intensity 0.12. The delay from the second start to the
third is half a period. This turns the distance from the fixed
point into a quantity we can read as energy.
The fixed energy reader can now distinguish **which way** the
signal changed. After two pulses the earlier energy reader
reported **whether** it changed. The two-pulse velocity already
carries direction at accurate timing.

With the first interval shifted by −0.4, 0 or +0.4, and the
reference on schedule, the final energy gave **135 of 135**
correct answers across five contact durations. At each fresh
intensity we used all three labels. An extra, label-dependent
test of the mathematical bound is excluded from this score.
Without the third pulse the same fixed thresholds got 27 of
81 control cases right. That control measures reliance on the
reference. It leaves other possible decoders open.

The perfect score already breaks at small timing errors. Shift
the third start by 1/64 of a time unit in either direction and
the fixed rule misses 5 of 270 balanced cases. A 1% increase
in the reference intensity alone spoiled one of 81 controls.

The third pulse has a cost. For a first interval uncertain by
up to 0.4, the fixed thresholds start to fail at about 0.02670
of uncertainty in the next interval in the short-contact limit.
Even the best energy-only reader encounters overlapping ranges
above about 0.03412. These limits concern the specified family
and clock errors. Applying an identical third pulse on the
same schedule cannot separate two states that were already
identical. It helps keep a distinction that is still present
at the second release.

## Can a blank wave acquire a useful reference?

Imagine receiving a message whose meaning depends on how the
sender labels clockwise and counterclockwise. You need one
piece of information about the sender before you can read a
fresh message. [623](experiments/623-observer/) makes that
ambiguity exact. The source has an orientation and each new
wave has an independent sign of rotation. Reversing both
leaves everything an untrained intensity observer sees unchanged.
With balanced signs even a perfect movie cannot beat a coin flip.

The first encounter can leave a pattern in the observer. A
reference wave with a known direction lets opposite orientations
write different stripe spacings. After free flight the observer
interacts with a fresh message. The two waves disturb one another.
There is no intervening measurement or adjustment.

The two-site reader got **252 of 504** matched cases correct.
A spatial comparison using intensity and its rate of change
got **204 of 504**. At the shortest test time that second
reader got 132 of 168. As the stored pattern oscillates through
zero, the result can reverse. A follow-up predicted when this
would happen and got the signs of all 24 targeted controls
right. This explains why the promising short test failed to
generalize.

### A record that survives separation

[628](experiments/628-transfer/) changes the first encounter.
A traveling source now supplies a direction tied to the sender.
After the second encounter we remove the source and compare the
magnitude of the observer's momentum with a predetermined level.
Free motion conserves that momentum. There is no need to catch
the output at one special instant after release.

On the prescribed matched grid this gave **372 correct, 26
wrong and 2 undecided in 400**. All 48 matched cases in the
short primary window were correct at the fine threshold.
Resetting the observer or removing the initial motion gave 8
correct out of 16 each. These are numerical comparisons on a
designed grid. Several preparations repeat or are related by
symmetry. They do not give an accuracy estimate for a natural
population of waves.

The sensitivity is severe. At the shortest contact a required
margin of 10⁻¹² in momentum left every case undecided. The
short-contact signal can shrink as the **tenth power** of the
test duration under this schedule. We supplied the timing,
traveling preparation and threshold. The calibration encounter
has a real cost in energy and the on/off switches do work.

## When does a wave know the count?

The [two-rhythm counter](experiments/600-beats/) has a clock and a
marker. At each peak of the clock, imagine drawing an arrow for the
marker. A reader that knows the turning rate can compare one arrow
with the possible directions for peaks 0 through 511. After
calibration the reader gets one angle, with no time or peak number.
The marker is built from both a position and a velocity.

### Repeating the original test

The first five cases were selected after trying several fits on
old data. [622](experiments/622-calibration/) repeated the fit on
those data and then integrated the equations again. A coupling
error of just one millionth in either direction gave 247 and 197
wrong labels with the nominal reader. A straight-line fit to
the first eight labeled peaks fixed every error. The reader
got all **2,520** later labels right across the five cases.

That lasted only as long as the early angles were accurate. Add
0.0001 radian to readings 1 through 7 and leave every later
reading alone. The fit then misses **621** labels. The reason is
that one fifth of this bias enters the estimated step. At peak
511 the predicted angle has moved by 102.2 times the original
error. The smallest worst-case angular tolerance across the
five runs was about 0.0000164 radians for the eight-peak fit.
Training on 32 peaks lifted that figure to about 0.0000991,
with fewer labels left to test.

* Delaying the calibration readings by 0.00001 time units made
  no mistakes on those five runs. We predicted some.
* Silently skipping peak 3 in the eight-peak calibration made
  **all 503** subsequent labels wrong in each original run.
  Dropping every seventh later sample left each surviving
  answer unchanged.
* Of four new fixed couplings, three decoded perfectly. The
  other gave 56 misses with eight training peaks. Changing the
  coupling after training produced 46 and 56 misses in two
  other trials. Fitting an unknown starting direction helped
  but still left 57 and 56 misses in two changed launches.

### Why a deliberate error helped

The simpler reader that uses only launch and peak 7 got **795**
answers wrong on the original data. The same bias that damaged
the eight-peak reader repaired every one. In [626](experiments/626-distortion/)
we derived a reason from the equations. Both the clock peak
and the marker move slightly from where the linear model puts
them. At peak 7 the resulting shift is about −0.000134 radian
at the original amplitude. Adding 0.0001 happens to cancel much
of it. A different amplitude or a different peak can spoil that
coincidence.

We calculated the first correction to the angle as a function
of direction and launch amplitude. Here the reader knows the
launch amplitude and uses the same correction rule across
couplings. The 30 trajectories include previously studied
settings. Each comparison scores the same 504 later peaks.

| Eight-peak fit | Errors in 15,120 readings |
| --- | ---: |
| Original | 3,442 |
| Correct only the training angles | 1,205 |
| Correct both training and later angles | 0 |

These three rows reuse the same trajectories. We tested different
ways of reading the record, with no change to the recorded wave.
The correction is a calculation by the reader. The wave did not
change its own counting rule.

## When no reader can win

Consider two hypothetical clocks. If both could have given the same
training angles and the same final reading, but at different peaks,
no rule can always tell them apart. [627](experiments/627-limits/)
gives an exact test of this possibility for constant-speed rotation
with bounded angle errors. It covers both a known and a completely
unknown starting phase. Here the query is known to be after training.

For example, allow uncertainty of 0.0000001 turn per step in the
rate and 0.00016 turn in each reading. With an unknown starting phase,
training through peak 16 guarantees every label from 17 to 511.
Keep the same test range and lose just the final training reading.
Now **55 and 511** can give identical records. The first and last
surviving labels control this worst-case bound. Losing a known
interior sample has no such effect. If the missing index itself is
unknown, a shift of the whole record can be invisible even with
perfect angles.

### A return of the entire wave

There is a reason the gap of 456 keeps appearing. At the nearby
ratio 721/456 the ideal marker makes 721 turns in 456 clock cycles.
It points in exactly the same direction again.

[630](experiments/630-return/) takes this further. At the original
amplitude 0.0001, **some coupling between 0.25000039676 and
0.25000039877 brings every field and every velocity back to launch
at peak 456**. At peak 228 the clock is momentarily still. At
one endpoint of the certified interval the marker is moving
backward then, at the other it is moving forward. The proof
tracks the same clock peak continuously in between. Somewhere
both stop together. Starting at rest, the system retraces its path
by time reversal. The outward-rounded interval above encloses the
exact one used for the sign check.

The proof combines a mathematical argument with exact integer
checks of the full nonlinear equations. It proves existence within
a small interval, without identifying a unique setting. On that
orbit, even peaks **8 and 464** have identical states. A second wave
brought in fresh at either point will also respond identically.
A wave that has traveled with the clock may already carry different
memories. Those would be extra state outside the three-field clock.

### Trying to break the perfect score

[633](experiments/633-detuning/) moved the couplings close to the
return and froze the same correction before running. It made
**191 errors in 24,192 readings**, versus zero in 12,096 new
control readings. One near-return case with no errors had an
estimated joint angular tolerance of only 5.5 × 10⁻¹⁰ radian.
Even shrinking the amplitude can hurt. Along the approaches
tested, a small bias from using the nominal velocity scale
eventually makes this particular reader lose the last 56 labels.
This last statement is a post-test limiting argument. Only the
exact repeat defeats every reader of the instantaneous full
state by the reasoning above.

## Is the golden angle a better clock?

In [625](experiments/625-ratios/) we set each ratio by hand through
the coupling. The two directions around the circle have identical
gaps, so turning by the golden ratio tests the golden angle as
well. We fixed the nominal launch energy and count range, used
the same calibration lengths and tested the same ratio errors.
The time to peak 511 varies with the design.

| Chosen ratio | Smallest gap in 512 ideal directions, in turns | Separation in peaks |
| --- | ---: | ---: |
| √(5/2) | 0.00069348 | 456 |
| Golden ratio | 0.00118624 | 377 |
| √2 | 0.00086655 | 408 |
| √3 | 0.00138122 | 209 |
| π/2 | 0.00003014 | 226 |
| 829/512 | 0.001953125 | 21 |
| 809/512 | 0.001953125 | 231 |
| 13/8 | 0 | 8 |

Two rational settings attain the best possible minimum gap of
1/512 turn, since 512 gaps must sum to one. **Both repeat at
the next peak** in the ideal model. The golden angle beats the
original design at this horizon. Even √3 beats the golden angle
here. A result about an unknown horizon or a different measure
of spacing can rank them differently.

These gaps concern linear clocks. In the full dynamics with
the nominal reader, 829/512 tolerated a larger angular error
than the golden setting. Yet at a ratio increase of four
millionths and 32 calibration peaks it made 18 errors while
the golden setting made none. π/2 missed 120 of 512 at nominal
settings. Its close return comes from 355/226. We saw no
evidence that the equations preferentially choose a ratio.
The preparations impose it.

Counting clean scores alone can also be misleading. Across all
24 settings, 18 eight-peak fits and 19 longer fits succeeded.
When the tests also required marker error 10⁻⁹ and timing error
10⁻⁵, only one of the eight-peak fits met our sufficient bound.
Eighteen of the 32-peak fits still met it.

## What can one finite instrument see?

For arbitrary smooth signals there is no uniform resolution
that captures every difference in bounded time. [604](experiments/604-resolution/)
gave many examples at bounded energy. Even a perfect movie can
miss a distinction when the observer has exactly the wrong
shape ([619](experiments/619-movie/) and [621](experiments/621-offset/)).

Consider a more specific question. Take 1,024 pulses in a ring.
Each pulse points along one of two perpendicular axes, alternating
between the axes. Choose its sign. Flipping all the signs on
either axis gives an equivalent pattern. Initially even the
entire intensity movie is identical for every ideal pattern
until signals have had time to meet.

* [624](experiments/624-aperture/) proves that one exposure of a
  blank observer can recover **1,022 relative bits**. As three
  neighboring pulses overlap, the outer pair add or cancel.
  The middle pulse points along the other axis. The intensity
  therefore tells us one relation between two signs. Following
  those relations around each axis reconstructs the word.
* The sensors need spatial alignment, a time window and an
  absolute intensity error at most about 1.68 × 10⁻¹⁰ at this
  size. Doubling the number of cells divides that error budget
  by sixteen. There is no unlimited supply of readable bits.
* [629](experiments/629-exposures/) lets the height of each pulse
  vary by a factor of two. A weak pattern and a different,
  stronger pattern can now give **exactly the same array**
  in one synchronized exposure. With at least 2,048 cells and
  the stated error budgets, one near-launch reference plus
  early and late exposures restores the guarantee. The reader
  subtracts the single-pulse contributions so that the remaining
  contrast reveals the relative sign.

These are analytical results for restricted families and passive
sensors. One run still needs many spatial channels. Arithmetic,
sensor storage and a common grid come from the apparatus.

## How this fits earlier work

* [Righetti, Buchli and Ijspeert](https://robotcub.org/misc/papers/06_Righetti_Buchli_Ijspeert.pdf)
  gave oscillators an explicit way to change their own frequency
  and keep it after the input stops. Our observer keeps a changed
  state. We have yet to show that it learns an unfamiliar clock
  rate or its own rule for labeling peaks.
* [Hughes and colleagues](https://arxiv.org/abs/1904.12831)
  connected wave dynamics to recurrent neural networks and
  trained wave systems on temporal data. Our fixed settings
  came from analysis and preparation. No training algorithm
  optimized the medium.
* [McKilliam and colleagues](https://arxiv.org/abs/1211.0374)
  studied phase fitting with wrapping and noise. Here a nearby
  nominal rate allows local unwrapping. Our worst-case question
  is whether even one later label can be ambiguous.
* [Van Ravenstein](https://www.fq.math.ca/Scanned/27-1/vanravenstein.pdf)
  studied circle spacing and the golden section across changing
  horizons. Our fixed-range comparison explicitly allows
  choosing a denominator for the requested range.
* [Lassas and colleagues](https://arxiv.org/abs/2006.13193)
  studied recovery of a coefficient in a semilinear wave equation
  from boundary measurements. We fix the interaction and ask
  which features of the initial data a finite observer can recover.
