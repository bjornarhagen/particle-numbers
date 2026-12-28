# 657 · Can the reciprocal read stay in the dynamics?

The project proposed moving
[654](../654-pointer/)'s observation
later, after the write, to remove
the exact opposite read impulse.
Test whether this really protects
the stored motion from feedback.

## Shared setup

Keep 654's launches, h=1/64,
pointer, period P, A and B regimes,
a=.95, λ=−log(a)/P, W and δ=.01.
Use the first paired seed 653101,
zero switching, 512 steps, the
same Y,s,q quantiles and conditional
current counts. Both paths start
with a blank pointer. Test these
seven schedules.

0. 654 read at release, exact
   immediate inverse, write at P/4.
1. Same with the inverse omitted.
   The modified velocity now
   affects W at the write.
2. Write at P/4, read at P/2
   using the new potential below.
   Keep all reaction on both
   coordinates. No inverse.
3. Same but alternate write errors
   +.001,−.001, starting positive.
4. Same with alternating read
   errors, exact write.
5. Same with alternating write
   errors +.01,−.01, exact read.
6. As mode 2 with the effect of
   the read on M suppressed. This
   deliberate fault tests how much
   the output depends on it.

Keep releases P apart. Errors are
in model time and common to all
labels. Keep the same write
potential at the actual write
time, with W=(1−C)/(√2δh).
For modes 2–6 use read potential

    −2δh(C−1)(7/16−√a M/2).

Read +C′/(2δh) after that impulse,
since the free velocity reverses
to leading order. Retain ordinary
cuts ±.5, exact ties are errors.
Discard C only after both events.
Count the receiver overlap with
the next launch. No external
measurement selects an impulse.

## Predictions

For mode 2 expect an exact recurrence
of the post-read state

    r=−√a M,  b=M′+λM,
    r_new=a r+(1−a)cos(π W),
    b_new=a b−δh√a(C_read−1).

At the next write expect a velocity
kick on C proportional to b, even
when the read reaction has no effect
on the sampled M. Attempt to measure
it by comparison to mode 6. Predict
agreement in r even if scores differ.
The current d participates in this
write before its prediction. Compare
to arithmetic including that input.

Expect mode 1 to lose accuracy
against mode 0, mode 2 to beat
the exact memoryless 7/12 on
these histories, and larger write
errors to amplify the feedback.
Check adversarial ±.01 score error
without disturbing later dynamics.
Compare matched decisions over all
current s,q for each realized past.
Keep energy changes at every event.

## Tables

In tests.csv record sampled steps
1,2,4,8,16 and multiples of 32
through 512. Sort 294 rows by
mode, start (0=A or 1=B), step.

    mode start step y d W shift read M B kick score answer

Use y=100Y, d=s−q. Save W, shift
added to the score by the read,
unshifted signed read velocity in
score units, post-read M and
B=M′+λM, write kick on C, final
score and answer. For mode 0 use
the state after the inverse.

In controls.csv sort 14 rows by
mode, start. Use columns

    mode start total base arithmetic pointer safe differ hits
    maxKick readWork writeWork heat final discarded

Total is 512·120. Count conditional
correct weights for sign(d), the
arithmetic parity shift, the wave,
the wave at ±.01 and disagreement
of wave versus arithmetic. Use
pre-update arithmetic for 0,1 and
post-update for all others with
ideal d and cos(πd). Hits counts
correct realized trials out of 512.
Use the maximum absolute write kick
on C and signed energy changes for
read including any undo, write,
pointer dissipation, final pointer
energy at the next release, and
discarded receiver energies. These
last six fields concern the sampled
trajectory. Scale continuous values
to nearest 10⁻¹². Other fields are
integers.

Use two independent solvers at two
resolutions. Seek refinement and
agreement below 10⁻⁶ in scores
and energies, balance within 10⁻⁷,
identical decisions and counts.
Report failures and sensitivities.
