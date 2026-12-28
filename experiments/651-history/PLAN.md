# 651 · Does one unlabeled pair help on the next?

The project proposed following
[647](../647-decoder/) with the
two persistent laws in this round
and the physical state of [632](../632-contrast/).
Carry two differences in a single
velocity. Supply the reader's rule
before seeing any trajectories.

## Hidden state and scoring

Start with A or B equally likely.
For each of two pairs independently
choose Y from 5.43,6.43,7.43,8.43 and
s from −1,0,1, both uniform. Take
q=−2,−1,0,1,2 independently with
masses in units of 1/40

    A   1 16  6 16 1
    B   4  4 24  4 4

Put X=Y−s+q, d=Y−X. Predict only
the second s. Neither s is given
to the apparatus. Both pairs use
the same law in the main test.
Also cross the two laws and mix
the earlier one independently.
Count weights exactly. Check upper
bounds from raw current X, Y alone,
current pair, known regime and
both complete unlabeled pairs.

## The apparatus and readers

Launch four fresh rotating sources
at 0,T,2T,3T with T=π/√2. Use
intensities .01 times the earlier
X,Y then the current X,Y. Earlier
contacts last h/8, current ones h.
Start at C=1 at rest. The receiver
alone travels between contacts.
Release at the end of the fourth.
Use D=−C′/(.02h). Also predict D
from an ordinary linear oscillator
and ideal arithmetic d+o/8 with
o the earlier difference.

Round D to nearest integer d′, then
8(D−d′) to nearest integer o′. Clip
each to [−3,3], with ties toward
+∞. These are the nearest allowed
pairs. Baseline returns sign(d′).
The A rule returns 0 for |d′|=1,
−1 for d′=0, otherwise sign(d′).
Parity chooses A if o′ is even.
History chooses A only if |o′|=2.
All other branches use baseline.
The rules have no access to levels,
regime, labels, clock errors or
prior observations of C. Include
worst-case errors of .02 and .07
in D, checking every attainable
rounded pair, including endpoints.

## Predictions before fresh runs

Under a persistent equal mixture
expect current-pair optimum 7/12,
known-regime optimum 17/24. Earlier
|o|=2 gives likelihood ratio 17/8,
just above the 2 needed to switch
labels. Expect gain 1/480, using a
known fixed decoder. One parity bit
should fail to improve, and switching
on even should hurt. Expect a strict
loss when crossing laws or making
them independent with the history
rule unchanged. Test if this gain
is also the optimum with both raw
pairs. Check current level leakage.

For h=1/32 predict faithful recovery
of both differences in every nominal
wave and linear run even with .02
error. Test whether .07 breaks the
gain. Expect reset or blocked old
links to erase the benefit. Challenge
the decoder at larger h or a shifted
last launch. Record any failures.

## Tables and tolerances

Write tests.csv ordered by
mode,j,oldY,Y,o,d for both levels
in hundredths and both differences
from −3 through 3. Put h=j/32.
Mode 0 uses j=1,4,8. Modes 1–4
use j=1 only. In order, reset C
before contact three, block both
early links, shift the last start
by −.1 or by +.1. Adapt release to
the actual end, without adjusting
the decoder. Write 5,488 rows

    mode j oldY Y o d linear D old now blind parity history

Use 10⁻¹² units rounded to nearest
for linear and D. The other columns
are integers. old and now are o′,d′.

In controls.csv summarize exact
weights in mode,j,prior,current
order for the same seven settings
and all four ordered regime pairs,
0 for A and 1 for B. Write 28 rows

    mode j prior current total baseline informed arithmetic linear
    blind parity history safe02 safe07 pair02

Total weight per row is 16·120².
Report exact baseline and informed
decisions from d with no wave.
Arithmetic and linear use the fixed
history rule, as do safe counts.
The pair count checks both actual
differences recovered at .02.

Use both 632 solvers at two rates,
agreement and refinement within
10⁻⁷ on D and the linear result,
balance within 10⁻⁸, identical
rounded decisions and all counts.
Independently verify ideal bounds
and summarize launch and timing costs.
