# 638 · Does an ordinary oscillator explain the decisions?

Try to falsify the need for a nonlinear
wave to perform the comparisons in
[632](../632-contrast/), [635](../635-delay/)
and [636](../636-reference/). No fitting,
training, threshold search or selection
after seeing these trajectories.

## Held-out inputs

Use 632's spatially uniform equations.
Use δ=.01, Ω=√2 and T=π/Ω. A source
of level Z has initial intensity δZ,
with rotating launch speed as in 632.
Contact duration is h each time.
The starts are 0, T+u, 2T+u+v.
The inputs have levels X=Y−s, Y, 12.
Only the observer carries over.

For every Y in

    4.17, 5.17, 6.17, 7.17, 8.17, 9.17, 10.17, 11.17

use each label s=−1,0,+1 at each
timing setting. Hold out all these
levels and durations from the earlier
scores. They are deliberately chosen
design points, not random samples.
Before freezing we rejected a draft
with eight distinct fractional parts.
That would have made X alone identify
the target by a lookup. Here each X
from 5.17 through 10.17 occurs with
all labels. Count remaining edge
leakage separately. No draft trials
were run.
Use j=1,2,4,8,16,32 with h=j/96.
Use timing codes k=0,…,9 in order

    (u,v)=(0,0), (−.35,0), (.35,0), (−.54,0), (.54,0),
          (−.59,0), (.59,0), (0,−.03), (0,.03), (T,0).

## Baselines and outputs

For the simple oscillator take zero
initial position x and velocity p.
Set x″+2x=−2δZ during a contact,
zero right side otherwise. Linear
energy is p²/2+x². Compare an impulse
of equal area at **each contact end**
and the exact rectangular force.
The latter must multiply both complex
output records by the same factor
exp(iΩh/2) sinc(Ωh/2) relative to
the impulse, with sinc(a)=sin(a)/a.
The full model uses x=C−1, p=C′,
E=p²/2+(1−C²)²/4 at release.

Use a fixed reader of each released
state, never given Y, s, offsets,
time index or other trials. For
z=−(p+iΩx)/(2hδ), compute

    D = Re z after two pulses
    B = √[E/(2h²δ²)] after two
    F = |12−z| after two
    R = √[E/(2h²δ²)] after three.

Classify D by cuts ±.5 into −1,
0,+1. Read B>1/√2 for change.
For F and R use **the same**
636 nominal thresholds for ε=.4,
even outside their design range.
Read +1 below (11+12 cos(.4/Ω))/2,
−1 above (12+13 cos(.4/Ω))/2,
else zero. Ties at either D cut
give zero too. F is an external
two-coordinate reading. R requires
the extra pulse. Score on full
precision and check saved values.

## Tables and controls

In tests.csv use the 1,440 trials
in j,k,100Y,s order. In controls.csv
take j=2,8,32 and k=0,1,2 on the
same levels and labels, with five
codes m=1,…,5 outermost, 1,080 rows.

1. Block first coupling.
2. Reset observer before fresh pulse.
3. Replace history with level Y+1.
4. Replace history with level Y.
5. Replace history with level Y−1.

Codes 3–5 pool every history with
every target at fixed Y, retaining
the distribution, breaking the link.
Repeated physical trajectories count
as deterministic comparisons. Shuffle
order by visiting cases in reverse in
the checker. Also challenge the task
itself by asking if X alone leaks s.

Columns in both tables

    m j k y s
    impulseD impulseB impulseF impulseR impulseCode
    linearD linearB linearF linearR linearCode
    waveD waveB waveF waveR waveCode

Use m=0 for tests, y=100Y, encode
scores to 10⁻¹² and decisions as
1000(D label+1)+100(B change bit)
+10(F label+1)+(R label+1).

## Predictions and failure criteria

* On k=0 and j≤4 predict perfect
  classification of all four outputs
  with all three models, also with
  additive errors up to .05 on each
  score. Expect all three R classifiers
  perfect for k=1,2 in this regime.
  Any miss breaks the respective claim.
* Expect exact linear B to stay perfect
  at k=0 on every duration while the
  nonlinear B fails somewhere. Expect
  at least one decision difference
  between wave and linear across the
  grid. Count such differences by task,
  including successes only one achieves.
  Report maximum absolute changes in
  scores. If perfect classification
  also holds for linear, accuracy there
  cannot establish nonlinear necessity.
* Blocked, reset and pooled replacements
  should give exactly one third correct
  on each three-way target and at most
  two thirds on change, regardless of
  the nonlinearities. Blocked and reset
  must give identical scores. Failure
  indicates a coding or design issue.
* Predict full-period D fails for at
  least two thirds at j≤4. Expect a
  difference between F and R on some
  cases. Good decisions under small
  clock errors need not survive larger
  errors or show learning.

Use 632's two independent integration
methods at two resolutions and separate
analytical implementations of both
baselines. Require absolute refinement
and replay differences below 10⁻⁷ on
scores, energy errors below 10⁻⁸
and matching decisions. Document
failures and any needed refinements.
