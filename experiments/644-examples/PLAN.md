# 644 · Does more experience help?

Test a narrow claim about learning
from examples. A fixed instrument
predicts the change of a new input
from a hidden baseline. Do **different**
noisy examples from that baseline
improve fresh decisions relative to
one example, repetition, erasure and
unrelated examples? Can ordinary
averaging account for the gain?

## Design

Use the rotating launches of
[632](../632-contrast/), Ω=√2,
T=π/Ω, δ=.01 and h=j/32 with
j=1,4. Levels below are in units
of δ. Use every combination of

    Y=4.23,5.23,…,11.23
    s=−1,0,1
    n=1,3,5
    q=(q₁,…,qₙ) in {−1,1}ⁿ.

Set μ=Y−s. Expose the same observer
to fresh sources Xᵢ=μ+qᵢ for h/n
each. Space their starts 2T apart.
Then T after the last example starts,
apply **fresh** Y=μ+s for h. Thus
total example time in contact stays
h. Elapsed time and number of launches
grow. Only the observer carries over.
There is no measurement or feedback
between pulses. This is a balanced
finite enumeration with a noiseless
test signal. Count edge leakage via
one input and separately score
μ=5.23 through 10.23 where each μ
appears at all three labels. That
subset alone can leak via Y.

At release use D=−C′/(2hδ), with
cuts ±.5 as in [638](../638-oscillator/).
Report +1 above, −1 below and 0
between, including ties. Compare
to the exact linear receiver of 638
and arithmetic D=Y−mean(Xᵢ) with
explicit access to every input.
None of these readers gets the target
or μ. Test sensitivity to an additive
score error up to .05.

Challenge the reader itself for n=1.
The limit D=s−q₁ can only equal
−2,−1,0,1,2. A reader told the noise
law should map the nearest of these
values to −1,0,−1,0,1 respectively
(arbitrary −1 for ambiguous zero).
Use the wave D, count half ties or
out-of-range rounding as failures.
This alternative has extra knowledge.

## Controls

Use n=3 and the same grid. Modes

1. Repeat X₁ in every example slot.
2. Erase the state immediately
   before Y. For arithmetic set
   the stored mean to zero.
3. Replace μ by Y+1 for examples.
4. Replace μ by Y for examples.
5. Replace μ by Y−1 for examples.
6. Change the 2T spacings to 2T−.1.
7. Change the 2T spacings to 2T+.1.

Pool 3–5 to cross every example
history with every label at fixed
Y and q. Keep the last spacing T
in every case. Repeated launches
are deterministic controls.

## Predictions

* Arithmetic accuracy should be
  1/3, 5/6, 3/4 respectively as n
  increases. The drop at 5 is a
  predicted threshold effect.
* At j=1 expect identical nominal
  decisions from all three methods
  even with .05 score uncertainty.
  Expect the extra-knowledge reader
  to reach 5/6 on n=1.
* At j=1 expect n=3 nominal wave
  accuracy at least .25 above each
  of n=1, repetition, erasure and
  pooled replacements with the fixed
  reader. Also require this gain over
  n=1 for the interior μ subset.
  Expect 1/3 under erasure or pooled
  replacements. Expect at least one
  decision to change under clock stress.
* Report every miss and test whether
  j=4 preserves the same behavior.
  If the linear calculation also
  succeeds, improvement alone cannot
  show that nonlinearities are needed
  or that the instrument learns a rule.

## Evidence

Use tests.csv for m=0 and controls.csv
for m=1,…,7. Write 2,016 and 2,688
rows respectively, sorted by the
first six integer columns

    m n j y s word
    arithmetic linear wave
    arithmeticLabel linearLabel waveLabel oracle
    source on off departing reset final

Here y=100Y. The least significant
bit of word selects q₁, with bit 1
meaning +1. Use 9 in oracle for
unavailable or failed rounding.
Save scores and energies in units
of 10⁻¹², decisions as integers.
Sum wave source launch energies,
signed switch works, outgoing source
energies and signed reset work across
all contacts. Keep final observer
energy. Compare the physical time,
state, precision and preparation costs.

Use 632's two numerical methods at
two resolutions, with independent
linear solutions and independent
readers. Require refinement and
replay errors below 10⁻⁷ for scores,
10⁻⁸ for energies and balances,
with identical decisions. Report
any adjustments needed.
