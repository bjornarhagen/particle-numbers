# 654 · A pointer can move the next answer

**For a stable hidden regime the
pointer raised conditional accuracy
from 58.33% to 63.82% on these
streams. Frequent changes turned
the benefit into a loss.** An
ordinary parity average predicted
almost every decision.

In [651](../651-history/) the
external reader extracted an old
difference from a measured number.
Here the stored motion physically
changes the measured velocity. The
reader only compares it to two
fixed cuts. We designed the parity
response, memory time and shift.
The apparatus does not discover
any of these rules.

## The task

As in [653](../653-switching/), the
pair is X=Y−s+q, Y. Predict s,
uniform on −1,0,1. A hidden
regime sets the noise q.

| q | −2 | −1 | 0 | 1 | 2 |
|---|---:|---:|---:|---:|---:|
| A, out of 40 | 1 | 16 | 6 | 16 | 1 |
| B, out of 40 | 4 | 4 | 24 | 4 | 4 |

The observed difference d=Y−X
is even 60% of the time in A and
40% in B. No labels or noise values
are provided to the device.
Here is the arithmetic comparison.

    score = d + 7/16 + m/2
    predict by ordinary cuts −.5 and .5
    m = .95 m + .05 × (+1 for even d, −1 for odd d)

Start m at zero. Each current
answer uses only past contributions
to m. The physical model gets
two input waves, without an exact
d or an external parity test.

## What we installed

Use [632](../632-contrast/)'s fresh
receiver C and rotating launches
δX and δY, δ=.01. Each contact
lasts h. They start half a period
apart with Ω=√2 and P=2π/Ω.
Release C at the end of contact two.
The next pair releases P later.

The pointer M starts at rest at zero.
It evolves between impulses by

    M″+2λM′+(2+λ²)M=0,    λ=−log(.95)/P.

The coordinates (M,(M′+λM)/Ω)
rotate clockwise at Ω and shrink by
exp(−λt). For an integrated impulse
potential U the two momenta change by
minus its two derivatives, while
positions stay fixed.

1. **Read.** At release apply
   U=2δh(C−1)(7/16+M/2).
   C′ changes by −2δh(7/16+M/2)
   and M′ by −δh(C−1). Observe
   −C′/(2δh) after the kick. The
   only external decision uses
   the two cuts. Assume the sample
   is instantaneous and passive.
2. **Undo.** Apply −U before
   any motion. This restores both
   velocities. No observed value
   controls the inverse.
3. **Write.** After P/4 let
   W=(1−C)/(Ωδh). Apply
   K M cos(πW) with
   K=Ω(1−a) exp(3λP/4), a=.95.
   Then discard C. Prepare a fresh
   C for the next pair and keep M.

Assume the release state M=m,
M′=−λm. This holds initially.
At the write M=0 by rotation.
Its velocity receives −K cos(πW).
The reciprocal kick on C is

    −K M π sin(πW)/(Ωδh).

It vanishes at this phase. The next
3P/4 rotation gives exactly

    m_next=a m+(1−a)cos(πW),
    M′_next=−λm_next.

This proves the recurrence by
induction. At small h the released
D=−C′/(2δh) tends to d. A quarter
period converts that velocity into
position, giving W→d as well.
Hence the designed force implements
the arithmetic comparison in the
short-contact limit. The period
of the cosine in displacement is
2Ωδh. Its small physical scale is
part of the supplied mechanism.

## Why the gain is limited

For integer d, −1≤m≤1, the shift
is in [−1/16,15/16]. It changes
the sign rule only when m>1/8,
then only at d=−1 and 0. Those
answers go up by one. A tie counts
as a miss. Exact arithmetic updates
never give 1/8 since the numerator
over 20ⁿ is odd for n≥1 and
20ⁿ/8 is even for n≥2. The first
step is ±1/20.

By the weights in [650](../650-evidence/),
switching those two answers gains
20 of 120 in A and costs 40 in B.
Over equal exposure to both, the
ideal gain is

    [20 Pr(m>1/8 | A) − 40 Pr(m>1/8 | B)] / 240.

Perfect regime selection by this
shift would reach 2/3. A reader told
the regime can also change the answer
at d=+1, reaching 17/24. This is
a limitation of this shift and
these cuts.

## What happened

The [plan](PLAN.md) uses the first
16 paired seeds of 653, original
laws. A switch flips the regime
before a fresh observation with
the stated probability. Each pair
of 512-step paths has opposite
regimes at every step and identical
random quantiles. The reader sees
only the designated stream. Before
each update we freeze its past and
evaluate all current labels and
noise values with their true weights
at the same current Y. Only the
sampled input affects later motion.
Denominators are 16,384·120 per
setting. These conditional counts
still depend on sampled histories.

| Switch probability | Pointer h=1/64 | With ±.01 error | Pointer h=1/8 | Arithmetic | Crossed h=1/64 | Linear write h=1/64 |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 63.82% | 62.82% | 63.19% | 63.82% | 46.88% | 57.98% |
| .02 | 60.85% | 59.56% | 60.55% | 60.86% | 50.82% | 58.08% |
| .10 | 57.98% | 56.62% | 58.09% | 57.98% | 54.92% | 58.03% |
| .50 | 56.61% | 55.17% | 57.11% | 56.59% | 56.59% | 58.13% |

* The current pair alone, wave D
  alone, a blocked write and resetting
  m to zero all gave 58.33%. A
  supplied m=.2 in A and −.2 in B
  gave 66.67% at h=1/64.
* Crossed reads use M from the
  other path. The linear control
  replaces cos(πW) with W/3.
  The two regimes have the same
  signed mean. A linear average
  misses the parity cue.
* At h=1/64 with no switches the
  pointer crossed 1/8 on 5,720 of
  8,192 A steps and 162 of 8,192 B
  steps. At 10% these counts were
  2,360 and 1,354. The first no
  longer exceeds twice the second.
  The finite wave can also move
  the effective cut a little.
* The two 63.82% entries hide a
  difference. The wave got 1,254,660
  correct against 1,254,800 for
  arithmetic. The disagreement weight
  was 613, or .031%. Increasing h to
  1/8 raised disagreement to 2.60%.
  At h=1/64 maximum deviations of
  D,W from d were below .000651
  and .001028. At 1/8 they reached
  .04137 and .03962.

The error column perturbs the final
velocity score by up to .01 against
the correct decision. It leaves
the write untouched. The closest
decision observed was about
7.19·10⁻⁸ from a cut. The aggregate
gain surviving .01 does not make
every decision robust.

## Work, timing and checks

Each pair pays for two inputs,
switches and clearing C. Its energy
at release is also the discarded
energy after the ideal write since
C travels freely and the write
kick on C vanishes. The
[launch table](tests.csv) includes
both sides of that account. Pointer
energy is (M′²+(2+λ²)M²)/2. Each
impulse costs its change in kinetic
energy on both coordinates. The
ideal inverse returns the net read
cost to zero. At h=1/64 the largest
observed absolute forward read cost
was about 2.23·10⁻⁷. Without switches
the mean signed write cost was .00719
per pair. Damping consumes energy.
Each run ends with the leftover
pointer energy recorded separately.

The external schedule makes and
undoes a force in zero elapsed time
around the sample. It also times a
write at the pointer's zero crossing.
These are idealizations. The .01
score budget needs velocity precision
3.125·10⁻⁶ at h=1/64. These energy
accounts exclude control, preparation
hardware and the sensor.
[657](../657-feedback/) tests dropping
the immediate inverse.

The [driver](pointer.py) uses
632's Cartesian RK4 at 256 and 512,
propagating the pointer by exact
quarter rotations and explicit kicks.
The [checker](check.py) uses intensity
Taylor propagation at 8 and 16 and
the scalar recurrence. It computes
pointer energies directly. At a
release this is (1+λ²)m². Immediately
before and after writing the energies
are √a m² and m_next²/a^(3/2).

All decisions aggregated in
[controls](controls.csv) agreed.
Refinement and fine replay changes
were below 9.43·10⁻¹⁰ and
6.16·10⁻¹¹ for the pair solver,
and 1.61·10⁻¹⁰ and 1.10·10⁻¹¹
for pointer energy quantities.
The largest 632 balance residual
was below 1.30·10⁻¹³. Continuous
columns use 10⁻¹² units.

    python run.py 654
    python -B experiments/654-pointer/check.py --details

[Topic guide](../../ADAPTATION.md) · [Sources and methods](../../SOURCES.md#study-654)
