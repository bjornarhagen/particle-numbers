# 637 · Would the checks catch a broken equation?

**We reproduced all 3,671 audited
decisions and flags. A deliberately
wrong simulator also got every new
direction and change answer right,
and conserved energy.** What caught
the defect was the small change in
the departing source, a quantity the
decision rule never sees.

## The contract

A scalar C starts at one with zero
velocity. The program repeatedly
performs this operation.

    prepare a fresh source with a specified intensity and speed
    evolve C and the source together for a prescribed duration
    remove the source
    evolve C alone until the next scheduled encounter

The only state that continues from
one encounter to the next is the
pair C,C′. Keeping the old motion
can affect the output. This is one
testable meaning of memory. There
is no update to the force law or the
decision rule. There is no test here
of learning an unfamiliar mapping.

We tried to disprove the comparisons
before extending them. We froze the
[plan](PLAN.md) before the runs.

## What was checked

The tasks use [632](../632-contrast/)'s
spatially uniform equations with
real C and complex source v. Write
I=|v|² and g=1 for a contact, g=0
otherwise. The potential is

    V=(1−C²)²/4 + 4(I−1/16)² + g C² I.

Take negative derivatives in C and
the two real components of v,
with unit masses. This gives

    C″=(1−C²−2gI)C,
    v″=(1−16I−2gC²)v.

Add (C′²+|v′|²)/2 to V for the
total energy. Switching on or off
changes energy by ±C²I at that
instant. Removing a source also
removes its free energy. Resetting
C to the initial blank removes
its own free energy.

For intensity Z the standard source
launch has |v|=√Z, v′=i√(1+16Z)v.
The supplied direction label s is
encoded by choosing intensities
X=Y−.01s and Y. Spacing, duration h,
source speed, reset policy, and any
reference intensity are given to
the launch program. A reader receives
only its allowed final measurement
and fixed decoder parameters including
h. The sign is available to the
test harness to grade the prediction.

| Source | Rows | Outputs rechecked |
|---|---:|---|
| 632 main and controls | 783 | Direction from velocity, change from free energy |
| [635](../635-delay/) tests | 40 | Target hit and physical input validity from the saved shot |
| [636](../636-reference/) main and controls | 2,025 | Three-way decision from the final free energy |

All 2,848 records were re-integrated
from the inputs. This includes every
miss of the original readers. In 635
the task is validation of each claimed
witness. We supplied the rounded Y,d
and used the target to grade the
result. This is not a prediction test.
The [plan](PLAN.md) lists the continuous
columns checked. This audit excludes
the Newton Jacobian, the sensitivity
table and the 632 mixed difference.
Independent implementations can still
share an error in the stated model.

## Two further numerical methods

Neither script imports a previous
integrator or decoder, or the other
script. Neither calibrates any
parameter from previous scores.

* [Driver](audit.py). With
  r=|v|/√Z, the scalar torque is
  zero, so Im(conj(v)v′)=Zω is
  constant. The radial equation is

      r″=r(1−16Zr²−2gC²)+ω²/r³.

  Use r=1, r′=0 at launch. Here
  ω²=1+16Z or zero for rest launches.
  The squared speed is
  Z(r′²+ω²/r²). At Z=0 the source
  stays zero and has free potential
  1/64. Integrate by modified midpoint
  on 2,4,6,8 substeps, extrapolating
  in the squared substep to zero.
  Maximum step sizes are 1/16 and
  1/32.
* [Checker](check.py). Retain the
  complex source with a different
  initial phase and opposite spin.
  Both changes preserve intensities
  by rotation and reflection symmetry.
  Alternate free position drift and
  momentum kicks from the potential,
  composing seven symmetric second-order
  stages for a sixth-order step.
  Use maximum step sizes 1/48 and
  1/96. Check angular momentum,
  reverse row traversal, and compare
  unscaled velocity and energy to
  equivalent thresholds directly.

Maximum absolute discrepancies
across the [regression](tests.csv)
were bounded as follows.

| Method | Saved measurements | Refinement | Segment energy balance |
|---|---:|---:|---:|
| Radial | 1.51·10⁻¹⁰ | 7·10⁻¹² | 1.24·10⁻¹³ |
| Cartesian | 2.31·10⁻¹⁰ | 5.00·10⁻⁹ | 3.15·10⁻¹² |

The last column checks segment
endpoints, including interaction
energy while coupled. It does not
bound errors at every instant.
The two methods must meet separate
tolerances. The replay checks the
driver's numerical diagnostics
against the specified ceilings,
without reproducing its exact
roundoff. Both detected a flipped
decision and a separate 0.0001
change to the saved normalized
velocity, injected only in memory.

## Fresh tests that could have failed

For each fresh intensity .045,.065,
.085,.105,.115, hold the new launch
fixed and vary the earlier intensity
to give each of three answers.
Use five h from 1/256 to 1/16,
with the two start times π/√2 apart.
The [controls](controls.csv) use
the same fixed thresholds as 632.

| Intervention | Direction correct of 75 | Change correct of 75 |
|---|---:|---:|
| Intact | 75 | 75 |
| Wrong clock, extra free time h | 75 | 73 |
| Sign reversed in direction reader | 25 | 75 |
| First link blocked | 25 | 50 |
| C reset between contacts | 25 | 50 |
| Rotate earlier inputs at each Y | 0 | 25 |
| Suppress source backreaction | 75 | 75 |

These are deterministic paired
comparisons. Fresh intensity, output
time and duration each occur equally
often with all three answers. With
the first link blocked or the state
reset, all three outputs at each Y,h
are identical. The resulting 1/3
and 2/3 rates are consequences of
balance. They require no sampling
argument. The deliberate rotation
is a derangement of the labels, so
a faithful comparator should fail
every direction test in that row.
Term `distinct` totals the number of
distinct (direction, change) pairs
within each of the five Y groups.

**The wrong clock was harder to
catch than predicted.** Its maximum
velocity score error at h=1/16 was
.000736 against .000104 intact. Both
errors fell by about four on every
halving. A small displacement of the
first pulse away from exact reversal
changes the velocity projection only
at second order. In the impulse
limit its projection depends on
cos(π+√2h). A convergence-order check
alone would miss this timing bug.

## A wrong equation that passes energy checks

In mode 6 replace the C² in the
source acceleration by one during
both contacts. C still responds to
the source, so this breaks reciprocity.
Nevertheless each rotating source
is now an exact circular orbit

    v(t)=v(0) exp(i√(1+16Z)t).

Its intensity and free energy stay
constant. Meanwhile C moves in the
fixed potential (1−C²)²/4+ZC².
Even the original total energy is
therefore **exactly conserved** during
these contacts. Our recorded prediction
of energy drift was wrong. This
counterexample depends on the rotating
launch. A source started at rest
need not have this cancellation.

The original equations give

    I″(0)=4Z(1−C(0)²)

for a fresh rotating pulse at its
start. The old motion can make this
nonzero immediately. In the broken
model it is zero. At h=1/16, the
maximum fresh intensity change was
about 8.65·10⁻⁷ in the intact model
and zero in the broken radial run.
The normalized direction scores
differed by up to 2.88·10⁻⁷, too
little to change a single label.
The driver prints these diagnostics
at every h. They explain why checking
the 632 `kick` field separately matters.
Another test is to start C away from
one and measure the initial source
acceleration.

We have evidence of a physical
record in the specified equations.
Success at this task does not
require the returning effect on the
source. The [linear baseline](../638-oscillator/)
asks how much more can be removed.

    python run.py 637
    python -B experiments/637-audit/check.py --details
