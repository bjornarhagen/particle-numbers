# 288 · A faint trace of interference can be enough

**Losing some coherence can fool the two settings of [285](../285-cascade/). A larger set of measurements can still recover the answer.** Keep the ideal spinless 3d → 2p → 1s model. The three paths through 2p are labelled +, − and 0 around the laboratory z axis. Suppose a fraction ε of the emissions preserve interference. In the others an unseen record distinguishes all three paths. Average the probabilities over those two possibilities.

Here is what happens on the tilted circle x=z when the wave has no zeros there.

| Measurements | Guarantee from exact probabilities |
|---|---|
| Two settings of 285, conditional on both directions | Every ε<1 admits a pair with different winding magnitudes and identical readings, even given ε. |
| Those same settings in absolute angular units | At ε=1/2 a second pair still agrees. |
| Joint angular data in the [81 settings](PLAN.md#how-much-of-d-can-we-observe) | Every ε>0 permits recovery of the input wave up to overall phase and normalization, even with ε unknown. |
| Every joint angular reading at ε=0 | Two turns can still look like zero. |

The 81 settings use the three coordinate directions on each arm. For each pair of directions use three polarization bases on each arm. Conditional probabilities suffice if dark directions are recognized. Each pair of Cartesian entries of the joint wave fits in a common pair of transverse planes. Their power ratio there fixes the relative scales of the observations.

## When a familiar rule gives the wrong answer

Take the two waves from [285](../285-cascade/),

    f_q=(x+i y)²+q z(x−i y),     q=±√2.

Only the positive choice winds on x=z. Applying the coherent test without correction gives a false +2 for the negative choice whenever ε<√2−1. At equality the decision margin is zero. That threshold belongs to this particular test and input. The examples giving **identical measurements** are a separate obstacle for every decision rule using the two conditional settings.

The exact distinction gets small. Take the first photon along z and the partner along (1,0,1)/√2. Given those directions, the first photon's probability of passing an x polarizer is 1/2−ε q/7. For this known pair, errors strictly smaller than ε√2/7 suffice. At equality the midpoint fits both. No single conditional outcome in any direction pair differs by more than 24ε. Small positive visibility is enough for exact data without guaranteeing a practical shot count.

## What if only some paths interfere?

Each pair of paths can have a different complex interference factor. In the full measurements, when their phases are known, **any surviving +,− interference** guarantees recovery of every pure input. With only the +,0 and −,0 terms present, we can still count signed turns on every regular great circle. The remaining ambiguity involves only the two outside terms, whose magnitudes already fix the turn. At a pole or a circle through z there are additional ways to recover the count even after complete dephasing. The [proof](PLAN.md#a-sharp-criterion-using-that-information) uses the symmetry and zero trace of the d tensor.

A hidden precession angle can also shift phases. If its first Fourier average is nonzero, tensor symmetry again suffices for winding, without a calibration of the precession law. If that average vanishes, two different delay laws can imitate each other while hiding two turns.

Adding a fixed delay to every emission cannot undo a lost interference term. Recording the delay can help. For a uniform hidden angle on a whole cycle, keeping a specified half-cycle is enough for winding. Keeping a specified quarter-cycle suffices for the full state. This idealization was motivated by a [calcium experiment on time-dependent correlations](https://pro.college-de-france.fr/jean.dalibard/publi3/Optcom_84.pdf#page=2). That experiment used a different upper angular momentum. No winding measurement in an actual atom is inferred here.

## Reproduce the checks

Run `python run.py 288` and `python -B experiments/288-coherence/check.py --details`. The driver uses three path amplitudes and relative phase constraints. The checker averages rotations and enumerates hidden column signs. Both methods use exact arithmetic.

Both calculations agreed on all 49 controls. The [48 rows](cases.csv) group 24,992 tests across eight patterns, using 3,124 inputs per pattern. In `mask`, bit values 1,2,4 indicate visible pairs (+,−), (+,0), (−,0). In `support` they indicate active paths +,−,0. The `ambiguous` count concerns the full wave. The `diagonal` subset has the two outside terms alone, so its regular winding is fixed. In the [controls](controls.csv), each `dark` entry counts unlit direction pairs, and each `margin` entry is the sign of the negative-q state's measured X contrast. The ideal distinction was tested down to ε=2⁻⁸⁰.
