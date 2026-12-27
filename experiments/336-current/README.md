# 336 · Can two uneven waves still be put in order?

**Yes, if we know a limit on how tightly they can pack
their turns.** Compare the two waves a short distance
apart. Double the allowed mean squared rate of their
relative turn and the weight needed by a linear camera
roughly doubles. For the binary detector below the shot
count grows quadratically with the rate budget.

The [eighth-lap example in 332](../332-order/) put two
turns ahead of three. Here a single reading across 1/232
of a lap gives the right order, even if we do not know
where the faster wave made its extra turns.

## How to read the waves

Use two arrows of unit length at each position. Take
the angle of the first relative to the second. Its net
turn count k equals the first count minus the second.
Allow the angle to speed up, slow down or turn back.
Measure position and angle in radians. Let E≥2 bound
the average **squared rate of change of this angle**
around the circle. This is separate from the launch
energy in [330](../330-energy/).

1. Choose a separation h=π/(4E), or 1/(8E) of a lap.
2. At each position measure the sine of the change in
   relative angle after moving forward by h.
3. Average around the circle and divide by h.

The result is within 1/4 of k. Round to the nearest
integer for the difference, or compare with ±1/2 for
the order including a tie. Both starting angles and
a common shift around the circle cancel. In the example
the relative rate is 15 over one eighth and −1 elsewhere.
That gives k=1 and E=29.

Why does this work? The average angular rate, also called
the mean current for a unit wave, is exactly k. At each
Fourier frequency l the reading replaces l by sin(lh)/h.
The error there is at most hl²/π. Averaging with weights
given by the power at each frequency gives error at most
hE/π. The [proof](PLAN.md) also gives the regularity
assumptions. Varying arrow lengths can change what the
current measures, as in [204](../204-current/).

## What does the camera pay?

Charge the total absolute weight in one linear combination
of spatial averages. Each can use the sine or cosine of
the angle change, or any phase between them. Require a
gap of at least one between the scores of neighboring
classes, so double the reading above. This costs 8E/π.

Using several separations reduces that cost to about
2.17E at large E. The weights in the plan are optimal
for the stated frequency-by-frequency test. For all
linear cameras in this model we only know the minimum
lies between E and that improved cost.

| E | Necessary weight | Several separations | One separation |
| ---: | ---: | ---: | ---: |
| 2 | 2 | 4.316 | 5.093 |
| 16 | 16 | 34.733 | 40.744 |
| 29 | 29 | 62.958 | 73.848 |
| 128 | 128 | 277.890 | 325.949 |

## If each shot gives only a sign

Each shot starts at a **fresh, uniformly random position
hidden from the observer**. The output is +1 or −1 with
mean equal to the selected spatial average. The observer
can choose separation and detector phase after every shot.
For example, at the sine setting a change of a quarter
turn gives +1 for certain and no change gives a fair coin.

For at least 90% success on every pair, these bounds apply
to a fixed cap on the number of shots.

| E | At least this many | This many suffice |
| ---: | ---: | ---: |
| 2 | 4 | 448 |
| 16 | 262 | 28,954 |
| 29 | 859 | 95,129 |
| 128 | 16,739 | 1,853,348 |

The gap is large. To get the sufficient count, draw
separations independently with probabilities proportional
to their weights. Read the sine setting and multiply
the average sign by the sum of the original weights
without doubling. Compare that result with ±1/2.

For the lower bound put one extra turn in either
direction into nearly the same arc. The real parts of
the two averaged correlations then agree and the
imaginary parts differ by at most 2/E. Tuning a detector
so that one output is rare can reduce noise. For this
pair it also reduces the useful signal. The plan bounds
how far apart the two probability laws can get at
**any** phase. No feedback rule can improve the order
E² log(1/δ) for error probability δ≤1/4, even for
expected shot counts. The result leaves open what
happens if we can aim at chosen positions.

## Checks

Run `python run.py 336` and
`python -B experiments/336-current/check.py --details`.
Both computations agreed on [nine rate budgets](margins.csv)
and [270 detector settings](shots.csv). All predictions
passed. The columns ending in `6` use millionths.

For example at E=16 and u=1 the two probabilities of
+1 at the sine setting are 17/32 and 15/32. The squared
Hellinger distance, a measure of separation, multiplied
by E² was 0.500489. Near the dark setting v=1/64 it
fell to 0.004003. At v=3/2 it fell only to 0.490456
and a different measure, the squared-difference sum
in the plan, rose. Here u and v are the scaled tangent
of half the separation and the tangent of half the
detector phase respectively. The tables test the
formulas. The limits for arbitrary inputs and adaptive
settings depend on the proof.
