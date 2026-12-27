# 194 · Prescribing the intermediate turns

**Any finite sequence of unit steps from winding 0 to winding −1 is possible** in this continuous ring, with an arbitrarily small RMS change to the initial velocity in [156](../156-persist/). The initial field stays at one. Once the last crossing has occurred, winding stays at −1. The integer is undefined at the crossing times themselves.

This construction uses a small real part in the velocity as well as imaginary pulses. Its time gaps shrink toward zero. It does not say that a measured or discretized system can resolve them.

## A three-event example

The imaginary pulses of [192](../192-ripples/) can create three simple zeros. There is one positive event near the center and a negative event on each side. Reflection makes the two outer events simultaneous in that construction.

Here an additional real perturbation lets us assign the three times in any order. In the table −1,0,1 label the left, center and right positions on the scaled coordinate. H gives the real primitive profile near them. The actual profile smoothly cuts off beyond those positions.

| Signs in time order | Positions in time order | Winding between events | H(z) near the labels |
|---|---|---|---|
| + − − | 0, −1, 1 | 0 → 1 → 0 → −1 | 1 + z/2 + 3z²/2 |
| − + − | −1, 0, 1 | 0 → −1 → 0 → −1 | 2 + z |
| − − + | −1, 1, 0 | 0 → −1 → −2 → −1 | 3 + z/2 − 3z²/2 |

Evaluating each polynomial at the positions listed in its row gives 1, 2, 3 in that order. Those are ranks. The physical time shift has an additional positive scale factor.

## Why the weaker change sets the order

Let h be the width scale of the pulses. Near the event, the imaginary part controlling the number of zeros has size of order h. Its induced change in the real part is at most of order h². A directly transported real change of size h^(3/2) fits between them. It controls the leading time shifts and leaves the limiting imaginary curve and its simple roots intact. Since the original real field decreases through zero, a larger positive addition gives a later crossing.

For N upward steps and N+1 downward steps the construction first marks 2N+1 spatial positions with the needed signs. It then assigns the ranks and interpolates H. The [proof](PLAN.md) shows that, for sufficiently small h, there are no extra zeros and no accidental ties. The added real velocity has peak size O(√h). Derivatives of both velocity components can grow rapidly. The placement of the pulses depends on the actual reference crossing time to an accuracy finer than h. There is no single width that this proof certifies for every sequence.

## Checks

Both polynomial constructions recovered all [2,359 prescribed orders](words.csv). These include every sequence through thirteen events and three sequences each with 25 and 65 events. The latter include paths reaching +32 or −33 before settling at −1.

Negating the real profile reversed the order. Scaling it by 1/8 preserved the order. Using squared positions as ranks gave even interpolation polynomials in every [control](controls.csv). With an exactly symmetric pair of real primitives, the reflection of the wave then forces exact ties at opposite positions.

After the full [156](../156-persist/) and [183](../183-slips/) checks, run `python run.py 194` and `python experiments/194-order/check.py --details`. The [driver](order.py) uses Lagrange interpolation and the [checker](check.py) uses finite differences. These computations check the exact algebra of assigning and recovering ranks. The statements about the continuum wave use the limiting argument.
