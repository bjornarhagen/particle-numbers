# 116 · Force a winding change, then work backwards

**Neither test in [115](../115-protect/) promised permanent winding before a forced change.** Two shortcuts gave false promises. Removing the initial radius test failed eight times. Ignoring the cost of interpolating between grid points failed four times.

The test cases use the actual [72 update](../72-slips/ring.cpp). We prescribed two future polygons whose straight interpolation passes through zero and changes winding. The coefficient of the earlier layer in this equation is nonzero. Solving backwards gave initial data that must evolve into those two polygons. We used rational arithmetic and kept every digit after rounding the two prescribed polygons once.

## What broke

| Family | Trajectories | Checkpoints | Energy induction passes | Direct passes | Midpoint passes | Direct without radius | Direct without spatial factor |
|---|---:|---:|---:|---:|---:|---:|---:|
| Small rotating plateau | 18 | 18 | 16 | 0 | 0 | 8 | 0 |
| Near-diameter edge | 8 | 8 | 8 | 0 | 0 | 0 | 4 |
| Smooth dip | 48 | 96 | 96 | 0 | 0 | 0 | 0 |
| Wound controls | 9 | 27 | 27 | 21 | 27 | 21 | 27 |

The first three families all changed winding exactly as prescribed. We counted one checkpoint for a one-step path and three for a three-step path. These are related tests. Every later half-step energy stayed below the tested budget on these finite paths. The forced changes show why the energy induction alone cannot settle the question.

**Five turns can disappear in one step.** At grid spacing 1/16, step 1/40 and amplitude 0.001, the small square traced five turns initially and none one step later. Each negative real corner passed through zero halfway through the step. The direct energy estimate cleared the barrier by about 0.828. But the closest chord was already only 0.000707 from zero. The required starting distance exceeded 0.156. The polygon had already reached the dangerous region before the test began. Both amplitudes in the five- and seven-turn cases on the two finest grids defeated the weakened rule.

**Two long arrows can hide a short chord.** At spacing 4, the endpoints (−1, 0.001) and (1, 0.001) both have length above one. The middle of the edge has length 0.001. Flipping the two heights sends that middle point through zero and changes winding from zero to one. Omitting the spatial factor 1+h²/6 left about 0.390 of apparent energy margin. Including the factor put the bound about 1.070 over the limit. Both heights failed the weakened test at spacings 4 and 8. This example establishes the need to account for the space between vertices. It does not establish that the factor in 115 is optimal.

**A smooth dip came closer.** Of 96 dip checkpoints, 72 cleared both the energy induction and the direct radius test. Their direct energy estimates exceeded the limit by at least 0.07634. The closest used spacing 1/16, step 1/160 and initial height +1/10,000 at the center immediately before the change from zero turns to one. The one-step construction and the last step of its three-step version give the same pair of layers.

## What survived

All nine wound controls passed at their initial checkpoint. Their one, three or five turns remained unchanged. On every space-time cell we found a corner vector making a positive dot product with all four corners. The entire interpolated cell lies in that open half-plane, providing a separate finite check. The midpoint rule added six successful checkpoints over the direct rule, all five-turn controls on the two coarser grids.

**The half-step energy can rise even with damping.** On uniform real fields the [exact change](PLAN.md#positive-controls-and-an-energy-trap) is a concave quadratic in the centered speed. We tried five multiples of its maximizing speed at each of 18 settings. There were 18 increases, 36 ties and 36 decreases. Every case passed both protection tests. The largest relative increase was about 2.69 × 10⁻⁷, at spacing 1/4, step 1/10 and field 19/20. The exact increase was 835152201 / 5117504000000000. Its sign is independent of floating-point precision.

This explains why [115](../115-protect/PLAN.md#why-the-small-energy-defects-cannot-add-up-indefinitely) bounds accumulated changes over time. Assuming each step can only lose energy would fail even on a spatially constant input. The tests here challenge the sufficient conditions. Their perpetual conclusion still depends on the proof.

## Reproduction

Run `python run.py 116` from the project root. Run `python -B experiments/116-backstep/check.py --details` to check [149 spatial checkpoints](transitions.csv) and [90 uniform steps](uniform.csv). Neither script imports the solver or the certificate code from earlier studies.

The checker builds the inputs from integer ratios, solves for increments and verifies the forward wave equation at every vertex. It uses a different energy identity, crosses the imaginary ray to count turns and independently evaluates both sufficient conditions. The spatial table displays rounded margins. All flags come from rational comparisons with directed root bounds. The [plan](PLAN.md) gives the constructions and controls.
