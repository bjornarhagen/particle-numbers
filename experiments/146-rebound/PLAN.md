# 146 · Why does the turn return at spacing eleven?

[139](../139-contact/) found a narrow band of cancellations. The group at offsets 0,2,6 contributes one turn by itself. For two consecutive starts 13 or 12 slots apart we saw an extra loss. At 11, four extra losses and four extra gains canceled. Does each timing at 11 come from a specific triple crossing the gap?

Use exactly the same [119](../119-launch/PLAN.md) sampled pulse, reference density 2/9, strength 2.2, damping .06, h = 1/16 and d = 1/40. Changing the number or spacing of marks leaves the push at any retained mark unchanged.

## A prediction from the eight extra changes

The 11-slot ring has groups repeated on the line. The first two starts give

    0, 2, 6     11, 13, 17.

Read the middle three marks 6,11,13 from right to left. The offsets are **0,2,7**. The next shortest triple crossing this gap is 2,6,11, with offsets **0,4,9**. The [124 catalog](../124-triples/catalog.csv) recorded zero final winding for each orientation class in earlier numerical tests. We used the timing and locations on the whole 11-slot ring in 139, without consulting earlier timing records for either isolated source.

Predict the **entire signed history** of each isolated triple on 27 slots. For 0,4,9 predict zero net change at every tick. For 0,2,7 predict only the following net changes. Each row should give one single zero, with no others anywhere at that tick.

| Tick | Site on 11-slot ring | Site on isolated 0,2,7 | Sign on 0,2,7 |
| ---: | ---: | ---: | ---: |
| 1,218 | 1,265 | 525 | +1 |
| 1,225 | 1,240 | 550 | +1 |
| 1,231 | 1,273 | 517 | −1 |
| 1,235 | 1,256 | 534 | −1 |
| 1,252 | 1,054 | 736 | −1 |
| 1,254 | 1,284 | 506 | +1 |
| 1,416 | 1,292 | 498 | −1 |
| 1,426 | 1,321 | 469 | +1 |

The bond transformation is j ↦ 14·128−2−j, reversing sign. Why prefer this triple? Every listed 11-ring event is near the middle of the interval between slots 6 and 13. Relative to the isolated 0,2,7 translated and reflected, the nearest differing source is either the end of slot 2 at site 383 or the start of slot 17 at site 2,176. Thus

    m = min(j−383, 2176−(j+1)).

At all eight bonds expect the [139 weighted bound](../139-contact/PLAN.md#why-a-local-transfer-proof-might-work) to give 2·2⁻ᵐ·(1289/711)^(tick/2) < 2⁻⁴¹. Use the squared amplitude ceilings ≤16 for the two launches. This suffices to transfer the classification from 139's existing rounding boxes. Even a proof at all eight cells would leave open the possibility of extra zeros elsewhere. Count shifted hits after adding 128 to the predicted bond as a negative control.

At each tick from zero through 6,000 compare the whole 11-slot winding with

    W₀₂₆ − W₀₂₇,    W₀₂₆ − W₀₂₇ + W₀₄₉,    W₀₂₆ + W₀₂₇.

Predict agreement in both of the first two tests and at least one failure of the third. The baseline W₀₂₆ is from 124. This compares total winding. We do not expect the same list of cancelling pairs in all rings.

## Verification

Use the [119 exact trajectory test](../119-launch/) on both new rings, beginning with the 128-bit control and then 1,536, 2,048 or 2,560 fractional bits. Require all signed cells resolved. At time 150 apply [115](../115-protect/) to test whether further turns are impossible, and [125](../125-limits/) to test convergence to uniform twist. A positive endpoint certificate says nothing about earlier transitions. A single wrong tick, sign, location or extra event on any forecast tick rejects the corresponding prediction. A failed bound is inconclusive. Save the five reference tables plus contacts and changes. Check independently and replay both launches. The earlier inputs require full replays of 124 and 139.
