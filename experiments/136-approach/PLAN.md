# 136 · How close can two +1 groups come?

[128](../128-seven/) proved a seven-slot rule for three widely spaced groups. Each group marked at offsets **0,2,6** added one permanent turn, and its reflection subtracted one. The groups could affect each other after the winding was already protected. Test what happens when we deliberately bring two forward groups together. Does losing that protection mean the seven-slot count will give a wrong answer? Can the adjacent groups create an extra effective triple?

## The intervention

Keep exactly the [119](../119-launch/PLAN.md) pulse, h = 1/16, d = 1/40, damping .06, speed scale 2.2, slot width 8 and reference density 2/9 including in the normalization. In one test at each spacing g = 15,14,13,12 on a **30-slot** ring, mark

    0,2,6, g,g+2,g+6.

The other start spacing is 30−g. The two group contributions separately suggest W = +2. The total length, number of marks, initial velocity histogram and orientation of the groups stay fixed. For g ≥ 13 the nearest marks from different groups are at least seven slots apart. No seven-bit window can see both. Every cyclic seven-word count is then independent of g. For g = 12 a new pair at distance six becomes visible. It has no intervening mark, so the signed count c026 of [128](../128-seven/) still gives +2. Verify these claims directly. The pair at lag seven for g = 13 distinguishes it from g = 14 once longer lags are allowed.

At all four spacings the exact interaction reaches allowed by the wave stencil overlap before protection is tested. The launch at time zero is uniform and the different marked sources occur in the older layer. Distinct sources at the nearest group edges lie (g−7)·128+1 sites apart. A bond at tick i can use two older-layer sites at most 2i−1 apart. The first tick at which one bond could contain information from **both** groups is therefore (g−7)·64+1. This is a statement of possible influence. It gives no lower bound on the size of an interaction.

## A prediction with no fitted coefficients

The nearest triple across the short spacing uses marks 6,g,g+2. Reversing it and translating gives offsets 0,2,g−4. The triple 0,2,6 by itself has known exact signed history from [124](../124-triples/). For the extra term the 0,2,8 result is also exact. In [111](../111-subsets/) the earlier numerical runs at setting 0 on the time mesh gave the following clues on 27-slot rings.

* 0,2,9 gave a single change of +1 at tick 1,593. Here we test it separately by an exact 27-slot launch. Predict this sole change, last active tick 1,593 and permanent W = +1.
* 0,2,10 and 0,2,11 each gave zero signed history despite individual zeros. Use zero as the forecast for their contribution.

Let U be the 0,2,6 winding as a function of time. The forecast concerns the winding on every **integer tick** through 6,000 and the permanent winding thereafter. It is a test of whether one new reflected triple accounts for the first failures. Other cross-group triples and larger subsets are deliberately omitted. Subtract the isolated history for the reflected triple. Use both the forecast and the verified trace for 0,2,9, keeping separate scores if they differ.

| Start spacing g | Nearest distance | Predicted departures from 2U, given as changes at ticks | Permanent W |
| ---: | ---: | --- | ---: |
| 15 | 9 | none | +2 |
| 14 | 8 | none | +2 |
| 13 | 7 | −1 at 1,593 | +1 |
| 12 | 6 | −1 at 1,373, +1 at 1,387, −1 at 1,428 | +1 |

Count disagreements with both 2U and the corrected forecast at all ticks. Compare the first and last departures. If g = 13 and 14 give different protected answers then even arbitrary processing of seven-word counts cannot predict both. No assumption about additivity is required. Repeating either spatial input m times repeats its entire discrete trajectory by uniqueness, multiplying all word counts and the winding by m. This extends any such counterexample to lengths 30m. It would still leave the separated theorem of 128 intact.

## How much of the histogram is needed?

Include the four reflected rings by exact symmetry. A reflection reverses every word, preserves the underlying launch after spatial reflection and negates winding. For these eight inputs predict different minimal widths depending on how the word counts are used.

* **Any function of the histogram.** Seven cannot separate g = 13 from g = 14. Width eight gives the count of pairs at lag seven, P₇, as well as P₆. On this class P₆−2 and P₇ indicate g = 12 and g = 13 respectively. The sign is c026/2. Thus the predicted permanent winding can be read as (c026/2)(2−(P₆−2)−P₇).
* **Sum of fixed local scores.** Through width nine the histogram difference for g = 13 versus g = 14 is unchanged on reversing every word. Indeed no word this short contains a triple across groups on either ring. Each internal triple and its reflection have the same counts at both spacings, while pair counts by themselves are reflection-invariant. Equivalently, one can verify the histogram difference directly. Hence a sum of any common local scores has the same contrast on the reflected pair, whereas the desired contrast changes sign. At width ten test W = c026+c028+c029. Write c02b for the number of translated triples 0,2,b minus the number with offsets 0,b−2,b. At g = 12 the extra term is c028 = −1. At g = 13 it is c029 = −1. All other extra terms are zero.

Thus if the endpoint forecasts hold, predict sharp widths **eight** and **ten**, respectively, on this fixed class. Directly verify the indistinguishable contrasts as well as the formulas. An additive rule here excludes subsequent nonlinear processing such as rounding. The small class has fixed length and includes only the listed placements and their symmetries.

## Test the places as well as the signs

At every tick of nonzero **net** change in the isolated 0,2,6 record take all zeros at that tick. Predict that they recur on each 30-slot launch in both translated positions, with identical sign. Repeat for 0,2,8 at g = 12 and 0,2,9 at g = 13 using reflection, including the sign reversal. Score the actual 0,2,9 trace even if the timing prediction fails. Use the [127](../127-sites/) bilinear intervals. Require the same tick and bond and for each single zero require both normalized coordinates to move by less than 2⁻²⁰ of a step and bond. Shift every predicted location by one extra slot as a negative control. Count extra cells on the tested ticks. Separately count all signed zeros through tick 6,000 and all departures of the winding, including any missed changes outside the tested ticks. The location forecast does not prescribe every cancelling pair at other ticks.

For a source bond with left site j choose x congruent to j modulo 27·128 in [−8·128,19·128). For a forward copy use x or x+128g. For the reflected extra use (g+3)·128−2−x. Reflection maps slot k into slot g+2−k and spatial fraction z to 1−z. Wrap targets modulo 30·128. Compare the two periodic source sets on the line aligned by this map. Calculate the nearest distance m from either target endpoint to a **differing marked site** at launch. If m ≥ i, the four patch corners at tick i agree exactly after alignment. Both launch layers enter, but layer zero agrees everywhere, and the older layer reaches only i−1 sites. Report how many matches follow from this guarantee. Outside the guarantee a measured small displacement alone cannot prove exact equality.

### Can a small tail alone protect a prediction?

Use [123's weighted energy proof](../123-reach/PLAN.md) on the **aligned infinite periodic extensions**, truncating the differing launch data beyond the stencil for a fixed time. That proof allows two different periods because it uses the linear difference equation with the coefficient matrix from the two actual solutions. On each side of a target bond, every differing source is at least m sites away. Use the same amplitude ceiling for both grids, requiring squared modulus ≤ 16 through tick i−1. Test the certified global caps from both launches, so the criterion can also abstain.

Use spatial weight 3. In 123's notation, χ = 5/3, η = 64/3, λ = 1027/3, p = 18663671/57600, J = 48. For w = η²·4λ/(4λ−J), take b = 362. Check p > 0, 1−d²λ/2−d²χ/h² ≥ 0 and the three coefficient tests of 123,

    b p ≥ λ²,    b χ(1−d²λ/2) ≥ w,    w h² ≥ b d²χ².

Thus ρ = d√b < 12/25 and energy grows by a factor at most 37/13 per tick. The pulse gain G = 2.2/√V is below 8.1 for the sampled reference variance V. Even replacing every pulse value by one gives U² ≤ (1+.06d/2)² G²(9/8)/p < 1/4 for the one-sided bound of 123, using Σ 3⁻²ʲ = 9/8. Consequently all four corners of a transferred patch differ from their aligned source values by less than

    3⁻ᵐ (37/13)^(i/2).

Test whether this is at most 2⁻⁸⁰ by integer squares. If so, the rounded-down source corners in units of 2⁻⁴⁰ already enclose the exact target corners to within **two units** per component. Indeed the source rounding costs less than one unit, and each of its trajectory and transfer errors costs at most 2⁻⁴⁰ units. Hence even outside the identical-corner stencil, the signed classification and location bounds on the source cell transfer to the target, reversing orientation where needed. For these predictions the target launch supplies its amplitude cap. The claim does not require target event data. It cannot exclude additional zeros in untested cells.

## Verification

Use the [119 integer reference and error proof](../119-launch/PLAN.md) with physical length 240 for the 30-slot launches and 216 for 0,2,9. Keep the same normalized marks even when the actual density changes. The reference uses a deliberately low 128-bit precision control, then starts at 1,536, 2,048 or 2,560 fractional bits at the first successful budget. Retain failed controls. Require every signed cell resolved to score the history. At time 150 apply [115](../115-protect/) to protect the winding, separately testing convergence to uniform twist via [125](../125-limits/). No claim of permanence from an unprotected box.

Save the five tables of 119 plus the net changes and contact comparisons. The independent checker must reconstruct the placements, seven-word counts, timings, signs and interval bounds. As in 119, verifying the launches requires full independent integer replay. The earlier source traces require their own upstream checks. This challenge covers the exact recurrence at one grid and four spacings. It cannot establish the first failure over every possible length, spacing, orientation or pulse.
