# 124 · Five predicted changes and a failed endpoint

**The new three-mark ring changed its winding at all five predicted ticks, with every sign correct and no extra changes through the cutoff.** Its predicted permanent winding was wrong. The marks at 0, 3 and 8 eventually gave −1 turn. In the earlier sample all 33 tested gap lists with each gap at least three had given zero.

These were separate predictions. The timing came from subtracting measurements on larger rings. The endpoint came from the pattern in the earlier sample. The [plan](PLAN.md) fixed both before launching this triple.

## Inferring a small launch from two larger ones

Write 038 for the marks at 0, 3 and 8 on a 27-slot ring. W₀₃₈ is its signed winding. Keep the initial push at every surviving mark and the background between marks unchanged when deleting the other three. Thus the energy and mean speed of the launch can change.

For each six-mark ring we can measure every subset alone, subtracting the contributions of all smaller subsets. This counts each interaction once. Keep only groups that fit in nine consecutive slots. Translation preserves winding and reflection reverses its sign, so singles and pairs give zero. In each comparison below, all four-mark and larger contributions within this width cancel. The [subset count](PLAN.md#why-five-triples-suffice-for-a-particular-question) gives the following sums.

| Comparison | Nine-slot sum | First missed tick | Ticks missed out of 6,001 | Predicted final | Actual final |
| --- | --- | ---: | ---: | ---: | ---: |
| [119](../119-launch/) A−B | −W₀₂₆ + W₀₁₇ − W₀₂₈ | 1,451 | 134 | −1 | −1 |
| 119 C−D | −W₀₂₆ + W₀₃₇ + W₀₂₈ | 1,605 | 120 | 0 | 0 |
| [121](../121-decks/) A−B | W₀₂₈ − W₀₃₈ | 1,591 | 4,410 | +2 | +1 |
| 121 C−D | W₀₂₈ − W₀₃₈ | None | 0 | +2 | +2 |

The last two sums are identical. The old numerical measurements for these comparisons were equal through tick 1,590. Subtract that common difference from the old 028 winding. If the nine-slot explanation holds that long, the result should be the winding of 038.

| Tick | Time | Predicted change | Observed change | Winding after |
| ---: | ---: | ---: | ---: | ---: |
| 1,384 | 34.600 | −1 | −1 | −1 |
| 1,390 | 34.750 | +1 | +1 | 0 |
| 1,454 | 36.350 | −1 | −1 | −1 |
| 1,506 | 37.650 | +1 | +1 | 0 |
| 1,542 | 38.550 | −1 | −1 | −1 |

The common inference succeeded through 1,590. At 1,591 the two larger comparisons diverged. The second still reproduced the two later changes of 038, +1 at 1,608 and −1 at 1,641. That comparison agreed at **every** tick through 6,000. The first ended a turn off. The smaller launch cannot predict both answers from these restricted interactions.

The distinction between a signed change and an individual zero matters. The 038 ring had **87** interpolated zeros and only **seven** ticks with nonzero net change. Matching the winding does not identify which zeros occurred in matching places.

## Why seven slots seemed enough

The seven-slot contribution to both 119 comparisons is −W₀₂₆. It gave the correct first change at tick 967. It first failed at 1,204 for A−B and 1,157 for C−D. By time 32 the seven-slot prediction was −1 for both, whereas both actual differences were zero. At the end it got A−B right again. Adding the eight-slot term restored zero there, and the ninth slot supplied the final −1 across the seam. The measured nine-slot sum still failed on 134 intervening ticks. The full [contrast table](contrasts.csv) gives all changes in the isolated windings.

## Seven exact discrete launches

All runs used the [119 pulse and grid](../119-launch/PLAN.md), with density 2/9 held fixed in the speed formula. This is the deletion convention of [111](../111-subsets/). The seven reference trajectories each retained at least 322 safe bits. Both [115 tests](../115-protect/) passed at time 150. The guarantees apply to exact continuations on this grid. The table distinguishes earlier measurements from these certificates.

| Triple | Positive zeros | Negative zeros | Last active tick | Earlier numerical winding | Permanent winding |
| --- | ---: | ---: | ---: | ---: | ---: |
| 026 | 43 | 42 | 1,413 | +1 | +1 |
| 017 | 38 | 37 | 1,452 | +1 | +1 |
| 028 | 39 | 38 | 1,428 | +1 | +1 |
| 037 | 44 | 44 | 1,384 | 0 | 0 |
| 038 | 43 | 44 | 1,641 | Unmeasured | −1 |
| 014 | 41 | 41 | 1,682 | Unmeasured | 0 |
| 015 | 40 | 40 | 1,452 | Unmeasured | 0 |

The adjacent pair tests passed the proposed ordering −2 ≤ W₀₁₄ ≤ W₀₁₅ ≤ 0 with equality at zero for both. The [catalog](catalog.csv) groups 61 possible triples up to rotation and reflection. Earlier runs covered 53 classes. The three new asymmetric cases fill that part of the list. The other five missing cases are symmetric, so winding must vanish whenever defined. The catalog combines numerical data, symmetry arguments and seven exact launch calculations. It is not an exact simulation of all 61 classes.

## Verification

Regenerate with `python run.py 124`. The [checker](check.py) recomputes the signed subset counts, comparisons, candidate-cell proofs and terminal tests from the [119-style records](../119-launch/README.md#reproduce-and-audit). Full verification requires independent trajectory replay here and in 119 and 121. All three replays passed, covering seven isolated triples and eight larger launches.

```sh
python -B experiments/124-triples/check.py --details
python -B experiments/124-triples/check.py --replay --details
```
