# 95 · A measurement error hid one difference

**The corrected count is 53 robust differences in 384 comparisons.** [89](../89-homometry/) originally reported 52. All 52 held up. The correction admitted one more difference and 18 more ties. The same 25 comparisons still failed grid agreement. No saved winding changed.

The issue arose when two adjacent arrows were nearly identical. We measured the distance from zero to the straight segment between their tips. A small value would make a winding reading less trustworthy. A floating-point error in this measurement sometimes reported a small distance even when the entire segment was close to unit radius.

## A real example

Trial 17310 had no recorded slip. At time 375.7 the old calculation returned a distance of **0.124035** on bond 211. The endpoints in the replay were

    (0.9977373647201079, 0.06723206854878776)
    (0.9977373647201078, 0.06723206854878777).

Their separation is about 1.12 × 10⁻¹⁶. The first endpoint has length very close to one. Moving by that tiny distance cannot take the field close to zero. Computing with 100 decimal digits gives 0.999999999999987 for the distance to the segment. The actual smallest reading from time 120 through 640 in this replay was 0.999974, on a different bond at time 120.

The [earlier method](../72-slips/ring.cpp) compares the dot product of the endpoints with the smaller squared length. In exact arithmetic this decides whether the closest point is an endpoint. Rounding can take the wrong branch. The other branch divides a determinant formed by subtracting two almost equal products by a very small length. Both steps can lose accuracy.

The [replacement](chord.hpp) first forms the displacement d = b − a. It tests the signs of a·d and b·d, then uses the endpoint or evaluates the field at the closest point on the line. The [plan](PLAN.md) gives the derivation and thresholds. This measurement is passive. It changes neither the force nor the field update.

## Replay of every full launch

We ran both distance measurements on the same evolving field in all 3,840 full launches of 89. The earlier distance minima reproduced exactly. All comparable saved quantities also matched exactly, including the energy and charge summaries, the packed histories of signed changes, the final windings and the rounded angular samples. These checks compare the retained data. The original runs did not save every intermediate field value.

There were 2,639 individual cases where the old distance fell below .7 and the corrected one did not. They occurred in 109 launches. The old minimizing segments in all 109 had independently verified distance within 1.2 × 10⁻¹³ of one. Every corrected minimum in those runs exceeded .99988. Across all 3,840 runs the smallest corrected late distance was .920357. There were no new low warnings and no unexplained changes in eligibility.

| Test | Historical result of 89 | With corrected distance |
| --- | ---: | ---: |
| Stable difference | 52 | 53 |
| Stable tie | 288 | 306 |
| Failed comparison | 44 | 25 |
| Correct two-pulse forecasts on both masks and all three grids | 261/384 | 279/384 |
| Correct three-pulse forecasts under the same rule | 288/384 | 306/384 |
| Correct signed difference from the three-pulse forecast | 21/52 | 21/53 |

The extra difference was **group 30**, trials 17196–17205. It used eight slots of width 8, the seventh-degree pulse, strength 2.2 and damping .16. A ended at +1 and B at zero. The reflected inputs gave −1 and zero. B had low warnings in all five runs, including a reading of .242536 at the middle spacing. Its corrected late minima all exceeded .99991. Both forecasts gave (+1, +1). The [13-slot example in group 274](../89-homometry/#one-extra-turn-on-13-slots) retained (−1, 0).

The revised robust differences split into 12 on eight slots, 21 on twelve and 20 on thirteen. The original conclusion about the three-pulse prediction survives. It gets 79.69% of both-mask forecasts right, gains 7.03 percentage points over two pulses and recovers 39.62% of the signed differences. The [predeclared targets](../89-homometry/PLAN.md#tests-that-could-fail) were 80%, 10 points and 75%. We used the original subset outcomes for these scores.

## How the correction can still fail

We challenged both compiled calculations on 6,192 synthetic directed segments, including reversed endpoints. The [independent check](check.py) converts the original binary floating-point inputs to decimal values before computing the distance. The largest absolute error divided by the larger endpoint radius was .7575 for the old rule and below 2.37 × 10⁻¹⁶ for the replacement. Both gave exactly zero on the all-zero pair. Six old readings exceeded the planned relative-to-scale tolerance of 10⁻¹⁴. All corrected readings passed.

Outside that tolerance around the two decision thresholds, the old method made two wrong decisions at .7 and the new one made none. Inside the tolerance, the limitations matter.

| Threshold | Directed segments in uncertainty band | Old disagreements | Corrected disagreements |
| --- | ---: | ---: | ---: |
| 10⁻⁸ | 588 | 20 | 57 |
| .7 | 18 | 0 | 0 |

All disagreements at 10⁻⁸ came from nearly opposite endpoints with radii above 33 million. Even a tiny error relative to these lengths can overwhelm the distance to the origin. We make no reliability claim for decisions inside this band.

## Earlier checks and future runs

For each earlier saved event patch we recomputed the distances on four edges and both diagonals. The new formula changes **none** of the recorded ambiguity decisions. The table shows the smallest such distance and the smallest previously recorded late spatial distance. They test different things.

| Study | Patches | Closest event segment | Smallest saved late distance |
| --- | ---: | ---: | ---: |
| [72](../72-slips/) | 673 | 3.70 × 10⁻⁷ | .93155 |
| [81](../81-excursions/) | 258 | 3.61 × 10⁻⁶ | .96892 |
| [83](../83-thresholds/) | 4,260 | 7.18 × 10⁻⁷ | .91169 |
| [86](../86-cones/) | 1,842 | 2.78 × 10⁻⁸ | .94213 |
| [92](../92-saddle/) | 3,153 | 1.72 × 10⁻⁷ | No late test |

No saved late minimum in those studies fell below .7. This review cannot recover an omitted patch or verify every earlier late bond without replaying those studies. [92](../92-saddle/PLAN.md) already uses the corrected projection for event patches and has no .7 late test. We checked its completed trajectories separately. All 3,153 patches gave the same ambiguity decision under both methods.

The historical [89 code](../89-homometry/homometry.py), data and verdict remain reproducible. The [shared helper](chords.py) builds a corrected copy of the 72 source in memory. It substitutes the segment measurement and can add a second entry point to record both methods side by side. Later experiments select this helper explicitly.

Run `python run.py 95` to reproduce [the synthetic tests](edges.csv) and [the replays](replays.csv). In the replay table, `old_` and `new_` identify each minimizing segment, `j` is its left node and the tick multiplied by `dt` gives time. The two low-only columns count threshold disagreements across individual bonds and times. Run `python -B experiments/95-chords/check.py --details` to verify the tables, inspect the 109 warnings and reproduce both sets of scores.
