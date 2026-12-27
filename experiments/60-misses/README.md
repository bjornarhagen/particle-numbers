# 60 · The intended misses failed again

**None of the six faster launches gave a clean pass on either grid.** This failed our [prediction](PLAN.md). The two opposite turns started with sideways offsets of 6, 12 or 18. In every calculation the observation square cleared of zeros during part of the record.

We used the independent detector of [59](../59-recheck/). A pass needed a resolved opposite pair at every sample through time 14, with the separation always above 2, first shrinking and then growing by at least 0.5. The two grids also had to agree on the minimum separation and its first time to within 0.25. No launch met even the first requirement.

| Speed | Offset | Smallest measured separation, main / fine | Time 14 on both grids |
| ---: | ---: | --- | --- |
| 0.90 | 6 | 0.44 / 0.30 | Pair about 9.67 apart |
| 0.90 | 12 | 0.31 / 0.34 | Clear after a brief return |
| 0.90 | 18 | 0.27 / 0.45 | Clear |
| 0.97 | 6 | 0.48 / 0.17 | Pair about 12.2 apart |
| 0.97 | 12 | 1.15 / 0.88 | Pair closing again |
| 0.97 | 18 | 1.71 / 1.54 | Clear |

The minima include all resolved two-core readings, even after a zero-free interval. They are sensitive to time sampling. Before the first loss of the pair, the positive turn crossed to positive x and the negative turn to negative x for offset 18 at both speeds, and for offset 12 at 0.90. At 0.97 and offset 18 the main grid showed the sides switched at 6.5 with a gap of 9.03. At 7 the gap was 1.71. The square was clear at 7.125. Simply watching the turns trade sides would have led to a false pass.

## A threshold changed the event label

At speed 0.97 and offset 12, the main grid put the more distant core at radius 1.027 at time 6.1875. On the finer grid it was at 0.887. Only the second reading met the close-approach rule from 59. Both grids showed a clear square from 6.25 through 9.40625 in their time interpolation, then four signed zeros briefly and two again. On the main grid the first recorded approach inside radius 1 came much later at 13.75. Its summary has a blank `empty` entry because that column requires an interval **after** a measured close approach. The early clearing remains in the frame data.

No sample had an ambiguous root count or an unresolved outer turn. Some samples with no zeros fell short of the 0.03 magnitude test. Those are marked `weak` and excluded from clear intervals. The differing contact labels and brief extra zeros limit what can be inferred about the transitions. We have no verified noninteracting pass in these dynamics and cannot exclude one for other preparations.

Run `python run.py 60` to regenerate [tests](tests.csv), [frames](frames.csv) and [bilinear witnesses](zeros.csv). The [driver](passes.py) uses the same solver as 59 with h=1/8 or 1/16 and dt=h/2. Column `miss59` uses the earlier looser test. The [checker](check.py) applies the stricter rule and the two-grid comparison. Run `python verify.py` at the root.

As a separate check we prescribed two straight paths +c and −c with c = −6 + 0.9t + 3i. The complex field (z−c) times the conjugate of (z+c) has exactly those zeros. The checker tests the two known cells and obtains a pass with minimum gap within 0.01 of 6 on both grids. Removing a sample fails it. This checks local witnesses and the decision rule. It does not exercise the full search or simulate a new interaction.
