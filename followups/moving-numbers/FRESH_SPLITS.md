# Does the stock intervention transfer to new inputs?

Experimental, prespecified finite comparison · [Original example](CHANGE_STOCK.md) · [Statistical bound](EXPOSURE_RESOLUTION.md) · [Verifier](fresh_splits.py) · [Control](split_forward.py)

**On every one of the 82 new comparisons with at least two heavy particles, leaving the sample alone gave a cheaper sufficient bound. On the remaining 42, raw samples conveyed no information about the light split.** One of our predictions failed.

## Locked test

Before running these cases we fixed the original weights at 11 and 12, outside the earlier catalogue through ten. Include all packets X=(i,a,b,c) with b≥c≥0, i≥0 and a≥1 at those weights. Compare each against (i+1,a−1,b,c). This yields 56 and 68 binary questions with known alternatives. They share specimens, so this is an enumeration, not 124 statistically independent draws from a population.

Keep the existing light rate one, matching heavy rate two and mixed heavy rate one. Observe the ordinary weight at an independent exponential time of rate two, discarding the time. Use the entire resulting histogram. Try no additions, one B+C, two B+C or alternating raw and single-stock trials in equal numbers, keeping the trial labels.

## What would have changed our minds?

Write H=b+c and z=(b−c)². The [mean derivative test](MEAN_WEIGHT.md) loses one order of contrast at H=z. We predicted that adding B+C would help in that case and hurt at H+2=z. The measured quantity here is the finite exposure distribution, so these were predictions, not consequences of the theorem.

| Original group | Pairs | Raw cheaper by supplied weight | Raw cheaper by particle count |
| --- | ---: | ---: | ---: |
| H below 2 | 42 | 0 | 0 |
| H=z, H at least 2 | 7 | 7 | 7 |
| H+2=z, H at least 2 | 15 | 15 | 15 |
| Remaining | 60 | 60 | 60 |

The seven contrary cases matter. Removing a cancellation at time zero did not make the whole observation more informative. Even **before** charging for extra material, the raw affinity deficit 1−A exceeded four times the single-stock deficit in all 82 covered cases. The audit calculates the weakest comparison with directed rational rounding. At fewer than two heavy particles the [absence of any heavy meeting](SECOND_DROP.md) makes all the light splits identical in law.

## Price of a fixed procedure

For a single sample or a labelled block let A be the affinity of the two laws. Independent affinities multiply. Use ceil(4.61/(1−A)) blocks as a conservative sufficient number for likelihood decision error at most 1% under either alternative, as in the [previous test](CHANGE_STOCK.md). Multiply by total initial weight or particle count per block. These are bounds, not measured runtimes or exact minima. We assume the stated rates, known alternatives, fresh preparations and independent clocks. Calibration, physical resetting and analysis costs are outside the material count. The controls include exact forward calculations and an independent enumeration.

| Preparation | Covered | Worst finite total supplied weight | Worst finite total particles |
| --- | ---: | ---: | ---: |
| Raw | 82 | 6,126,635,544 | 4,084,423,696 |
| One pair | 124 | 86,962,257,904 | 65,221,693,428 |
| Two pairs | 124 | 624,567,641,680 | 405,968,967,092 |
| Alternating | 124 | 12,455,720,004 | 10,676,331,432 |

The alternating procedure improves the worst bound among methods covering all cases here. Choosing by H is even simpler on these known alternatives, but H is hidden in the general problem. The tests do not settle a worst case over arbitrary packets, other clocks or other reaction laws.
