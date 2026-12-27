# 77 · A chain of scales can lose the next return

**The chain found 17 of 44 times when the rotating cloud came closer than ever to its starting direction.** It predicted 19 other returns that failed to set a record. At lags 33 through 128, just two of its 14 predictions were right. The chain works exactly for a constant step. Small variations between breathing cycles matter here.

## What the function does

Start with the fractional turn x per amplitude peak. Extract the integer part of 1/x, then use the remainder as the next x. Each integer a generates another possible return scale by `next = a × current + previous`, starting with 0 and 1. These scales are the denominators of the continued fraction convergents. The relevant approximation minimizes distance from an integer after j steps, as in [Ian Short's account of best approximations](https://arxiv.org/abs/0912.1997).

The [checker](check.py) independently scanned every lag for rigid rotations using exact decimal inputs, including synthetic rational steps through denominator 128. It reproduced the chain throughout. Scanning the same mean angle directly therefore gives identical predictions. The chain compresses a calculation. These results give no evidence that the cloud implements the function or writes its outputs into a register.

## Test against the cloud

Use the [saved peaks from 61](../61-golden/peaks.csv). Estimate step and period from 32 intervals and predict the following 128, with the end of training as the starting direction. We had seen these records in 61 before setting the [new rules](PLAN.md). This is a temporal holdout on existing data. The primary detector samples every two time units and smooths amplitude with an 80-unit half-window. Every selected interval passed the timing and dip requirements.

| Forecast on ten main runs | Hits / predictions | Hits / actual records | Mean distance error in turns | Mean elapsed time error |
| --- | ---: | ---: | ---: | ---: |
| 32 training intervals | 17/36 | 17/44 | .07425 | .5466 |
| Last 8 training intervals | 17/41 | 17/44 | .10492 | 1.0573 |
| Linear carrier / breathing frequency | 22/35 | 22/44 | .02254 | .1783 |
| Golden step | 13/90 | 13/44 | .21210 | .4632 |

Errors are absolute and averaged over each model's predicted lags, including false alarms. The models select different lags. The [independent frequency calculation](../37-spectrum/) did best on these measures. It still missed the 80% precision and recall, 0.01 turns and 0.10 time-unit requirements. The 32-interval method hit 15/22 predictions at lags 2–32, where there were 26 actual records.

For example, run 2 gave a mean of 67.156914 turns and 428.64734 time units per peak. The chain gave lags **6, 13, 19, 51**, with spacings 5, 7, 6, 32 after the automatic record at one. The actual records were **6, 7, 19, 70, 89, 108**. At 51 the predicted time of 21,861.014 was close to 21,861.197, but the field missed its starting direction by 0.03127 turns. The prediction was only 0.00262 turns. The earlier return at 19 was closer.

## Sensitivity and failed predictions

| Run | Grid h | Profile w | Predicted record lags | Observed record lags |
| ---: | ---: | ---: | --- | --- |
| 0 | .25 | .982 | 3, 118 | 2, 3, 101, 104, 122 |
| 1 | .25 | .983 | 3, 127 | 3, 15, 18 |
| 2 | .25 | .984 | 6, 13, 19, 51 | 6, 7, 19, 70, 89, 108 |
| 3 | .25 | .985 | 3, 37, 40, 77, 117 | 3, 46, 49 |
| 4 | .25 | .986 | 6, 37, 117 | 6, 31, 37, 43, 117 |
| 5 | .125 | .982 | 3, 10, 73, 83 | 3, 16, 26, 98 |
| 6 | .125 | .983 | 2, 3, 11, 14, 25 | 2, 3, 8, 22, 69 |
| 7 | .125 | .984 | 5, 11, 71 | 5, 27, 38, 65, 76 |
| 8 | .125 | .985 | 3, 10, 13, 23 | 3, 10, 13, 72 |
| 9 | .125 | .986 | 6, 13, 71, 84 | 6, 7, 13, 97 |

Run 4 hit all three predictions but missed two other records. None of its predicted lags above six survived the finer grid at the same w. Every main record set changed with resolution. The alternate detectors found 16 hits from 35 predictions with 45 actual records for the 48-unit smoothing half-window, and 17 from 32 with 46 actual for eight-unit sampling.

For the eight challenge launches the primary method scored 8/21 predictions against 31 actual records. The eight-interval model scored 9/20, the frequency ratio 11/16 and the golden step 8/72. Run 13 had its second push at 42,000 before the training window began near 47,190. Run 17 trained from roughly 33,449 to 48,783, straddling the second push. The latter run's four predicted lags had mean time error 112.6. This dominates the challenge average of 22.16 for the primary model. Neither second push occurred during scoring.

## Why a large gap alone was unreliable

Let ε be the absolute difference in unwrapped turns per cycle between the two halves of training. At lag j the observed cumulative phase error stayed within jε at 936 of 1,270 scored main lags. The error in distance to the nearest integer stayed within that scale at 1,014. The distance function can hide part of an unwrapped phase error.

A predicted distance more than 2jε away from the previous predicted minimum preserves the record decision **if every earlier phase error, including the present one, stays inside its own budget**. This premise already failed at the first step of all ten primary records. Of 471 large-gap decisions, eight were wrong. Of the other 799, 38 were wrong. Many decisions were simply that no new record would occur. These counts cannot replace the exact-lag precision and recall above.

Run `python run.py 77` from the project root. [forecasts.csv](forecasts.csv) lists each forecast and the observed lags. [lags.csv](lags.csv) gives all distances, times, running drift checks and record flags. Lag one has no previous comparator and its score flag is zero. Run `python -B experiments/77-returns/check.py --details` to verify every forecast and compare the detectors.
