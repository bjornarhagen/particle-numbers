# 314 · The ring can check whether three turns plus four make seven

**Eight releases and one early observation time suffice to test a+b=c.** This uses the nonlinear equation of [156](../156-persist/) on three supplied waves. The counts can be arbitrarily high, repeated, negative or zero. The same time and threshold work throughout the ideal model. No one needs to read the three counts first.

Each input is a ring of equally long arrows turning at a steady spatial rate. The starting directions can be unknown. Give each arrow length 1/3. Add the three waves and set the initial velocity to −1/4 of the resulting field. At time 1/16, average the arrows around the ring, keeping both components. Combine these averages over the eight releases as described below. Say yes when the length of the result exceeds 11 millionths.

| Question | Eight releases | Four releases | Six releases |
| --- | ---: | ---: | ---: |
| 3 + 4 = 7? | 140.81 | 140.81 | 140.81 |
| 3 + 7 = 4? | 0.00 | 140.81 | 140.81 |
| 7 + 3 = 4? | 0.00 | 140.81 | 0.00 |

These are [computed lengths](controls.csv) in millionths at time 1/16, rounded to two decimals. At 127 + 128 = 255 the complete test still gave 51.67. A zero in this table is a sampled result. The guarantee for a false statement is a small upper bound.

## How the wave does the comparison

The equation mixes three copies of the field. One resulting pattern has a+b−c turns. When that count is zero the arrows of this pattern agree around the whole ring. Their average survives. Otherwise they cancel.

Other mixtures can survive too. For example the second row above has 3+4−7=0 when the second and third roles are exchanged. To select the desired term, reverse the first two inputs independently to get four launches. Add the two measured averages where their signs agree, subtract the two where they differ. Repeat with the third input turned a quarter turn forward. Rotate this second result a quarter turn forward too. Add the two results and divide by eight.

The second set of four cancels unwanted orientations. Our initial [six-release guess](PLAN.md#could-fewer-releases-isolate-this-term) kept one of them. Eight is minimal for exact isolation of this cubic term using only phase shifts and a linear combination with total absolute weights at most one. This leaves other detector designs open.

## What keeps the signal visible

Early in the evolution the first nonlinear response dominates. On a match its time integral contains a constant part. The oscillating parts can only add to that integral. The [proof](PLAN.md#error-uniformly-in-the-three-counts) bounds all later corrections by 6.7 millionths independent of frequency. Even a common exposure spread anywhere from 1/20 to 1/16 gives a leading signal above 22 millionths on a match and zero otherwise. The threshold allows up to four millionths of additional total error.

The equipment must reproduce all three inputs across releases, with the intended phase changes and a common reference for the detector. For example, [one sufficient budget](PLAN.md#phase-timing-and-readout-errors) allows phase errors of one millionth of a radian per arrow, timing errors of four millionths of a time unit within the stated observation limits, and a complex mean error of one millionth per release.

The spatial mean is demanding. With only 16 evenly spaced output sites, the false statement 3 + 4 = −9 scored 139.98 millionths. A pattern with 16 turns looked constant at those sites. Losing the first sign setting also killed the true response. Preparation energy grows with the squared counts. A fixed observation time gives no evidence of faster arithmetic. Given the integers, add and compare directly. Given direct access to complex multiplication, one can also form the desired three-wave product and average it without evolving the ring.

Run `python run.py 314` or `python -B experiments/314-add/check.py --details`. All [96 release groups](releases.csv) and 20 controls passed the [planned comparisons](PLAN.md#checks-before-scoring). The [driver](add.py) uses split wave propagation. The [checker](check.py) integrates the original equation independently. The grids illustrate selected cases. The uniform guarantee comes from the analytic bounds.
