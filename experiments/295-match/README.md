# 295 · Can one reading tell whether two waves have the same winding?

**Yes, with enough control over how evenly they turn.** At each point on two rings compare the directions of their unit arrows. Draw a third arrow at the angle between them, keeping the sign. Average these new arrows and take the length of the result.

If both waves turn evenly, the length is one when the winding counts agree and zero otherwise. For example, −7 compared with −7 gives one. Comparing −6 with −7 gives zero because the relative arrow makes a full turn. Each original ring can have an unknown starting direction.

## How much distortion is too much?

Measure position and phase in radians. If a ring winds n times its average phase slope is n. Allow the **root mean square departure from that slope** to be at most B on each ring. The observer knows this bound and gets only the final length.

| B per wave | Smallest reading at a match | Largest reading one turn apart | Largest reading two turns apart |
| ---: | ---: | ---: | ---: |
| .250 | .87885 | .33763 | .17473 |
| .450 | .63398 | .55169 | .30650 |
| .475 | .59686 | .57365 | .32217 |
| .500 | .55871 | .59455 | .33763 |
| .525 | .51966 | .61438 | .35287 |

At B=.45 call readings above .593 a match. That works even with an absolute error of .04. The hardest mismatch is always a single turn apart.

The [certified crossing](limits.csv) lies between **.48482227 and .48482228 per wave**. Below it a threshold works for all signed counts. At the boundary a matching pair and a pair one turn apart give exactly the same reading, about .58199. Both examples still fit any larger allowance.

The same instrument can check a sum. Multiply two unit waves point by point, adding their angles. Compare the result with the third wave. The three distortions can add, so the boundary per wave becomes about **.323215**. This checks a proposed answer. It does not output the sum.

## Why the two readings meet

For matching counts, the relative arrow can swing out and back. To shrink the average it can linger at the ends of its swing. When one extra turn is required, the arrow can linger near one direction and hurry through the rest. That makes a mismatch appear closer to a match.

The [proof](PLAN.md#weighted-lengths) measures the length traveled with a weight depending on direction. Cauchy–Schwarz relates that distance to the available variation in speed. The slow and fast parts of the trip can be chosen to attain the bounds exactly. The resulting integrals give the numbers in the table. The matching case also uses the same motion as the [half-turn comparison](../294-opposite/).

Trying only smooth sine disturbances would have overstated the guarantee. At B=.50 opposite sine disturbances of amplitude √2 B gave .55913 for a match and .54446 one turn apart. Those two readings are still separated although the full class already allows ties.

## What does one reading require?

The average uses the entire ring. One way to obtain it is to measure the total brightness when the waves interfere, then repeat after rotating the second wave by a quarter turn. Together the two measurements give both components of the average. This requires unit amplitudes, a common position coordinate and a stable phase offset across the two exposures.

Replacing the integral by 128 equally spaced pairs works at B=.45 if the two counts differ by at most two. At B=.475 the [sampling bound](PLAN.md#finite-observation) is inconclusive. With unrestricted counts, pure waves 128 turns apart give the very same samples as matching waves. The same issue occurs with every fixed number of equally spaced pairs.

## Checks

Run `python run.py 295` to repeat the calculation or `python -B experiments/295-match/check.py --details` for the independent check. The [driver](match.py) uses the [arithmetic-geometric mean](https://dlmf.nist.gov/19.8#i) and two brightness measurements for each sampled comparison. The [checker](check.py) bounds the elliptic integrals by series with integer rounding and checks the discrete averages by summing the surviving Fourier terms.

In [limits.csv](limits.csv), b is the combined allowance, twice B for two rings or three times B for the sum check. Columns s0, s1 and s2 give the parameters in the proof for differences of zero, one and two. In [examples.csv](examples.csv) the 30 sine comparisons use 16 or 128 samples. Adding constant phases or using the three-wave product changed the readings by less than 10⁻¹². All [planned checks](PLAN.md#checks-before-scoring) passed.
