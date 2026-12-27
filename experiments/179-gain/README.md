# 179 · Four measurements, even without calibration

**Use the largest odd spacing K with 5K≤n.** Then four phase ramps determine the present winding of every nonvanishing polygon with at least five sites, even when every measured intensity is multiplied by the same unknown positive number. This assumes exact data and the normalized preparations of [177](../177-ramps/). It does not establish a tolerance to unknown noise.

## How a factor can hide a turn count

Take n=20. At the original spacing K=floor(n/5)=4 the four preparations use frequencies 0,4,8,12 in cycles per ring. There are two polygons with the following properties.

| Polygon | Winding | Intensity gain |
|---|---:|---:|
| X | 4 | 1 |
| Y | −1 | about .905224 |

**All four intensities at every site coincide** when the specified gains are applied. The difference in the two integers is five. Even an exact observer with unrestricted processing could not distinguish these two cases. Changing the spacing to 3 suffices. A fifth original ramp also breaks the tie.

The [proof](PLAN.md) classifies all ambiguities for the original four preparations. With unknown common gain, two different windings can give the same measurements exactly when n leaves remainder 0, 4 or 12 on division by 20, for n≥5. This is equivalent to n divisible by four and floor(n/5) even. The first such length is 12. The possible pair of windings has a difference of n/4.

## Why the parity of the spacing matters

Each measurement after one tick mixes the directions of the two adjacent edges. In [177](../177-ramps/PLAN.md#the-finite-polygon) these directions were recovered as roots of a quadratic at each site. With unknown gain, taking the measurements at four different angles leaves one additional unknown coefficient.

The new calculation shows a strong restriction on how two solutions with different gains can differ. Shift the edge directions by half the span of the probe angles. Comparing the two solutions forces each sequence of shifted edges to alternate between two directions. Products of the neighboring directions must be real. The proof uses the root-of-unity argument of [178](../178-nearest/) because both sequences must close around the ring.

The common shift means that all shifted edges must multiply to (−1)^K. The first polygon in any genuine ambiguity must have product +1, so odd spacing rules it out. The second polygon must have product (−1)^(n/2). This accounts for the extra restriction on n.

To decode, solve the [gain quadratic](PLAN.md#how-to-recover-the-gain) at one site. There are at most two positive candidates. For each, check whether the reconstructed edge pairs fit together around a closed polygon. At the odd spacing exactly one gain survives, and the windings of all its valid assignments agree.

## Checks

The [pairs table](pairs.csv) contains 37 examples among n=5 through 257. The maximum discrepancy between the four scaled readings was below 10⁻¹³. The smallest observed separation exceeded .243 with a fifth ramp, .052 at equal gains and .014 after changing the spacing to the largest allowed odd value. The supplementary n=576 has K=115 already odd.

The [decoder trials](tests.csv) gave the predicted answer sets on all 1,666 inputs. The first pair occurred on 12 sites with windings 3 and 0. Both answers survived at K=2 and each input gave only its correct answer at K=1. The [controls](controls.csv) include the condition number of each interpolation and the closure tests at both spacings. The tables use floating point. The exact result follows from the algebra.

Run `python run.py 179` to regenerate the tables. Run `python experiments/179-gain/check.py --details --replay` for the independent check. Omitting `--replay` skips the second decoder.
