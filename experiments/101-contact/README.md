# 101 · A seven-slot reading predicts the first wave response

**The two 27-slot rings of [100](../100-obstructions/) produce different waves even though their pair counts and every full-lap cubic memory reading agree.** From the shorter memory we predicted which wave would have the lower mean, when to look and how large the difference would be. The prediction worked at short times. A later test on another pair even gave the wrong sign.

The sensor reads the spatial mean M of the imaginary field relative to the launch phase. This is an early analog response. There is no measurement of a phase slip, peak count or final winding here.

## The 27-slot prediction

Mark X at 0, 1, 6, 10, 12, 19 and Y at 0, 6, 7, 12, 16, 25. Give every slot its binary value minus the common average as initial angular velocity. The [nonlinear wave](../72-slips/) starts at u = 1. The slots are uniform. We did not feed a memory or a harmonic filter into the wave.

Every window of up to six slots occurs equally often in the two patterns. A seven-slot window first reveals a difference. The marked triple at offsets 0, 4, 6 occurs one extra time in X. The difference in the unnormalized seven-step memory sums is 6r⁸ at retention r. Taking the equal-weight limit r → 1 and dividing by six gives **K = 1**.

Use slot width D = 1/16 and velocity multiplier ε = 1. Positive K predicts a lower M in X. Time .15625 is the first possible contact of the two outer slots of the window with the same wave cone. The predicted signal grows initially as the fifth power of the time since contact.

| Time | Leading prediction for M(X) − M(Y) | Measured on 128 cells per slot |
| ---: | ---: | ---: |
| .15625 | 0 | −5.74 × 10⁻¹⁸ |
| .171875 | −1.725 × 10⁻¹² | −1.695 × 10⁻¹² |
| .1875 | −5.519 × 10⁻¹¹ | −5.399 × 10⁻¹¹ |

The planned first damping correction gives −5.39937 × 10⁻¹¹ at .1875. The measurement was −5.39860 × 10⁻¹¹. These are small differences between two means. An absolute detection threshold of 10⁻¹⁰ would hide the entire example at this width.

## Why a shorter reading helps

For a binary mask b, let T(j,w) count marked triples at offsets 0, j, w. Write Δ for X minus Y. At the first unequal memory polynomial, tick w+1, only terms containing both end slots and an inner slot can differ. Repeated indices reduce to counts of marks or pairs. Therefore

    ΔP_{w+1}(r) = 6 Σ_{j=1}^{w−1} ΔT(j,w) r^(2w−j)
    K = ΔP_{w+1}(1)/6 = Σ_{j=1}^{w−1} ΔT(j,w).

Reflection reverses the interior offsets. It preserves K and the wave mean. A directed reading at a particular retention can change sign under reflection. Taking the equal-weight limit is part of the predictor. The [plan](PLAN.md) fixes this choice before the launches.

The earliest affected time is bounded by t₀ = (w−1)D/2. All pairs here have identical contiguous word histograms through length w. Thus any continuum response depending on a shorter neighborhood has equal spatial means. At time t₀+z, for 0 ≤ z ≤ D/2, a cone touching both outer slots covers lengths z−x and z+x in them for |x| ≤ z. It covers every interior slot fully. The leading imaginary field is half the integral of initial velocity over this cone. Its cubic mean difference is ε³ K z³/n on n slots. The imaginary force contains the negative of this cube. Integrating twice gives

    ΔM(t₀+z) ≈ −ε³ K z⁵/(20n)
    ΔM(wD/2) ≈ −ε³ K D⁵/(640n).

The first damping correction multiplies the last expression by 1−.08D(3w/4−1/6). This is a short-time expansion at fixed mask, strength and damping. The full evolution also changes the real field, which feeds back into M. A finite stencil can produce an early numerical signal. We measure that separately.

## New outcomes on 92 pairs

Use all 30 structured pairs of 100. All tie on the entire full-lap polynomial and on the ordered pair counts. For a second test, take every pair of distinct six-mark patterns on 15 or 16 slots with identical pair counts, grouping rotations and reflections first. These 62 pairs were selected after examining the geometry and before seeing the wave outcomes. None of the 62 ties on the complete-lap polynomial. They test how well the same rule transfers. Some comparisons reuse masks.

At each of D = 1/16 and 1/8, ε = 1, the predicted first directions and ties were **all correct under the planned relative cutoff**. The structured cases all have K positive, so they alone could not test a constant guess. The holdout contributed 50 positive K, five negative and seven zero. Use S = |ε|³ D⁵/(640n) and call |ΔM| ≤ S/4 a tie. The two finest grids and the shorter step must agree. The following first-probe counts apply separately to both widths.

| Prediction | Correct directions | Correct ties | Wrong directions | Unexpected ties | Missed differences |
| --- | ---: | ---: | ---: | ---: | ---: |
| Equal weights K | 85 | 7 | 0 | 0 | 0 |
| Always predict X lower | 80 | 0 | 5 | 7 | 0 |
| Always predict a tie | 0 | 7 | 0 | 0 | 85 |
| Half retention, either orientation separately | 85 | 0 | 0 | 7 | 0 |

The directed signs disagreed between orientations on six of the seven ties. In all seven the coefficients cancel when added. This removes the leading term, leaving room for smaller finite-time effects. In cases 66 and 87, grouping each word with its reflection also gives matching counts through length w+1. Reflection symmetry then protects the continuum mean through the first end time.

For five of the seven, the equal-weight memory first differed at a later tick. We predicted the new sign and magnitude at the corresponding later time. Cases 53 and 54 stayed tied in that memory through a full lap. We checked a later null for each. **All five later signs and both later ties passed at both small widths** under the relative cutoff. There were no unresolved relative decisions.

## Magnitudes, resolution and attempts to break the forecast

Normalize absolute errors by L = S max(1, |K|), using the later K for the later probe. End errors include both probes. The first damping correction is scored on nonzero predictions. Mesh changes compare 64 to 128 cells per slot, and the time-step change halves the step on 64 cells per slot.

| Worst normalized error or change, ε = 1 | D = 1/16 | D = 1/8 |
| --- | ---: | ---: |
| At contact, predicted zero | 6.66 × 10⁻⁷ | 4.89 × 10⁻⁷ |
| Midpoint, prediction 1/32 of the end value | .00124 | .00284 |
| End, leading term | .05085 | .10535 |
| End, damping correction | .000826 | .002020 |
| End, mesh change | .00324 | .00304 |
| End, time-step change | .00195 | .00183 |

All small-width tolerances passed. At D = 1/16 the largest normalized signal at contact fell from .000460 on 16 cells per slot to .0000486, .00000516 and .000000666 on 32, 64 and 128. The leading formula's worst end error instead **rose** from .0211 to .0508 over the same refinements. Coarse discretization partially hid the missing damping term. The corrected error fell from .0678 to .000826.

The detector changes the verdict. The table counts correct directions **or** cutoff ties. Each fixed cutoff is an absolute threshold on the difference of the means. It does not quantize the two separate readings.

| D | ε | First, S/4 | First, 10⁻¹² | First, 10⁻¹⁰ | Later, S/4 | Later, 10⁻¹² | Later, 10⁻¹⁰ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1/16 | 1 | 92/92 | 92 | 12 | 7/7 | 7 | 3 |
| 1/8 | 1 | 92/92 | 92 | 92 | 7/7 | 6 | 7 |
| 1/4 | 1 | 92/92 | 87 | 92 | 7/7 | 5 | 5 |
| 1/2 | 1 | 92/92 | 86 | 87 | 6/7 | 5 | 5 |
| 1 | 1 | 92/92 | 86 | 87 | 4/7 | 4 | 4 |
| 1/8 | 2 | 92/92 | 91 | 92 | 7/7 | 5 | 6 |
| 1/2 | 2 | 92/92 | 86 | 87 | 5/7 | 5 | 5 |
| 1 | 2 | 83/92 | 86 | 86 | 3/7 | 3 | 3 |

At D = 1/16 only five of 85 initial differences exceeded 10⁻¹⁰. At larger D a finer detector can find a difference where the leading term cancels. Two first-probe decisions were unresolved across meshes, one at 10⁻¹² for D = 1/2, ε = 1 and one at 10⁻¹⁰ for D = 1, ε = 2. Both count as failures. At the strongest, widest launch the nine unexpected relative ties were all structured pairs with w = 14. Their signals had the predicted sign but only .229 to .233 times S, far below the predicted 6S.

**Case 36 broke the later sign prediction.** On 15 slots, X marks 0, 1, 2, 4, 6, 9 and Y marks 0, 1, 2, 4, 10, 12. The first K vanishes at width four. At width six K = 1. For D = 1, ε = 1 the later prediction at time 3 was −.0001042. We measured **+.0001751**. Propagating the actual mean forces gave +.0000401 from the cubic term and +.0001350 from the real field's feedback. The cubic term itself had already reversed. At ε = 2 this pair again gave the wrong sign. In case 82 at those same settings the two terms nearly cancelled, giving a relative tie and the wrong sign at both fixed thresholds.

## Audit and reproduction

All 9,016 launches passed the ledger and sensor checks. Reflection changed M by less than 8.68 × 10⁻¹⁹, velocity reversal negated it exactly, and the largest linear mean magnitude was 1.28 × 10⁻¹³. The maximum half-step energy accounting error was 1.62 × 10⁻⁹ and peak charge magnitude was 1.54 × 10⁻¹⁰ or less. The mean reconstructed from the two forces differed from the field average by at most 1.52 × 10⁻¹² in an individual run. Across all paired measurements the discrepancy in the **difference**, divided by S for that measurement, was below 7.22 × 10⁻⁶. These checks use the same evolving field. They give no rigorous continuum error bound.

Run `python run.py 101` or verify the saved records with `python -B experiments/101-contact/check.py --details`. [patterns.csv](patterns.csv) records the two masks, first unequal triple coefficients, window lengths and memory tests. [readings.csv](readings.csv) stores individual means and force contributions. [tests.csv](tests.csv) contains the 792 comparisons, forecasts and decisions at all three cutoffs.
