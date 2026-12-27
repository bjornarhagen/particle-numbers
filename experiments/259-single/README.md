# 259 · Four costs with one unknown calibration

**Four consecutive costs suffice with unknown gain. With unknown offset, they suffice when all four costs are defined.** We could not verify the full offset claim when the instrument can report an arbitrary number at an undefined cost. Both [forecast misses](controls.csv) come from the same comparison.

The question is whether two crossing times in the [232 wave family](../232-subsequences/) can explain the same observations. Each cost is an ideal limiting optimum, taken at one fixed harmonic before comparing frequencies. We assume access to this model, consecutive known labels N through N+3 and a sufficiently small interval around the original launch. The instrument has one unknown constant, either a real offset or a positive gain. Error ε is measured in original units before any gain.

| Instrument and policy | Four at zero error | Worst uncertainty when ε≤c/N² |
|---|---|---|
| Unknown gain, including arbitrary readings or blanks at B_n=0 | Sufficient | Proportional to ε |
| Unknown offset, all costs defined | Sufficient | Proportional to ε |
| Unknown offset, arbitrary readings or blanks at B_n=0 | Unresolved | Upper bound O(Nε+1/N) |

Here c>0 can be chosen small enough, and N must be sufficiently large. The bounds concern the largest possible distance between compatible values of λ=T/(4π). [249](../249-calibrated/) gives pairs of genuine lists of **three** that agree at distinct times for each instrument. Thus four is the minimum in the verified cases. For the unresolved offset policy the [five-reading theorem](../245-five/) still applies.

## Which comparison failed?

A phase near a node can give an exceptional cost. A genuine cost can return to the ordinary value near that node. At an exact zero of the denominator B_n, our permissive convention instead allows an arbitrary reported value. For two different candidates there can be at most one exceptional position in each list. Most possible placements contradict the ordinary readings immediately.

The remaining [integer test](PLAN.md#two-common-ordinary-positions) considers distinct exceptional positions r,s counted from zero. It estimates a number that would have to be an integer for the two candidates to agree at very small errors. The index m counts how many of the two exceptional positions use a genuine return. Both implementations agreed on all twelve intervals.

| Unknown | Positions r,s | m=0 | m=1 | m=2 |
|---|---|---:|---:|---:|
| Offset | 0,3 | >.0518 | >.1062 | >.1606 |
| Offset | 1,2 | **Unresolved** | >.4422 | >.1106 |
| Gain | 0,3 | >.1378 | >.0312 | >.2008 |
| Gain | 1,2 | >.0726 | >.1133 | >.2997 |

The table gives lower bounds on distance to an integer. For offset, positions 1 and 2, m=0, the [shifted interval](constants.csv) runs from about **1.99911 to 2.00654**. It includes 2. Both the exclusion test and the stronger forecast of a gap above .01 failed. In fact, the full interval lies within .01 of 2. The failed exclusion leaves open whether the true value can equal 2. We have no actual matching pair of four from that calculation.

This case requires two different undefined positions, one per candidate, each reported as a number matching a regular reading in the other list. An erasure cannot do that. So the fine result also holds for unknown offset with erasures alone, or when at most one arbitrary substitution is permitted **in total across the two explanations**. One substitution per candidate still permits the unresolved comparison.

The most sensitive input is the logarithmic derivative of the ordinary oscillation amplitude. [258](../258-amplitude/) places it between −10.78020 and −10.74277. In the failed case a hypothetical slope making the leading equations fit is near −10.747, inside that interval. A tighter estimate would have to account for the same derivative occurring in more than one term.

## When larger errors matter

For **both policies and both instruments**, the uncertainty is bounded above by a constant times min(1,Nε+1/N). Once ε≥C/N² for a sufficiently large constant C, the worst uncertainty is proportional to min(1,Nε). This uses the [ordinary positions](PLAN.md#make-the-bounds-uniform) for the upper bound and a [genuine pair of endpoint returns](PLAN.md#why-larger-errors-can-be-more-costly) for the lower bound. Neither depends on excluding the missed integer. We give no numerical starting N or transition constant here.

Use `python run.py 259` and `python -B experiments/259-single/check.py --details` with the verified inputs from 232, 236 and 258. The [saved intervals](constants.csv) use units of 2⁻⁸⁰. The two implementations check algebraic conditions on the continuous wave. They do not sample high-index costs or measure practical instrument noise.
