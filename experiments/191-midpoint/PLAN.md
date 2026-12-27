# 191 · Where does the disputed middle launch settle?

Two numerical implementations in [182](../182-saddle/) disagreed at one tick. For q₀=423503255033/549755813888 the driver had winding −2 at tick 2,921 and −1 at 2,922. The replay had already reached −1 at 2,921. They agreed on the final integer for that gain and every symmetric probe. Can exact bounds settle both the dispute and the existence of a lasting transition in a very small interval?

Use the **exact** grid, calibration and slot 1 gain of [176](../176-edge/PLAN.md). Test q₀ and q₀±10⁻ᵖ for all p from 5 to 10. Keep the midpoint fixed even if a fresh bisection would change it. Use no results from any other study after 182 to select these gains. Do not rerun the preceding bisection here.

## Predictions

1. Predict the driver history wins at the disputed tick. Claim this only if all signed cells through that tick are resolved and there is no zero on the time edge. Test separately the tick of the final event and the final winding. Record the site of the last event with no directional forecast.
2. Predict every integer for ticks 1,688 to 6,000 of all twelve offset launches matches the archived driver. Test each pair's first disagreement since 1,688, count of returns to agreement, and first tick after the last agreement against [the clocks](../182-saddle/controls.csv). At the last separation test whether exactly one event occurs across both launches in that step. Record where it occurs and which launch changes. Also test the pattern in 182 that both have −2 immediately before and then −2 and −1 throughout. The recorded failures there are part of the comparison.
3. Predict all 13 final windings become permanent by tick 6,000, with −2 at each lower gain and −1 at the midpoint and each upper gain. Require final upper energy bounds below .55. Test whether the final **nominal** energies of 182 differ from the exact energies by at most .001 using the enclosure. Keep an inconclusive threshold comparison separate.
4. Predict a provable gain interval of length **10⁻¹⁰** with different permanent windings at the ends, using one of the two half intervals at p=10. The fallback test for the outer pair alone has length 2×10⁻¹⁰. This locates at least one basin boundary. It cannot establish a unique critical gain, monotone dependence, a continuum transition, or that every intervening gain settles to one of these answers.

## From exact samples to the intervening gains

Suppose a,b are two tested gains with a<b, H₆₀₀₀<.55 at both ends, W(a)=−2 and W(b)=−1 there. Apply the [181 argument](../181-basin/PLAN.md) on the smaller closed interval [a,b]. Its deformation, escape and derivative bounds use only 0≤q≤1. Its endpoint neighborhoods need H₆₀₀₀+.01<.75, implied here. Thus at every fixed time from tick 6,000 on, including fractional ticks, there exists an intervening gain whose interpolated polygon has a zero then. The gain may change with time.

The relative endpoint components within [a,b] have inner boundaries s₂≤s₁ strictly between a and b. At each boundary the radius is bounded forever and H>.75 at every tick. For every n≥1 the gains s₂−δₙ and s₁+δₙ with δₙ=2⁻⁽²¹⁶⁴⁰⁺⁴ⁿ⁾ have energies above .74 through tick 6,000+n yet converge to twists of winding −2 and −1 respectively. These statements require the full proof of 181 with the new endpoints and all of its common arithmetic checks. The boundary gains here may differ from the two extremal ones of 181 on [0,1].

## Method and rejection

Use the [119 integer wave bounds](../119-launch/), [115 protection](../115-protect/) and [125 stationary test](../125-limits/) as in [146](../146-rebound/), replacing only the input layer by the exact gain prescription. Use the two independent rational pulse implementations of 176. Start with the 128-bit failure control and then use initial precisions 1,536, 2,048 and 2,560 bits in that order until the propagated pointwise error stays at most 2⁻⁸⁰. Resolve the signed cells at the usual 40-bit corner precision. Keep any unresolved cell or failed bound as a failure of the corresponding assertion. Use the independent integer replay from launch before claiming exactness. Check reversed terminal polygons as a sign control.

Keep `trials.csv`, `controls.csv`, `states.csv`, `envelope.csv` and `patches.csv` as in 146. Save individual comparisons in `comparison.csv` and separation measurements in `pairs.csv`. This study tests winding and the discrete energy at the selected gains. It supplies no enclosure for the derivative in q, local departure clock, profile model, or intervening gains in the bisection of 182.
