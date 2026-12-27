# 181 · One pulse can delay settling on either side

**Keep every other pulse fixed. Vary the strength of one pulse between off and on. For either final winding, −2 or −1, some launches take arbitrarily long to reach low energy.** This statement is exact for the discrete recurrence. It does not give a time at which winding last changes.

Our starting points were [155's YM](../155-stencil/) and [142's 127Y](../142-hidden/). They differ only at slot 1. Keep the original calibration and let q multiply that pulse. The archived [endpoint bounds](endpoints.csv) at tick 6,000 are

| q | Permanent winding | Upper bound on half-step energy |
| ---: | ---: | ---: |
| 0 | −2 | .437377 |
| 1 | −1 | .159832 |

At any fixed time from then on, including between ticks, some intermediate q produces a zero. Otherwise one could continuously deform the −2 curve into the −1 curve without passing through zero. The required q can depend on the chosen time.

## A boundary for each endpoint

A launch belongs to the set Dᵣ if it reaches winding −r with half-step energy below .55. The [low-energy argument](PLAN.md#a-low-energy-region) combines the protection result of [115](../115-protect/) with the stationary test of [125](../125-limits/). Even energy at most .75 suffices to preserve the current winding. If that winding is −1 or −2 the field also converges exponentially to one uniform twist. Its limiting energy is below .37.

The sets D₂ and D₁ are open relative to [0,1] and disjoint. Move inward from each endpoint until first leaving its set. Call the two boundary gains q₂ and q₁, so 0<q₂≤q₁<1. They may coincide. At either one, energy stays above .75 at every tick. Entering that region of protection would fix winding on a whole neighborhood. The points just inside the component force the choice −r, hence eventual entry below .55 on the boundary itself. This would put the boundary in the open set.

## Why a bound at very high energy helps

A site reaching radius 80.5 for the first time forces the next largest radius to grow by a factor greater than 1.04. It would grow indefinitely. Since every trajectory inside either component converges to a twist, none can reach that radius. The boundary inherits the bound at every fixed tick by continuity. This argument avoids assuming that the numerical recurrence dissipates energy at every step.

The explicit [comparison](PLAN.md#an-explicit-time-bound) now works on a fixed bounded region. For integer n≥1 put

    δₙ = 2^(−21640−4n).

Both q₂−δₙ and q₁+δₙ have energy above .74 through tick 6,000+n. They still end in their respective components. These tiny offsets are sufficient conditions measured from unknown boundary gains. Their size reflects a conservative bound on error amplification. They are not estimates of the gains one would need to observe a delay in practice.

## A trajectory that extends into the past

For each side, move the origin of time to the first tick with energy at most .55. A subsequence converges on every finite interval to a bounded solution defined for all integer times. Its future limit is a uniform twist of the corresponding winding. The lower limit of its energy in the past is strictly above .75. Otherwise shifting this first limiting orbit farther into the past would give another limit, protected at time zero and inheriting the same future winding by continuity. That would force energy below .55 later, contradicting the lower bound .55 inherited on every finite interval from the distant past. We have no identification of the past state or assertion of a unique transition.

## Verification

All 32 [rational comparisons](bounds.csv) passed. Raising the direct budget to .76, lowering the escape test to 80 and using the simpler stationary criterion each failed the corresponding [control](controls.csv). The [delay comparison](clocks.csv) passed all six arithmetic checks, with the general case following by a ratio of 3/4. Using three extra bits per delayed tick gave the first sampled failure at n=1,000.

Run `python run.py 181` and `python -B experiments/181-basin/check.py --details`. The endpoint evidence depends separately on the full replays of 142 and 155.
