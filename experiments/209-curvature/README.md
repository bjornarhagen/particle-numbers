# 209 · Extra winding steps favor one direction

**A bounded change to the imaginary velocity can create arbitrarily large positive turns, yet cannot take the winding below −2 once the RMS change is small enough.** This is a statement about the particular wave of [156](../156-persist/). The perturbation is smooth, has no real component, and the initial field stays at one. The terminal winding remains −1.

Fix a peak cap A on the velocity change. “Small enough” can depend on that cap. Two thresholds play different roles.

| Peak cap | Consequence as RMS tends to zero |
|---|---|
| Below A★, about .406175 | Exactly one change, 0 → −1, by [196](../196-cap/). |
| At or above A★ and below A† | Only 0, −1 and −2 can occur. Reaching −2 is possible. |
| Above A† | Arbitrarily high positive excursions are possible with the same fixed cap. The lower bound −2 still holds. |

Here **2.0191 < A† < 2.3829**. This study leaves equality at A† open. Winding counts turns counterclockwise around zero. It is undefined when the field reaches zero. These are statements about the continuum. They do not guarantee visibility at a fixed sampling rate.

## How a preferred direction arises

Let t₀ be the [original crossing](../183-slips/) near 4.8707084491. Every event of a sufficiently small RMS perturbation must lie very close to this point in space and time. Near it, at any given position x, the real part decreases through zero at exactly one time T(x). Let q(x) be the imaginary part at that time. Each zero of q marks a spacetime zero.

Purely imaginary velocity initially changes only the imaginary component of the freely traveling waves. The force later converts some of that change to real displacement. The conversion coefficient is −2 Re u Im u. Integrating it along the path from x=t₀ to the event gives P. The [checked bounds](bounds.csv) put P between −2.674 and −2.351.

The [derivative argument](PLAN.md#derivatives-along-the-zero-curve-of-the-real-component) gives

    T″(x) = a + c q′(x) + a uniformly small error,

with a between −1.067 and −1.015, and c between −3.543 and −3.116. Thus T′−cq decreases strictly. The small error tends to zero for each fixed peak cap. It can depend on the peak but needs no bound on higher derivatives of the velocity change.

To see why this limits clockwise turns, freeze a time t. In each interval where T(x)<t, the real part has already crossed to the left of the origin. A net clockwise contribution would require q to start negative and end positive. On any interior such interval T′ starts nonpositive and ends nonnegative. Since c<0, that would make T′−cq increase between the endpoints. Only the left and right boundary intervals can each give a clockwise turn. The [degree proof](PLAN.md#why-two-turns-backward-is-a-limit) also covers nonsimple and simultaneous zeros.

## What determines the second threshold?

Let k be the original real spatial curvature, s the imaginary spatial slope, and d the remaining amplitude factor from damping at t₀. Then

    r₀ = a/c = 2k/P − s,
    D(M) = (M²−s²)/(2M),
    A† = (r₀+√(r₀²+s²))/d.

Between two zeros of q, the peak cap limits how quickly q can rise or fall. For M=dA≥s the largest limiting area between those zeros is a triangle with area D(M) times half their squared separation. When D(M)<r₀, the curvature term a wins. The graph of T restricted to the zeros is then strictly concave. Events cannot accumulate a positive winding. When D(M)>r₀, large alternating triangular lobes of q can change the order. In particular every positive step can precede every negative step. Removing the conversion term would leave only negative curvature, so that altered rule misses this possibility.

The threshold depends on the accuracy of P. With just one subdivision per time step its bracket ran from about 1.43 to 3.78. Eight subdivisions and a symmetric energy estimate for the unsampled tail give the tighter bracket above. Dropping the symmetry improvement would lower the left endpoint to about 1.97. The cap comparison at 2 would then be inconclusive.

## What failed when we changed the spacing?

At pulse amplitude bound 11/4, the [geometric construction](PLAN.md) spaces the positive roots by a fixed ratio R and reflects them to the other side. The [area tests](controls.csv) evaluate the limiting event times before smoothing. The strict margins survive sufficiently small smoothing. At R=64 the four examples reach windings 1, 3, 7 and 21 immediately after the central event. Their final winding is always −1.

The sufficient spacing test succeeded for R=16 and 64 and failed for R=2 and 4. The stress case R=2 also broke the intended time ordering.

* The first two lobes then have equal widths and opposite areas. The three rows marked `open` all have cumulative area exactly zero at the second root. The time shift there still has a definite sign from curvature.
* The worst-case allowance loses its positive margin at all 18 odd-indexed roots. Direct summation still gives the intended sign at the first root of each example. At the other 14 the predicted time sign reverses.
* The winding just after the central event is then +1 in all four stress examples. The `after_center` pass checks positivity. Its value columns record how much height was lost.

This contrasts with [199](../199-imaginary/), where allowing peaks to grow can give every finite winding history from 0 to −1 in unit steps. This study gives no bound uniform in growing peaks.

## Verification

First verify 156, 183 and 196. Run `python run.py 209` and `python -B experiments/209-curvature/check.py --details`. The programs check the integral intervals, coefficient signs and geometric tests. The general claims use the analytical proof in the [plan](PLAN.md).
