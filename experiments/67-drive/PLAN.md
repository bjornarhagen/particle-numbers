# 67 · Which repeated pushes make the cloud ring?

We have seen the free frequencies in [37](../37-spectrum/) and responses to isolated pushes in [38](../38-ringing/). We set the comparisons below before simulating any of the new pulse trains.

## Prediction

Consider a freely breathing cloud with angular frequency σ and period P = 2π/σ. We apply N small pushes at times jD, j from 0 through N − 1. Each push has sign sⱼ. If a single positive push leaves the late oscillation Re[C exp(iσt)], then adding independent copies predicts the oscillation after the last push, with t now measured from that last push,

```text
Re[N C S exp(iσt)]
S = (1/N) Σ sⱼ exp[iσ(N − 1 − j)D].
```

This predicts **both size and phase**. With identical pushes, D = P or 2P makes all terms agree. At P/2 or 3P/2 successive terms cancel for even N. Alternating the signs should reverse the outcomes at P and P/2. The first cancellation on the long side of P occurs at D = P(1 + 1/N). At D = 33P/32 we predict about 64% of full response for N = 16 and almost none for N = 32. The calculation uses the actual time grid for every prediction.

## Protocol

Use the spherical equations from [17](../17-radial/). Before any trajectory compute σ by the linear boundary problem of 37. Take profile parameter w = 0.988 as the main case and reserve 0.984 to test the same response rule. Use spacing h = 0.25, time step d = 0.1 and box radius 320. Use h = 0.125, d = 0.05 for refinement. Use a fourth-power absorber rising from zero at radius 240 to 0.6 at the wall. For a wider repeat increase the radius to 512. Round D once to the nearest main time step from the main-grid prediction for each profile. Keep these physical intervals unchanged on the fine and wide grids. Use each grid's own independently calculated σ to predict S.

Each push at a solver step rotates both stored layers of the complex field by sⱼ ε r²/(100 + r²). It preserves the adjacent-layer charge at every site and imposes a spatial phase gradient. Start from the unperturbed cloud. Set ε = 0.0001 for the weak comparison.

* On each main-grid profile use one pulse alone and N = 16 positive pushes with D/P set to 1/2, 15/16, 137/144, 31/32, 1, 33/32, 17/16, 3/2 and 2. The numerical choice 137/144 is a comparison inside the central response band. It has no special status in the evolution law.
* For w = 0.988 on the main grid, alternate signs starting positive at 1/2 and 1 with N = 16. Also test N = 32 with positive pushes at 1, 65/64 and 33/32.
* Repeat on the fine grid for both profiles with one pulse and N = 16 positive pushes at 1/2, 137/144, 1, 33/32, 17/16 and 2. At 0.988 repeat N = 32 at 33/32. On the wider main grid use w = 0.988 and repeat the single push and N = 16 at 1 and 17/16.
* Stress the prediction at 0.988 by increasing ε to 0.01 for N = 16 at 1 and 17/16 on both grids. Keep the single **weak** pulse calibration, scaled by 100. Test whether a timing rule derived for small disturbances fails even though each push still preserves charge.

## Measurements and decisions

Record charge inside radius 12 and the magnitude of v at the center every 10 time units through time 16,000 after the last push. Include the initial and final charge, accumulated absorption, maximum balance error over samples and kicks and size of the largest charge jump at a kick. Monitor the charge budget, including absorption, to within 10⁻⁷ of launch charge.

For each profile and grid fit a constant and sine and cosine at the predicted σ on the single-push record in [4000, 10000). Check this calibration in [10000, 16000). Use the fitted oscillating part to predict every pulse train in the second interval without further tuning. Compare the observed and predicted series after subtracting their respective means. Divide the root mean square error by the root mean square of a full coherent response N |C| / √2, scaled by the relative push size. This avoids division by a predicted zero. Also report the fitted complex response at σ divided by the coherent prediction, and the total observed variation on that scale.

The primary test is a normalized error below 0.05 in **every** weak inner-charge record, including the single-pulse checks. For N = 16, require observed variation above 0.90 at 1 and 2 and below 0.10 at 1/2, 3/2, 15/16 and 17/16 wherever tested. For alternating signs require above 0.90 at 1/2 and below 0.10 at 1. At 33/32 require variation from 0.55 to 0.72 at N = 16 and below 0.10 at N = 32. Report any misses. Test the same error tolerance on central magnitude and the stronger train separately. A stress-test failure would limit the range of the linear prediction. A fit to one ringing profile does not establish locking between independent clouds.
