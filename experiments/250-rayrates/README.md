# 250 · When the crossing moves, so does the incoming wave

Increasing the first sine amplitude slightly makes the wave reach zero earlier. The crossing time changes at a rate between **−2.21144841150 and −2.21144841148** per unit amplitude at the [156 launch](../156-persist/). The crossing stays at x=0 by symmetry. The wave reaching it travels along different paths when its time changes. Ignoring that movement gives even the wrong sign for two of the integral derivatives.

We use the [232 family](../232-subsequences/PLAN.md#background-and-claims) with initial field 1 and velocity i[(2+c) sin(x/4)+sin(x/2)]. A dot means the derivative at c=0. [249](../249-calibrated/) identified a sufficient condition on the rate of change of the ordinary high-frequency cost. This study certifies the scalar inputs to that condition. The norm of the response to general initial velocities and its derivative still need separate bounds.

## Why the change in time matters

The crossing time T lies between 4.87070844909330 and 4.87070844909332. At the crossing, the real field is falling at a rate near −.37731. The effect of increasing c at that fixed time is near −.83441. Requiring the field to be zero at the new crossing gives Ṫ as the negative ratio of the latter to the former.

Now consider P, the integral of −2 Re(u) Im(u) on the incoming path x=T−t. The integrand vanishes at the endpoint. The derivative still has two contributions, from changing the field at fixed coordinates and from moving the whole path. The first is about +.88732. The second is Ṫ Z/2, about −2.155, where Z measures a spatial derivative on this path. This explains the sign reversal. The same shift changes the sign of the derivative of M, the integral of the damped real field.

| Rate, approximately | Follow the event and path | Hold only the path fixed in the integrals | Set Ṫ to zero throughout |
|---|---:|---:|---:|
| Ṗ | −1.26767 | +.88732 | +.88732 |
| Ṁ | +.38959 | −.73391 | −.73391 |
| K̇ | +3.42711 | +5.17772 | +13.08473 |
| Ġ | +18.57086 | +23.52723 | +26.23453 |

Here K sets the numerator of the peak cost. G is the leading ratio of the two frequency responses in [230](../230-resonance/). The [full enclosures](bounds.csv) give K between 5.3106840214 and 5.3106840215, G between −7.029349626 and −7.029349625 and the next coefficient Δ between 6.582233638 and 6.582233640. Both incomplete calculations miss the correct Ġ by more than 25%. The [controls](controls.csv) also check the signed shift identity and the relation between K and the first coefficient b₁. All forecasts passed.

## What was checked

The [proof](PLAN.md) propagates the errors of the field and its amplitude derivative for [78 steps](steps250.csv). It then bounds the crossing time and differentiates the integrals along the moving path. The [936 records](rays.csv) give cumulative bounds for twelve quantities. The last step allows the true endpoint on either side of the nominal one. Integer endpoints headed lo80 and hi80 use units of 2⁻⁸⁰.

Both implementations use the verified residual integrals from [156](../156-persist/) and [189](../189-perturb/) and the single crossing proved in [183](../183-slips/). The independent check recomputes the derivative and integration bounds, including polynomial tails. It relies on the earlier replays for the input residuals. With those inputs available, use `python run.py 250` and `python -B experiments/250-rayrates/check.py --details`.
