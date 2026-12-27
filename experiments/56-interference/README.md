# 56 · What remains when opposite packets cancel?

**At overlap the weakest pair had 99.996% of its energy in motion.** Its displacement from the resting field fell to 0.25% of its initial size. Twelve time units later two pulses were visible again, with the positive displacement now on the right and the negative one on the left. An almost quiet snapshot hid the velocity needed to carry the waves onward.

The largest pair behaved differently. At the nominal overlap time, the field length at the center had fallen from 1 to 0.779. After the encounter, the whole velocity profile differed from the free prediction by 83% of the initial velocity scale. A single pulse of the same size passed the identical travel test within 0.032%.

## What cancels?

The field u is a two-component arrow written as a complex number. It rests at u = 1. We use the preferred-circle equation of [02](../02-box/) in one spatial dimension with damping off.

```text
uₜₜ − uₓₓ = (1 − |u|²)u
f(x) = cos⁸(πx/12) inside |x| < 6, zero outside
L = f(x + 12 − t)      R = f(x − 12 + t)
θ = A(L − R)           u_free = exp(iθ)
```

The displacements are opposite **angles**. We initialize u and uₜ from this formula at time zero. The packets are then disjoint. Either one by itself is an exact traveling solution for any amplitude A. Its length stays 1, and a function of x − t or x + t has equal second derivatives in space and time.

Adding the two phases predicts a striking result at t = 12. The angle is zero everywhere. Its velocity is −2Af′(x), because the two packets travel in opposite directions. The speed norm is √2 times its initial value. At x = 0 even that velocity vanishes because the pulse is symmetric. A single sensor there misses the motion on either side.

We tested that prediction by evolving both components of u. For A = 0.025 at x = 1.375 and time 12, the imaginary displacement was −0.000005 and its velocity was +0.0232. At time 24 the imaginary displacements at x = −12 and +12 were −0.02499 and +0.02499. These are local measurements of field components. There are no spatial vortices in this test.

## How much did the packets change?

All entries are errors relative to free travel on the finest grid. We take the spatial L² norm of the difference across the whole line. The field column divides by the initial norm of θ and the velocity column by that of θₜ. At t = 12 the field error measures the remaining displacement from u = 1.

| A in radians | Field at 12 | Velocity at 12 | Field at 24 | Velocity at 24 |
| ---: | ---: | ---: | ---: | ---: |
| 0.025 | 0.25% | 2.32% | 1.46% | 2.43% |
| 0.05 | 0.49% | 4.65% | 2.92% | 4.86% |
| 0.10 | 1.00% | 9.29% | 5.86% | 9.68% |
| 0.20 | 2.10% | 18.50% | 11.84% | 19.10% |
| 0.40 | 5.00% | 36.30% | 24.22% | 36.40% |
| 0.80 | 16.33% | 64.40% | 41.97% | 83.32% |

At the weakest launch the speed norm at overlap reached 1.41417 times the initial value. The strongest case shows why that ratio alone is insufficient. At time 24 its speed norm was within 0.51% of the initial value even though the velocity profile had changed substantially.

## Why the small leftover is predictable

Write u = (1 + s) exp(iα), where s is the signed change in length. The real part of the equation after removing the rotation gives

```text
sₜₜ − sₓₓ + 2s = (1 + s)(αₜ² − αₓ²) − 3s² − s³.
```

At first order α = θ. Each packet separately gives αₜ² = αₓ². During overlap the cross terms add, driving a length change s ≈ A²ρ. The leading equation is

```text
ρₜₜ − ρₓₓ + 2ρ = 4 f′(x + 12 − t) f′(x − 12 + t).
```

The right side vanishes outside times 6 through 18. The disturbance it creates can keep traveling afterward. The [independent check](check.py) computes the response starting at rest. Each spatial Fourier mode k is a forced oscillator with angular frequency √(2 + k²). We integrate its sine response in time and compare the signed length profile, without fitting a coefficient.

| Time | Measured power of A in the length change | Profile error at A = 0.025 |
| ---: | ---: | ---: |
| 12 | 2.0055 | 0.132% |
| 24 | 1.9961 | 0.042% |

The power comes from a log–log fit of the norm of s over the three smallest amplitudes. The error divides the norm of s − A²ρ by that of A²ρ on the shared grid. At overlap it fell from 2.38% to 0.668%, 0.238% and 0.132% as we refined the mesh. Only the coarsest grid missed the 2% tolerance specified for the finest.

## Checks and limits

All [planned tests](PLAN.md) passed on the designated grid. We used spacings 1/8 through 1/64 and time step half the spacing. The stencil can reach at most |x| = 66 by time 24, short of the boundaries at ±72. The largest errors of the linear scalar and single nonlinear controls fell by factors of about four on the last refinement. The largest relative energy drift sampled on the finest mesh was below 0.0013%. These tests cover one pulse shape and one encounter. The quadratic prediction applies to weak pulses.

Run `python run.py 56` to regenerate the [whole-line measurements](history.csv) and [field and velocity profiles](summary.csv) at times 12 and 24. The profiles use spacing 1/8 from −20 to 20. In the scalar control we store 1 + iθ. Its potential energy is zero. For the nonlinear runs the potential density is (1 − |u|²)²/4. The [driver](interference.py) uses velocity Verlet. The checker independently replays all 32 runs with a three-layer recurrence and verifies the stored measurements and the Fourier prediction.
