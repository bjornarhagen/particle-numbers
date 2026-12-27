# 106 · Protecting a turn before the field reaches zero

**All 78 saved waves from [72](../72-slips/) carry too little energy to erase their winding on a continuous energy-dissipating restart.** The earlier test protected 46. The 32 additions include every four- and five-turn case. These statements take the saved decimal values as the starting data, with straight-line interpolation.

For [103](../103-neighborhoods/), the [planned test](PLAN.md) cleared **7,486 of 7,488** midpoint restarts under explicit assumptions about the solver summaries. The distinction matters. In 140 launches the computed winding differed between grids. All four outcomes of each such launch passed the restart test. It is possible to protect an answer without knowing whether the original launch should have selected it.

For example, runs 2356, 2358, 2360 and 2362 in [103](../103-neighborhoods/trials.csv) start from the same launch prescription. The coarsest grid gives three turns. The other grids give two. Both counts would be permanent on their respective restarts if the numerical summaries are accurate and the subsequent continuum evolution is continuous with nonincreasing energy.

## Why winding raises the energy barrier

A nonvanishing wave on a ring has an integer winding. Follow the phase around the ring, keeping track of each full turn. A continuous change of the wave preserves the integer until the complex field passes through zero. This is why the [wave experiment in 72](../72-slips/) asked how much energy a zero costs.

There is another obstacle **before** a zero. Imagine that the minimum radius is initially above a positive level r. On the way down to zero it must reach r while the wave still carries all its turns. The phase can turn cheaply near a dim point, but even there the squared radius still costs at least r² per unit of squared phase gradient in twice the energy.

[The plan](PLAN.md) gives the formulas. Write the field as ρ exp(iθ) and orient it so the phase advances by 2πm in one circuit. At the first crossing of r the gradient of the phase contributes

    ρ² θₓ²/2 = (ρθₓ − j/ρ)²/2 + j θₓ − j²/(2ρ²).

This works for any constant j. Choose j = ν(1−ν²) and r = √2 ν so that the last term combines with the potential plus a constant to give a nonnegative function F over the entire ring. The middle term integrates exactly to 2πmj. These two facts let us count the phase and the changing radius together.

If the field stays small everywhere, the potential alone gives the first bound A. Otherwise the radius has to travel from r to R and back. Each trip costs at least the integral of √(2F) from r to R. This holds even if the radius reverses direction many times. The substitution z = √(ρ²−r²) makes the integrand

    [Q − z² − Qr²/(z²+r²)] / √2,     Q = 1−ν².

Its integral gives the second bound B. We must allow the cheaper of the two routes. The only properties of the subsequent evolution used here are spatial H¹ regularity, continuity in space and time, and nonincreasing energy. The proof addresses an evolution restarted from specified data. It leaves open the exact continuum outcome from the original smooth launch.

## The 78 saved fields

The new threshold for five turns is above 2.4980. The largest energy in those 14 fields was below 1.9662. Their smallest radius exceeded .9881, well above the required .1562. This check includes every point along each edge.

| Absolute turns | Fields | Highest energy | New threshold | Protected by 72 | Protected here |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 14 | .00506 | .93741 | 14 | 14 |
| 1 | 10 | .08676 | .95679 | 10 | 10 |
| 2 | 10 | .32264 | 1.11179 | 10 | 10 |
| 3 | 12 | .72023 | 1.42121 | 12 | 12 |
| 4 | 18 | 1.27285 | 1.88389 | 0 | 18 |
| 5 | 14 | 1.96616 | 2.49804 | 0 | 14 |

Table values are rounded. Optimizing the zero-turn bound alone still gave 46 successes. The improvement comes from the phase term. For the separate midpoint calculation we reconstructed the preceding layer from the stored values and the update formula of 72. Both upper estimates exceeded the actual integrated midpoint energy on all 78 fields. Both protected all 78.

## Transfer from the solver summaries

The planned midpoint criterion cleared the 80% target. It added **512 nonzero records** to the 6,974 that passed the optimized radial test. The planned minimum was twelve. All 3,252 successes among 3,254 nonzero records require the same assumptions about the summary readings. The 4,234 zero-turn records all passed. These counts include repeated masks and symmetry controls.

| Grid or group in 103 | Runs | Radial | Winding, weaker estimate | Winding, planned estimate |
| --- | ---: | ---: | ---: | ---: |
| Width 16 | 3,744 | 3,368 | 3,189 | 3,742 |
| Width 8 | 3,744 | 3,606 | 3,419 | 3,744 |
| Coarse | 1,248 | 1,159 | 1,051 | 1,246 |
| Middle | 1,248 | 1,163 | 1,078 | 1,248 |
| Finest | 1,248 | 1,163 | 1,079 | 1,248 |
| Shorter time step | 1,248 | 1,163 | 1,244 | 1,248 |
| Reflection | 1,248 | 1,163 | 1,078 | 1,248 |
| Negated launch | 1,248 | 1,163 | 1,078 | 1,248 |
| Middle, nonzero only | 539 | 454 | 369 | 539 |

The groups overlap. By absolute winding the planned counts were 4,234/4,234 for zero, 1,495/1,495 for one, 568/568 for two, 452/452 for three, 338/338 for four, 245/245 for five, 144/144 for six and 10/12 for eight. No record had seven turns.

## How to check the numerical inputs

For [72](../72-slips/final.csv), take the stored decimal values as the displacement and velocity at the vertices. Join consecutive vertices by straight lines. The potential is then a polynomial of degree at most four along each edge. The driver integrates its coefficients exactly. The checker uses an independent exact quadrature at the two endpoints, the midpoint and the quarter points. It counts crossings of a different ray for winding and checks the closest point on every chord. The threshold uses a rational lower estimate. The checker verifies the bound on π with alternating series and checks the bracket for every square root. CSV columns show rounded values for reading. Decisions for these restarts use exact rational comparisons.

For [103](../103-neighborhoods/) we have two summary readings from the solver. The first is the smallest late spatial chord. The second is the energy H in the last half-step ledger. The [midpoint estimate](PLAN.md#two-kinds-of-input) uses both. This restart begins halfway between the last two displacement layers with the velocity given by their difference divided by the time step. The chord bound keeps the final layer and the midpoint in the same winding sector during straight interpolation. This test depends on the reported winding, an upper bound on H and a lower bound on the chord minimum.

Two identities explain why the estimate works. For the last two adjacent time layers b,u,

    (1−|b|²)(1−|u|²) = |1−conj(b)u|² − |u−b|².

Thus the product in H is a nonnegative term minus a known multiple of squared velocity. At the midpoint w = (u+b)/2 we have

    1−|w|² = 1−Re(conj(b)u) − |u−b|²/4.

Squaring this identity bounds the potential error using |1−conj(b)u| ≤ 2√(H/h) and the bound on |u−b| from the plan. Between adjacent spatial samples the potential exceeds linear interpolation of its endpoint values by at most half the squared chord length times s(1−s) at fraction s along the edge. This follows from convexity after adding |w|²/2 to the potential. Integrating gives the term h²G(w)/12. Finally, integrating the squared linear velocity exactly subtracts h²G(v)/12 from the trapezoid estimate for kinetic energy. At the step ratios used here this covers the negative velocity-gradient term d²G(v)/8 in the ledger.

### The two failures and a later refinement

The two failures were runs 3748 and 3749. Both were coarse grids on length 576 with eight turns. Their planned upper estimates of 2.903 and 2.906 were above the threshold of 2.867. We left these failures in the score.

After inspecting them we tightened the estimate. The previous argument separately maximized the potential error and velocity. These quantities share the energy budget. With δ = |u−b|, the excess of the nodal potential over P is at most

    h Σ (|1−conj(b)u| δ²/8 + δ⁴/64)
    ≤ d D √(P K(v))/4 + d² D² K(v)/64.

This follows from Cauchy–Schwarz and δ ≤ D. Here D bounds the displacement in a single step, unrelated to slot width. Put x = aK(v)/2, y = P and z = G(w)/2, so x + y + z ≤ H. Using the same interpolation estimates, the excess of restart energy over H is bounded by

    α x + β √(xy) + η z,
    α = d²(1/2+D²/32)/a,   β = d D √(2/a)/4,   η = h²/6.

For both runs h = .125, d = .1 and a = .355. Including the allowance, H < 2.690, D < 1.102, the chord minimum exceeds .981 and r < .116. Thus the midpoint clears r. We have α < .0152, β < .0655 and η < .0027. Using 2√(xy) ≤ x+y, the total energy is less than 1.049 H < 2.822, below the threshold. This retrospective inequality covers both remaining cases under the same assumptions. It has not been tested prospectively.

The assumptions on 103 are that the saved winding is correct, H is at most the reported half-step energy plus 10⁻⁶, and the terminal minimum chord is at least the reported late minimum minus 10⁻⁶. These allowances were chosen as sensitivity checks. The summary records alone cannot establish a rigorous error bound on the floating-point computation.

## Attempts to break the argument

* **A field reaching the critical radius.** All 45 test profiles in [controls.csv](controls.csv) cost at least the stated thresholds. For five turns on length 256 the threshold was 2.49804 and a profile reaching r cost 2.51188. This bounds how much higher a general estimate for that crossing could go. We used a phase gradient proportional to ρ⁻² to minimize the phase energy for each radius profile.
* **Remove the initial radius condition.** For five turns, start with a short plateau at radius .01. Its energy was 1.24234, below 2.49804. The [planned path](PLAN.md#tests) contracts the five loops on that plateau through zero at λ = .5 with energy 1.16833 and ends at zero turns with energy 1.14365. For 0 ≤ λ ≤ .5 the potential derivative is at most .000051 and the gradient energy derivative is below −.0986. Both decrease thereafter. This is a path of static fields, each evaluated with zero kinetic energy. It shows that an energy-only argument without the radius condition fails. The path is not asserted to solve the wave equation.
* **Use too large a time step.** An alternating velocity gives midpoint energy 2.66667. The planned upper estimate at d/h = .8 is 2.95856. Extending it to .9 would give 1.59635, below the true energy. This violates the required (d/h)² ≤ 2/3. The weaker estimate still holds.

Run `python run.py 106` to regenerate the tables or `python -B experiments/106-barriers/check.py --details` to audit them. [records.csv](records.csv) uses the original study and run IDs. Its H and edge columns include the sensitivity allowance. The pass columns use the planned bounds. Only the 72 rows have full decimal input fields for the direct and reconstructed midpoint checks.
