# Four equal pulses and progressively shorter gaps

Experimental · [Why three points fail](SENSOR_RANK.md) · [Four points](four.py) · [Window and error check](four_check.py) · [Sender convention](TRIPLES.md)

**Four sensors suffice for the same three integer answers.** Instead of trying to resolve all five shapes in the small signal, choose a carrier that makes two unwanted shapes redundant at the measurement locations. Every sensor may average over a whole interval. This design uses a common window shape. The [five-point design](FLAT_ERROR.md) allows independent offsets.

## Why the gaps are in the ratios 1, 1/2, 1/3

Set r=1/28. Make four identical symmetric bumps centered at s equal to 3r, 15r, 21r and 25r. Each rises from 0 to 1 over distance r with the smooth step 3t²−2t³ for 0≤t≤1, stays level for 2r and falls symmetrically over r. Elsewhere the carrier f is zero. Each bump has area μ=3r. The new carrier has integrated square 4r(2+26/35)=96/245. Compare 128/315 for the original carrier. This counts initial energy in this component only.

Use F and J for the first two integrals from zero as in the [response calculation](MOMENTS.md). At center i the samples of F are Xᵢ=(i−1/2)μ. Reflection in the midpoint of each gap pairs values of F adding to 2iμ between centers i and i+1. Thus the increase in J is iμ times the center spacing. To make the increases in J equal, take spacing L/i. We chose L=3/7 so the bumps fit. Only the ratios are forced by this design.

At the centers Jᵢ=β+LXᵢ with β=−337/15680. In fact J at the first center is 23r²/20 by integrating the rise and the first half of the level interval. If every sample lies at a common distance u from its center, |u|≤r, the five shapes are

    f = 1,    F = Xᵢ+u,    J = β+LXᵢ+Xᵢu+u²/2,
    f F² = (Xᵢ+u)²,          F³ = (Xᵢ+u)³.

Therefore the retained signal through fourth order is a single cubic in X sampled at four distinct values. Four measurements determine its coefficients. The characteristic variable is s=2−x at read time t=2.

## A receiver that can have width

Use the constant, cubic and quadratic interpolation coefficients for w₀,w₄,w₃ in the [five-point reading formulas](TRIPLES.md). This is another fixed linear combination of final velocities followed by rounding. Keep the same two independently encoded multipliers.

Give all four sensors the same nonnegative normalized distribution of offsets u, supported on [−r,r]. The cubic coefficient is unchanged under any common translation or their average. The coefficient of X² gains three times the mean offset times the cubic coefficient. Thus when the mean is zero, the two high coefficients are unchanged through order four. This includes a uniform aperture of full width 1/14 and asymmetric averages with zero mean. For nonzero mean the unscaled D₂ is replaced by D₂−mean(u)D₁. A known mean allows a fixed linear correction.

In this proof the distribution describes a spatial average in a single reading. An ensemble average over many trials would require additional preparations.

## Finite error check

Let ε=1/(2048N). Require |mean(u)|≤1/(2500N²) and additional absolute velocity errors per sensor at most 10⁻²⁵/N⁶. Before rounding, every answer differs from its integer target by less than 0.44. This conservative result uses the exact plateau shape and specified launch and measurement times.

1. At the virtual intercept X=0 the absolute values of F and J in the displayed identities are below one. The fourth-order coefficient W there is bounded by 2/1536+2/128+2/512+4.5/512+3/1536 < 1/16 since all multiplier magnitudes are below one and the slot separation is at most three. The largest contribution through the constant reading is below 385 × 900 N² ε²/16.
2. For any higher terms use the actual measurement intervals. The [uniform carrier bound](FLAT_ERROR.md) gives remainder below 2.6 × 10⁻⁵ ε⁶ there. The absolute row sums are below 3.3 × 10¹⁰ N²/ε⁴. After removing this dependence, the maximum follows from convexity in ε² and checking the two endpoints. The scaled remainder contributes less than 0.205.
3. The sender moments give |D₁| divided by the square of the area unit at most (2+2/14)N². The mean shift changes the third reading by at most 420 N² |mean(u)|, hence at most 0.168.
4. The extra sample errors contribute less than 0.059. The direct rational check adds the four quantities before rounding.

The carrier and spatial averaging assumptions are substantial. Matching just the mean of four different window shapes does not ensure agreement of the lower coefficients. This design improves one kind of spatial tolerance. Its sufficient velocity tolerance is severe.
