# Where does a changing launch first become ambiguous?

Experimental proof with rational bounds · [Mixture model](RING_MIXTURE.md) · [Verifier](ring_threshold.py) · [Control](ring_threshold_check.py)

The two possible labels each give a **set** of weight histograms. Allow the placement error probability to change unobserved between trials with any distribution supported on [0,r]. Keep the five sites, unit rates and mirrored offsets (1,2). For a constant-rate launch within a trial, varying e traces a curve. Mixing trials gives its convex hull. The smallest r at which the two hulls meet is the threshold for exact ambiguity.

| Stopping rate | Guaranteed distinct through r | Identical histograms possible by r |
| ---: | ---: | ---: |
| 1 | 0.481064287517 | 0.481064287518 |
| 1/2 | 0.605274858615 | 0.605274858616 |

The final digits demonstrate the precision of an algebraic calculation. The useful comparison is about **48% versus 61%**. An unknown error varying up to 50% falls between them. Both thresholds depend on the stated apparatus and observation rule.

## What makes this a bound?

A separation at r persists for every smaller upper limit. A collision persists for every larger one. The threshold is attained. In the plane each mixture needs at most three points to describe its histogram. For a finite mixture with more than three points, an affine dependence lets us vary the weights at fixed histogram until a weight reaches zero. Iteration reduces to three. Compactness of the three-point parametrization includes limits of finite mixtures. Taking limits of colliding pairs proves attainment.

**Below.** Use the score T+cZ of the earlier calculation, with c chosen to match the A endpoints at the lower tabulated number. Check that the A score never exceeds this common endpoint by bounding its cubic coefficients. Split the I score polynomial into halves recursively until all coefficients of its excess over that value are strictly positive. The reduced polynomial checks use 20 and 21 pieces respectively.

**Above.** Find an interior error e for I using the derivative of the score as a search aid. Then solve exactly for the weights of three A errors at 0,e,r at the upper tabulated number. The calculation checks all weights are positive and that all three terminal probabilities are equal exactly. Correctness does not depend on locating a true minimum. At the upper endpoints the A weight on the middle error is tiny. Rounding it away would invalidate the exact equality.

**Independent check.** Evaluate the original placement model at four rational points to reconstruct each cubic in s=e/r. Subtract its endpoint value from the A cubic. It factors as s(s−1) times a positive linear function on the interval. For I, write the excess above that same value as f(s)=a+bs+cs²+ds³. Its second derivative is at least 2m where m=min(c,c+3d)>0. At any test point z, minimizing the quadratic tangent bound gives f(s)≥f(z)−f′(z)²/(4m). The program checks strict positivity by rational arithmetic and independently recomputes the mixture at the upper endpoint.

This threshold concerns **uncertainty in a distribution over trials**. The extreme labels of a fixed apparatus with a known placement distribution need not lose their distinction.
