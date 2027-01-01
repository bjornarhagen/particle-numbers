# A moving zero that gets hard to see

Experimental · [Stability test](STABLE_CHOICE.md) · [Exact bounds](quiet_views.py) · [Moment checks](quiet_views_check.py)

**Nine signed copies of one smooth pulse suffice to illustrate the stability problem.** Their net area is zero. For ε=1/2 the exponential perspective with weight exp(x) has a reading above 9 × 10⁻¹³. The complete normalized mixed velocity has magnitude below 1.41 × 10⁻²⁴ everywhere for any carrier bounded by one. The ratio exceeds 600 billion. Both quantities are small. The ratio matters when the reader must work for inputs of every size.

## Preparation

Use the two local coordinates of the [stable arithmetic test](STABLE_CHOICE.md). Let g and b be any nonnegative even smooth bumps of integral one supported strictly within [−1/8,1/8]. Put the first sender at the origin of its own slot using g. For an integer n≥1 set l=1/(2n). Form the second sender from n+1 copies of b centered at (j−n/2)l for j=0,…,n with weights

    (−1)^(n−j) binom(n,j) / 2ⁿ.

This is an ordinary finite difference. The absolute weights sum to one, so the amplitude and slope are bounded by the same constants for every n. To fit a smaller experimental envelope multiply both pulses by fixed small positive constants. Both the desired answer and the mixed response scale by their product.

The signed sum is zero. For weight exp(cx), with real c≠0, the absolute product of the two readings is at least

    |sinh(cl/2)|ⁿ ≥ |c|ⁿ Lₙ,    Lₙ=(l/2)ⁿ.

The two smooth envelopes each contribute a factor of at least one by evenness. The binomial theorem gives the remaining factor.

## What reaches the sensor

Use V=R/λ from the [mixed formula](RELATIVE_SERIES.md) and δ=ε/4. For the divided moments of the actual separation d=2+x+u,

    Dₖ=0 for k<n,    Dₙ=Lₙ,    |Dₙ₊ⱼ|≤Lₙ 3ʲ/j!.

Indeed, an nth forward difference is an integral of the nth derivative over a cube of side l. Apply this identity to dᵏ/k! before averaging against g and b. Throughout the integrations d lies in [1,3]. This proves the displayed inequalities including the normalization 2⁻ⁿ.

For |f|≤1 the shape multiplying Dₖ in V has magnitude at most δᵏ/k! for both parities. Thus

    ‖V‖∞ ≤ Lₙ δⁿ/n! × 1/(1−3δ/(n+1)).

The ratio test compares each term to the previous one. The first coarse bound in the code used only the vanishing moments and unit absolute mass. At n=8 that gave a ratio bound of just 3.76 and failed to demonstrate even a thousandfold gap. Retaining the size of the finite differences gives the much larger certified ratio above.

## A noise exponent

Suppose the error from silence were bounded by C ‖V‖∞^β on this family for some fixed C. The logarithm of the lower bound on the desired answer is −n log n+O(n). The logarithm of the upper bound on the signal is −2n log n+O(n) by the factorial estimate. Therefore every β>1/2 fails for each fixed c≠0. A fixed common rescaling of both launch envelopes changes neither conclusion.

This excludes any better uniform power law for exact recovery near silence. It leaves open what can be done with a known finite alphabet or restricted pulse shapes. The [approximation calculation](VIEW_RATE.md) tests how closely a measurement can approach the exponent.
