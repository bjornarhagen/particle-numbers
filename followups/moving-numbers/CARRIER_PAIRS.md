# Reading the same product without knowing which carrier arrived

Experimental · [Kernel formula](RELATIVE_SERIES.md) · [Linear tests](carrier_pairs.py) · [Level checks](level_selector.py) · [Example](MEDIAN.md)

**A nonlinear reader working across many possible carriers exists exactly when each pair can use a common linear reader with a uniform gain bound.** Each pair can have its own linear rule. A single common linear rule for all the carriers is a stronger requirement.

This statement concerns the normalized mixed velocity V=R/λ, the entire profile or a fixed bounded linear measurement of it, and all smooth signed inputs. We want D₀, the product of the two signed areas. The carrier is unknown to the reader. All candidates use the same coupling, slots, clock and measurement. Stability now means the stronger pairwise condition that any two records differing by at most η in norm must have answers within Lη.

## Why pairs suffice

For each carrier f, write K_f(d) for the measured response to a unit point of separation d, using the [mixed formula](RELATIVE_SERIES.md) divided by λ. It is analytic as a function of d in the observation norm. A common linear rule for two carriers f and g is a bounded linear functional A taking both K_f(d) and K_g(d) to one for every d. Include pairs of a carrier with itself.

Suppose a single decoder has Lipschitz constant L. For each of two records use smooth pulses tending to a central unit mass in the first slot and a finite signed combination of points strictly inside the other slot. By taking limits, for every finite combination of kernels for f and g with d in (3/2,5/2), the absolute sum of its coefficients is at most L times the norm of the combination. Indeed compare the f record with the negative of the g record. Each approximating pair can be scaled down together to meet any amplitude and slope constraints, then the common factor cancels.

The sum of coefficients thus defines a bounded functional on the span of both kernel families. Extend by Hahn–Banach to get A. Analyticity gives the equality for all d. Conversely, common linear rules of norm at most L on each pair imply that all realizable records have unambiguous answers satisfying the Lipschitz inequality. A real-valued Lipschitz function on this union extends to all records by taking the infimum of answer(y)+L‖x−y‖ over realizable y. This is the [McShane extension formula](https://mathworld.wolfram.com/LipschitzExtensionProblem.html). It proves existence and may be computationally expensive.

Testing pairs has a precedent in [sampling on unions of subspaces](https://www.pure.ed.ac.uk/ws/files/17821362/BDIT07.pdf) by Blumensath and Davies. We only ask for a scalar and use the structure of the wave kernel. The sampling theorem in that paper does not give the proposed receiver.

## A finite test at point sensors

Let fᵢ,Fᵢ be the carrier and its primitive at each point, and wᵢ the common weights. Equating coefficients in d gives the following tests for each candidate separately.

* On Fᵢ=0, the sum of wᵢ fᵢ must equal one.
* Within each nonzero level |Fᵢ|=r, the sum of wᵢ fᵢ and the sum of wᵢ sign(Fᵢ) must both vanish.

The even equations are Σ wᵢ fᵢ Fᵢ^(2j)=0 for j≥1, with constant equation Σ wᵢ fᵢ=1. Polynomial interpolation in Fᵢ² selects each level. The odd equations start with Fᵢ³ and then use successive powers of Fᵢ². They give the second cancellation within each nonzero level. These conditions are also sufficient by the series.

An unknown positive rescaling of the same nonzero carrier by a factor other than one fails even with the entire profile. Analyticity would force A(f)=1 and A(af)=1 for that pair. The physical input has an unknown gain that cannot be removed by a universally Lipschitz observation. This does not rule out exact noiseless identification on a restricted family.
