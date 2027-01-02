# The same information supports weight predictions and arithmetic

Experimental · [Ten names](RING_POSITIVE.md) · [Eight weight readings](RING_EIGHT_READINGS.md) · [Quadratic reading](RING_QUADRATIC_VIEW.md) · [Verifier](ring_fixed_view.py) · [Control](ring_fixed_view_check.py)

In this family, two different routes to an intermediate number system give **exactly the same answer**.

* Start with observations. Keep everything a weight experiment can reveal about a source of independent particles.
* Start with arithmetic. Keep everything a fixed linear map can preserve while respecting the products of all the candidate tables, without knowing which rule is in use.

Both routes discard precisely the line U. The resulting number has nine real coordinates including the ordinary count. For a single random input of weight one, that coordinate is fixed. The other eight can be recovered from eight controlled weight tests with exact laws.

## One multiplication rule

Use the following coordinates from the ten-name construction.

| Part | Dimensions | Product |
|---|---:|---|
| Mass n | 1 | nm |
| Pair (λ,v) | 2 | (λκ, λw + κv) against (κ,w) |
| Triple (μ,h,t) with four independent entries in h | 6 | (μν, μg + νh, μu + νt + ⟨h,g⟩) against (ν,g,u) |

Here v is the coefficient of V and t is the coefficient of P. The h vectors use two zero-sum triples. Add coordinate by coordinate. The identity has mass, λ and μ equal to one and all other entries zero. All products in the table above are independent of the unknown family parameter.

In the full system the square of V gives the parameter times U. Two different parameters therefore force **any common linear product-preserving map** into any fixed target algebra to send U to zero. Conversely the line through U is an ideal and removing it leaves exactly the displayed operations. Thus every common arithmetic map factors through this one. This argument requires the same map and target rule for every candidate.

Independently, the eight readings plus mass have rank nine with exactly the same kernel. They suffice to predict every weight experiment, since each heading branch is defined on this quotient. The control constructs linear transformations in both directions. In particular one can multiply the intermediate readings first, then predict the tests of the resulting mixture, without learning the hidden parameter.

## Which component gives ordinary numbers?

A real linear unital multiplicative reading must ignore the nilpotent directions v,h,t. The three remaining coordinates multiply component by component. Their three basis idempotents are pairwise orthogonal and sum to one. Exactly one must map to one and the rest to zero. Thus the only real possibilities are mass, λ and μ. The two Y names have λ = −1/12 and μ = −1/35. **Only mass is nonnegative on every prepared name.**

This recovers a single ordinary view under the stated conditions. Pooling adds masses. One particle from every cross-pair multiplies the counts, even on each actual draw. The extra coordinates describe linear mixtures and products in expectation. A finite random outcome need not equal that expectation. The mass rule was built into the mechanics. Its uniqueness here is a consequence of the algebra. This example establishes neither a physical origin for the integers nor a preferred dimension for numbers in general.
