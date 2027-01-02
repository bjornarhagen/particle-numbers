# Every output can occur and the weight still hides the product

Experimental · [Five-type starting point](RING_HIDDEN_FAMILY.md) · [Observation rule](RING_FOUR_SIGNATURES.md) · [Verifier](ring_positive.py) · [Control](ring_positive_check.py)

**Zero probabilities are avoidable.** Here are two genuinely different associative, commutative random multiplication rules on ten named kinds of one. For any two nonunit inputs, every one of the ten names can be the output. The smallest such probability is 13/2520. The unit still acts exactly as an identity. Even with controlled inputs, the two rules give the same law of the entire weight history for every finite launch.

For example, prepare Y₊ and Y₋. The probability that the output is the first positive X is 54/1225 in one rule and 2663/88200 in the other. Counting the products gives one in both. Even tracking every subsequent change in the count misses the difference. A measurement of the output name would separate them.

## Constructing the ten names

Use a four-dimensional real algebra with coordinates (mass, λ, μ, d) and product

    (mm′, λλ′, μμ′, μd′ + μ′d).

Take these four independent vectors.

    E = (1, 1, 1, 0)            X = (1, 1/24, 0, 1)
    Y = (1, −1/12, −1/35, −12/35)
    Z = (1, 0, −1/35, −12/35)

Add directions U, V and Hₛᵢ for signs s = ± and indices i = 1,2,3. For each sign the three H sum to zero, with no other dependence. A base vector scales U and V by its λ and scales H by its μ. The only nonzero products among added directions are

    V² = w U
    Hₛᵢ Hₜⱼ = [s=t] ([i=j]−1/3) P,     P = (0,0,0,1/3).

Here brackets are indicators. These formulas respect both zero sums. Each product lands in a direction scaled by the required character, and every product of three added directions vanishes. This gives associativity, checked again in all table coordinates. Use w = 0 or 1/12. The actual basis of named inputs is

    E, six Xₛᵢ = X + s U + Hₛᵢ, two Yₜ = Y + t V, Z.

The means recover X and Y. Differences recover U, V and the four independent H directions. All ten names have mass one, so outputs sum to one. The verifier expands all products and checks positivity exactly at both endpoints. Each entry is affine in w, hence the whole interval works. These rational constants are construction choices.

## What survives a sequence of mergers?

Let Dᵢⱼ be the probability of output i on inputs i,j, halved when i=j. For retention p the unnormalized output vectors for a first-parent heading, second-parent heading and fresh heading are

    F₁(i,j) = p Dᵢⱼ eᵢ,    F₂(i,j) = p Dⱼᵢ eⱼ,    F₀(i,j) = Tᵢⱼ − F₁ − F₂.

Extend each operation bilinearly. The six X names have identical D rows and identical D columns. The varying Y products change only by multiples of U. All D entries stay fixed. The signed line J spanned by U is an ideal for the product and for both donation operations. Indeed, U is half the difference of the two sign-group means. Inserting U on the donating side multiplies it by a common scalar, and on the other side gives zero. The fresh branch therefore preserves J too.

Discard just J. The three operations on the remaining space are identical for all w. Fix an order of encounters, hops and heading branches. The surviving particles descend from disjoint merger trees. Their unnormalized label vectors are built by these same operations, starting with the prepared names. Motion, fresh signs and clocks use no further label information. Every branch probability is obtained by taking masses, which vanish on J. Summing over branches proves the claim for the full weight process. The control checks both input orders and each branch at p = 1. Linearity gives the other retention probabilities.

Grouping all X names together would lose too much. Two identical X names and two distinct X names in the same sign group give different total probabilities of an X output. The signed difference is essential to this proof.

## More than a change of names

All nilpotent elements must have zero mass, λ and μ since those are real multiplicative readings. Conversely every element with those three coordinates zero has cube zero. The span of products of two such elements is the line through P at w = 0 and the plane through P and U otherwise. That dimension is invariant under algebra isomorphism. The endpoints are therefore different even under an invertible linear change of coordinates.

This is an existence result for the specified observation and preparation rules. It gives no preference for ten dimensions in nature and no universal lower bound of ten.
