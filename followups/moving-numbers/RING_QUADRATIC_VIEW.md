# A difference that no ordinary Taylor expansion can carry

Experimental · [Ten names](RING_POSITIVE.md) · [Eight readings](RING_EIGHT_READINGS.md) · [Verifier](ring_quadratic_view.py) · [Control](ring_quadratic_view_check.py)

Consider these two random preparations of one particle.

| Preparation | Unit E | Each of six X | Each of two Y | Z |
|---|---:|---:|---:|---:|
| A | 0 | 1/7 | 1/14 | 0 |
| B | 1/42 | 0 | 0 | 41/42 |

**Every linear arithmetic map into ordinary finite Taylor coefficients gives the same answer for these two mixtures.** A three-particle weight experiment can distinguish them. A different six-dimensional arithmetic map can do it too. Keeping the ordinary count as well takes seven dimensions.

An arithmetic map here is real linear, unital and multiplicative on the formal mixture algebra. It reports a mixture's mean coordinates. The distribution of coordinates on individual sampled labels is a different measurement.

## Why more Taylor terms do not help

In the notation of the ten-name construction, A−B = (24/7) P. The four-dimensional space of H contrasts uses the ordinary dot product in two orthogonal zero-sum triples. For any two contrasts v,w,

    vw = ⟨v,w⟩ P,      vP = P² = 0.

Choose orthogonal unit contrasts v,w. They have v²=w²=P and vw=0. Suppose their images in real polynomials truncated above total degree N had a common **nonzero** square. The first nonzero homogeneous parts would have the same degree j, with 2j ≤ N. Their product would also be nonzero in degree 2j because untruncated polynomials have no zero divisors. This contradicts vw=0.

Thus every such reading kills P, for any finite number of variables and any N, including the scalar case. This covers usual total-degree Taylor arithmetic. Other quotient rules, including the one below, can behave differently. No information here is gained by simply asking for more coefficients under the same rule.

## A reading that keeps the difference

Keep the scalar μ, the four H contrasts h and the coefficient t of P, where t = 3d in the original basis. Multiply using

    (a,h,t)(b,g,u) = (ab, ag + bh, au + bt + ⟨h,g⟩).

The last term sends all squared contrast lengths into the same coordinate. This map is fixed for the full family of tables. The two preparations differ by 24/7 in that last coordinate. The verifier checks multiplication directly. Its six entries for h are redundant because each triple sums to zero.

## Why six, and why seven with count?

Any arithmetic map keeping P must be injective on the four contrasts together with P. If h+cP maps to zero, multiply by h. Its image forces ‖h‖² = 0, then c=0. This gives five independent images. The idempotent with μ=1 and all other base and added coordinates zero acts as identity on them. It cannot be in their span since that span consists of nilpotent elements. Six dimensions are necessary and the displayed map attains them.

Those six source directions all have mass zero. If ordinary count must be recoverable too, the mass idempotent contributes one further independent image. Adjoin count as an ordinary scalar component to attain seven.

For comparison the three-site reading [E][R][E] changes by p/42 between the preparations because only B can contain a unit. The weight process can expose structure that a particular family of arithmetic readings must discard.
