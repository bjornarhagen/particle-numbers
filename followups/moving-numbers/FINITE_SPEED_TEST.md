# A finite contradiction for any single direct mean

Experimental · [Speed model](SPEED_LIMIT.md) · [54 packets](finite_speed_test.py) · [Rank certificate](speed_rank.py) · [Stable alternative](SPEED_READER.md)

**A fixed average of any real function F(u,v) misses at least one of 54 small requests by 19/56 or more.** This includes discontinuous functions and arbitrarily large values. The problem is insufficient flexibility of a single average. Multiple observations or a different prepared stock can change it.

## One finite table

Use the [three-position stock](ONE_STOCK.md), independent equal heights Y=±1, u=X+a(1+δY) and v=Y+bu. The reader must give b itself. The [exact table](finite_speed_test.py) uses |a|≤3/4, |b|≤4 and δ=±1. Give each request its listed signed weight. Each cloud consists of eight equally weighted points counting multiplicity. Every one of the 66 distinct locations in the entire table occurs with net weight zero. Hence the weighted sum of the actual readings is zero for **every** F. The desired readings have weighted sum 152 and the absolute weights sum to 448. The triangle inequality gives 152/448=19/56. This lower bound need not be optimal on those requests.

## Can the speed discrepancy be arbitrarily small?

Yes, at the price of larger translations and precise strengths. The next finite argument sharpens the [continuous tail proof](SPEED_LIMIT.md). It gives impossibility of exact readings without asserting the same error bound.

Take a positive integer L and xₙ=L+n/2 for n=0,…,7. For each b in an open test interval write Uₙ=F(xₙ,1+bxₙ), Vₙ=F(xₙ,−1+bxₙ), S=(U+V)/2 and D=(U−V)/2. Define the five-row averaging map

    (Cw)ᵢ = (2wᵢ₋₁+wᵢ+wᵢ₊₂)/4,     i=1,…,5.

We can shift the top and bottom layers to xᵢ and xⱼ independently using a=(xᵢ+xⱼ)/2 and δ=(xᵢ−xⱼ)/(xᵢ+xⱼ). Thus |δ|≤1/L. Equal choices give CS=b in every row, and all pair choices force CD constant across rows. Every solution of Cw=0 is a combination of the three columns W generated from the identity in the first three rows by wₙ₊₃=−2wₙ−wₙ₊₁. Therefore write

    Sₙ = b + Wₙ s,      Dₙ = d₀ + Wₙ d,

where s,d are triples of functions of b and Wₙ is row n. Pick a common positive rational step Δ with kₙ=2/(xₙΔ) integral. Let T shift b by Δ and Pₖ=1+T+…+Tᵏ⁻¹. Identical observed points give Uₙ(b)=Vₙ(b+2/xₙ). Substitution yields

    (1+T^kₙ)(d₀+Wₙd) − P_kₙ Wₙ (T−1)s = 2/xₙ.

There are eight equations in seven unknown functions d₀, d and (T−1)s. Append the right side as the eighth column. Evaluating the polynomial matrix at T=1, multiplying each row by xₙ/2 and rescaling the three columns for s gives rows

    [ xₙ, xₙ Wₙ, Wₙ, 1 ].

The determinant is −3584 by [rational elimination](speed_rank.py). It is independent of L since subtracting L times the corresponding unscaled columns eliminates L. In particular it is nonzero.

Multiply each equation by the signed minor obtained by deleting its row from the seven coefficient columns and sum. The unknowns cancel because shifts commute. On the right, shifts act on constants, giving the nonzero determinant before rescaling at T=1. This is impossible. All evaluations use shifts spanning at most Σ 2/xₙ <16/L. For any open b interval and any positive speed tolerance, choosing L large enough fits both. The equations and minors require only finitely many b settings. At L=100 one common step is about 10⁻¹⁵. Exact impossibility over such a set is different from a practical noise margin.
