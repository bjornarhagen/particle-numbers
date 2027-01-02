# Learn the rule at one fixed time

Experimental · [Three neighbours](RING_PLACED_RULES.md) · [Twelve tables](RING_FIVE_RULES.md) · [Verifier](ring_finite_rules.py) · [Control](ring_finite_rules_check.py)

**No derivative is necessary.** On six sites place three known lights at 0,1,2. Use independent persistent fair signs, unit rates and observe at time 2. Given exact probabilities, two preparations suffice for the deterministic rules and four for stochastic rules. Both counts are minimal among fixed labelled triples at one time under these assumptions. Heading retention p can be unknown but must be positive and common.

## Only the first donor matters

Let B be the chance of weight one with fresh directions at every reaction. For an ordered pair of starting positions i,j, change the rule **only if those two react first**, forcing i to donate. Write Kᵢⱼ for the resulting probability minus B. The first reaction has a label-independent time and pair. The second reaction ends the experiment. Thus for any word the change from B is exactly the sum of Kᵢⱼ times the [donor probability](RING_PLACED_RULES.md) from i to j. This superposition works even if the donor and a fresh heading can point the same way.

By reflection there are three coefficients. The rational enclosures give B ≈ 0.058846532159 and each displayed coefficient within 10⁻¹².

    r = K₀₁ = K₂₁ ≈  0.002010175393
    s = K₁₀ = K₁₂ ≈ −0.000996769340
    v = K₀₂ = K₂₀ ≈ −0.000346907312

## Four readings for a stochastic rule

For IAI, AIA, AII, IAA in that order, subtract B. The four results are the following matrix times (a,b,c,d), the donations for II, AA, IA and AI.

    [ 2v    0    2r   2s  ]
    [ 0     2v   2s   2r  ]
    [ r+s   0    s+v  r+v ]
    [ 0     r+s  r+v  s+v ]

Its determinant is 4(r−s)(r+s−2v)(r+s+v)². All three factors in parentheses exceed 0.0006. Solve for the donations, then p = c+d, f = 1−2a/p, g = 2b/p, q = d/p. Conversely the donations range over a four-dimensional region with interior. A single fixed triple supplies just one linear reading since the probability of weight three is label independent. Three such observations cannot be injective even with other known placements.

## Two readings for deterministic outputs

Use just IAI and IAA. At p = 1 compute the twelve two-component changes from B. At any other p they simply scale by p. Every pair of vectors has a nonzero determinant. With the displayed coefficients the minimum absolute value exceeds 3.29 × 10⁻⁸. Each component is below 0.01 in magnitude with rounding error at most 3 × 10⁻¹², so the determinant error is below 2 × 10⁻¹³. The directions therefore distinguish all twelve laws for p > 0. A single fixed triple misses at least one of II and AA among possible first contacts.

## Finite check

Uniformize at rate six. Each hop and co-located pair has two of twelve integer proposal weights. The remainder holds the state fixed. Sum the eight initial sign patterns. Through 48 proposals use weights 12ʲ/j! and bound the omitted mass before normalization by 12⁴⁹/(49! × (1−12/50)). The verifier encloses the ratios using rational arithmetic. The control reconstructs the matrix from ordered parents, checks its determinant polynomial and repeats the reflected tests.

The determinant establishes uniqueness with exact data. It says little about the number of trials needed. As p tends to zero, all the readings approach B.
