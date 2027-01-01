# Grouping alone at the whole-number setting

Experimental · [Earlier grouping test](GROUPING_MEMORY.md) · [Integer law](INTEGER_MEMORY.md) · [Reachable packets](integer_trees.py) · [Write every result](grouping_writer.py)

**Twelve identical A particles can produce exactly 683 packets of ordinary value 4,096 by changing only the parentheses.** Varying the letters in one fixed left-to-right grouping produced 1,366. The exact factor of two between the counts holds for every positive length.

Let Jₙ=(2ⁿ−(−1)ⁿ)/3 count nonidentities and Pₙ=2Jₙ₋₁ count identities. Both totals are independent of the grouping. Put h=A count minus B count and zₙ=(−1)ⁿ⁺¹ h. The [packet update](HIDDEN_ORDER.md) for h also holds when there are two emitted identities. Since Pⱼ−Jⱼ=(−1)ʲ, splitting a tree at lengths i,j gives

    zᵢ₊ⱼ=zᵢ+αᵢzⱼ,      αᵢ=(−1)ⁱ Pᵢ.

## Exact support

Every fully right-associated string of A has z=1 because α₁=0. Every subset sum 1+Σᵢ αᵢ eᵢ with binary choices eᵢ for 1≤i<n therefore occurs. Split at the largest chosen index i, make the right subtree fully right-associated and recursively implement the smaller choices on the left. If none are chosen, use a fully right-associated word.

Conversely every tree has such an expansion allowing coefficients in [0,1]. Induct on the split. The left terms occupy indices below i. The next coefficient is one. Each remaining term has factor αᵢαₖ with the sign of αᵢ₊ₖ when nonzero and magnitude at most Pᵢ₊ₖ=PᵢPₖ+2JᵢJₖ. Thus no result lies outside the extreme subset sums. All z are odd because Jₙ is odd.

Between the extreme sums every odd integer occurs. After translating by the minimum and dividing by two, the steps are J₁ through Jₙ₋₂. Each is at most one plus the sum of those before it since Σᵣ₌₁ᵏ⁻¹ Jᵣ=(Jₖ₊₁−1)/2 and Jₖ₊₁=2Jₖ+(−1)ᵏ. Thus the two intervals obtained when including or omitting the next step touch or overlap. The total step count in units of two is (Jₙ−1)/2, giving exactly (Jₙ+1)/2 packets, including the trivial n=1 case.

The check builds all reachable packet sets through length thirteen using the original product, then compares with subset sums. A second program constructs 1,371 requested outcomes through length twelve by choosing groupings. Here the storage comes entirely from a controller selecting a tree. In the [associative construction](WHOLE_WORD.md) this method of writing information is impossible.
