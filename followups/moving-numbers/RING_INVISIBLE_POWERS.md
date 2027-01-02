# What arithmetic can be hidden from a weight experiment?

Experimental proof · [Observation theorem](RING_OBSERVABLE_IDEAL.md) · [Comparing tables](RING_TABLE_EQUIVALENCE.md) · [Verifier](ring_invisible_powers.py) · [Control](ring_invisible_powers_check.py)

**Every invisible difference eventually multiplies to zero.** Consequently, identical weight laws cannot hide a difference in any linear scalar reading that respects products, even a signed or complex one.

We use a finite associative commutative stochastic table with identity E, the specified matching rule, positive retention and rates, independent fair headings, controlled stacks on arbitrarily large rings and exact laws. Here zero means the zero **signed vector**. The two probability mixtures need never become equal when each is separately raised to powers.

## The general argument permits zero probabilities

Write Lᵢ for multiplication by name i, Dᵢⱼ = Tᵢⱼ(i)/(1+[i=j]) before retention, bᵢ = Dᵢᵢ and K for the invisible source differences. The observation theorem gives an ideal K killed by total mass and D. In particular h in K has zero E coordinate by the row of E.

K is also invariant under each diagonal operator with diagonal D(:,a). Group names with identical D rows. Choose a linear combination of the columns separating the distinct rows, avoiding finitely many proper hyperplanes. Interpolation in this diagonal operator gives projection onto each group, so every projected h belongs to K. Each has zero mass. On a group the common row restricted to that group equals b restricted to it. Applying D to the projections and adding gives b·h = 0.

Restoring the missing half of each diagonal tie gives

    (Lᵢ h)ᵢ = (Dh)ᵢ + bᵢ hᵢ = bᵢ hᵢ
    tr Lₕ = Σᵢ (Dh)ᵢ + b·h = 0.

Every positive power hʲ lies in K. Hence tr((Lₕ)ʲ) = 0 for all j ≥ 1. By the power-sum identities the characteristic polynomial is a pure power of its variable. Thus (Lₕ)ⁿ = 0 for n names. Apply this to E to get hⁿ = 0.

A multiplicative linear map to the real or complex numbers kills h because its image has nth power zero. For indistinguishable tables every product difference lies in K by the comparison theorem. Hence each scalar map works unchanged on both tables. This statement concerns identification with exact laws. It supplies no stable reconstruction from finite samples.

## Extra restrictions under strict positivity

Assume every nonunit pair has positive probability at every output. Let Aᵢ = Lᵢ−bᵢI. A coordinate is active on a subspace when some member uses it.

* If h in K has a single negative entry at j, the terms involving j in (h²)ⱼ sum to 2hⱼ(Dh)ⱼ = 0. The remaining terms give a strictly positive value. Reverse signs for a lone positive entry. Thus a nonzero square-zero vector in K needs at least two signs of each kind.
* Each active group uses at least three coordinates. One contradicts zero group mass. For two, project onto the group. The square of that difference has strictly positive entries on both, contradicting zero group mass unless another coordinate is active there.
* Split K successively by the kernels and images of Aᵢ raised to dim K for each nonunit. Ranks stabilize by that power. The pieces are complementary ideals since all the operators commute. Each Aᵢ on each piece is nilpotent or invertible. On a piece using i, its i coordinate always vanishes **after** applying Aᵢ, so it must be nilpotent there.
* Each nonzero piece uses at least four names by taking the last nonzero power of a member. On a nonzero piece the Aᵢ cannot all be nilpotent. Comparing scalar terms of Lᵢ² = Σⱼ Tᵢᵢ(j)Lⱼ would give bᵢ² ≥ Tᵢᵢ(i)bᵢ = 2bᵢ² for nonunit i. This uses L_E = I and the fact that sums and products of commuting nilpotents remain nilpotent.

**Every piece using exactly four names is a line.** On that piece take the common kernel H of the four active Aᵢ. Commuting nilpotents have a common nonzero kernel by successively restricting to kernels. Every h in H has h² = (b·h)h = 0, so every nonzero h uses all four coordinates. This forces dim H = 1. If the piece were larger, take a nonzero common kernel vector on the quotient by H and lift it to v. Each Aᵢv is in H but vanishes at i. Thus all four are zero, contradicting v outside H.

The programs test identities in the [sparse](RING_HIDDEN_FAMILY.md) and [strictly positive](RING_POSITIVE.md) families. The sparse example really has a two-coordinate square-zero vector. These checks illustrate where the hypotheses enter. They do not formally verify the proof.
