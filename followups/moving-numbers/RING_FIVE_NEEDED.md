# Five particles are necessary in the worst case

Experimental construction · [Upper bound](RING_COUNT_MEASURE.md) · [Supports at four](RING_SUPPORT_TEST.md) · [Four-particle criterion](RING_FOUR_SIGNATURES.md) · [Verifier](ring_five_needed.py) · [Control](ring_five_needed_check.py)

**An observer who can launch four particles can know which kinds count without knowing how much they count. Five particles per launch suffice in general, and this cannot be improved.** This concerns the list of nonnegative real linear readings that preserve multiplication and the unit. It requires exact laws over controlled preparations, common positive motion and reaction rates and retention, and finite commutative associative stochastic products with a named unit. Unlike the [eight-name threshold](RING_POSITIVE_EIGHT.md), we allow zero probabilities.

Here are two ten-name tables. Both allow ordinary count. Both also have a reading that vanishes on the same seven names.

| Input | First extra reading | Second extra reading |
| --- | ---: | ---: |
| E | 1 | 1 |
| X | 1/192 | 1/96 |
| Y | 1/192 | 1/384 |
| O and the six remaining names | 0 | 0 |

Every allowed weight observation with at most four particles has the same probability law under the two tables. With five, put [E][X X X][E] on consecutive sites. The normalized earliest coefficient increases by 7ρ/786432, where ρ is heading retention. There is no finite-sample efficiency guarantee.

## A reproducible construction

Use E, X, Y, O and three pairs A₊,A₋, B₊,B₋, C₊,C₋. Define

    P₀ = O,   P₁ = (3A₊+A₋)/4,   P₂ = (B₊+B₋)/2,   P₃ = (C₊+C₋)/2
    R₁ = A₊−A₋,   R₂ = B₊−B₋,   R₃ = C₊−C₋,   H = (P₁+P₂+P₃)/3
    F = E−O,   U = X−H,   V = Y−H.

Set s = 1/192. Choose t = 1 or 8. Put u = 13s(t−1)/12 and (b₁,b₂,b₃) = (s,st,s). Use the following product on this new basis and extend bilinearly and commutatively.

1. Multiply P indices by addition modulo four. Products between these four directions and the remaining six vanish.
2. F is the unit on U,V,F and the three R directions. All products of two R directions vanish.
3. URᵢ = bᵢRᵢ₊₁ and VRᵢ₊₁ = (s²/bᵢ) Rᵢ using cyclic indices 1,2,3.
4. UV = s²F, U² = stV + u(R₁+R₂), V² = (s/t)U − (u/t)(R₁+R₃).

Then E is the global identity. On the R directions the actions of U and V multiply to s² times identity and the cube of U acts as s³t because b₁b₂b₃ = s³t. The two mixed triples U²V and UV² give s²U and s²V respectively as the R terms cancel. These checks and the two separate factors give associativity. The verifier expands in the original names and checks normalization, nonnegativity and 20,000 associativity coordinates across the two tables.

The extra reading kills the P and R directions, sends F to one, U to s times the cube root of t and V to s divided by that root. The displayed products verify multiplicativity. The support calculation finds precisely this support and the full support. By [uniqueness on a support](RING_COUNT_COMPONENTS.md) this exhausts the list.

## Why four fail and five work

The only nonzero columns of the common donor matrix D are E and O. Column E is one except for its half tie. Column O is zero on E,X,Y, one half at O and the coefficient of each paired name in its corresponding P elsewhere. In particular none of the changed outputs affects the E or O coordinate. Thus D applied to any product agrees.

For the transpose, every difference has zero mass and E coordinate, so only the O column matters. Its pairing with H is 13/24. It reads R₁ as 1/2 and R₂,R₃ as zero. The coefficient u cancels the H change in both squares. All other varying products differ only along R₂ or R₃. This proves agreement of both averaged donor signatures and hence of every weight law through four.

For five, X³ has E coefficient s³t, whereas X and X² have none. The [middle-stack formula](RING_MIDDLE_STACK.md) gives L([E][X X X][E]) = 984 + 9ρs³t. Subtracting gives the stated gap. The control checks the directed signatures and directly enumerates earliest histories at three retentions including zero.

This shows a sharp distinction between learning the arithmetic and learning every product. [Recovering the full observable behavior](RING_LATE_MOMENTS.md) can require arbitrarily many particles per launch. The list of nonnegative arithmetic readings has a fixed five-particle bound.
