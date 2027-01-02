# What a scale sees in a whole moving packet

Experimental derivation with a finite enumeration · [Model](RING_WALK.md) · [Direction bias](RING_BIAS.md) · [Verifier](ring_packet.py) · [Control](ring_triples.py)

Launch the whole packet with independent uniform sites. Weigh once per fresh copy, at various known times t. Nothing is sorted or sampled out. For n≥5 let L=i+a, H=b+c, W=L+2H and define

    S(t) = Pr(weight still W),    m(t) = expected remaining weight
    J(t) = m(t)−S(t),             D = α²κ³δ²/n².

Here δ is B's bias with C taking the opposite bias, and the lights are unbiased. In the directed example δ=1. All rates are positive. A subscript r means the derivative of order r at zero. Δ subtracts the experiment with L copies of I and H copies of B under the same rules.

The initial slope S₁=−κ L(W−1)/(2n) gives L and hence H when W>1 and the rates and n are known. Count visible pairs and give each probability 1/n of being together. At W≤1 the coarse counts follow directly.

**The entire distribution ignores both splits through order four. At order five two contrasts separate.**

    ΔS₅ = D bc [L−6n−19(H−2)]
    ΔJ₅ = D aH(L−H)/2.

Thus a single family of scale readings ordinarily identifies both the I/A split and the unordered B/C split. A sufficient condition is H≥2, L≠H, L≠6n+19(H−2), δ≠0. The two exceptional lines never intersect for n≥5, H≥2. This does not mean the complete law fails on either line. If only S is measured the light split stays hidden at every order. Before a visible loss no light gets to react, and both light types move identically.

## Why a finite check proves identities for arbitrary counts

Mark each visible loss by z. Keep the negative rate diagonal unchanged. The generator applied r times to the constant one gives the rth derivative of the probability generating polynomial of the loss count. The verifier does precisely this with doubled rates and divides by 2ʳ. It fixes one initial site by translation, then averages the other positions. S uses z=0. The mean loss uses the first z derivative at one.

Expand each hop as unbiased motion plus a signed displacement term proportional to δ. With only unbiased motion, the transition rules on light and heavy counts per site forget all four labels within those two classes. Reflection removes every odd number of signed terms. An initial hop averages to zero by uniformity. The last operation on the constant must be a contact, producing z−1 times the number of co-located visible pairs times κ. With only two contacts, any intervening hops act on this last pair indicator. It contains at most one heavy. At the first contact all sites are still uniform apart from the two meeting particles. Reflection makes a single heavy’s direction irrelevant to this pair indicator. Thus any label contrast needs at least three contacts and two hops. At order five all such terms scale as α²κ³δ².

Track the initial ancestors involved in the three contacts, including contacts on the negative diagonal. A contact joining previously separate components costs 1/n when averaged, independently of displacement, because each component has a free uniform translation. Three joining contacts form a tree if four originals participate in a connected term. Their probability does not depend on any offsets and the signed hop differences cancel. Disjoint components factor after summing over their interleavings, so none can have a contrast before order five. Only two or three originals can matter.

Each connected term on r originals carries n¹⁻ʳ from joining them. Once two blocks are aligned by contact, the span of their relative offsets is at most the sum of the two previous spans. Each hop adds at most one. With two hops and n≥5 internal equality tests on these offsets are the same on every ring. Hence one exact enumeration at five sites and unit rates gives the constants for all sizes in scope.

## Small enumeration

Remove pair effects within each triple. Divide out α²κ³δ² and multiply by nʳ⁻¹.

| Originals | ΔS₅ | ΔJ₅ |
| --- | ---: | ---: |
| BC | −6 | 0 |
| IBC | 1 | 0 |
| ABC | 1 | −1 |
| BBC | −38 | 0 |
| IAB | 0 | 1/2 |
| AAB | 0 | 1 |
| ABB | 0 | −1 |

Exchange B,C freely in this table. Other contrasts vanish. The code checks all 34 nonempty multisets through three particles. A mixed heavy triple occurs bc(H−2)/2 times, giving 19. The terms containing A sum to aH(L−1)/2−aH(H−1)/2. This explains both cancellations. The coefficients are counts weighted by this specific dynamics. Changing δ scales both by its square. At δ=0 the scale sees neither split.

This is an exact ensemble result. Fifth derivatives of a small noisy signal can be very difficult to estimate. No claim of efficient reconstruction follows.
