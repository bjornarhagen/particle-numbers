# A third particle can expose the memory of a contact

Experimental finite reduction · [Identical fair motion for all species](RING_HEADINGS.md) · [Verifier](ring_memory.py) · [Control](ring_memory_history.py)

Start every particle at an independent uniform site on a ring of n≥3 sites. Every initial or newly created heading is independently fair. The heading persists across hops. A product matching an input keeps that input's heading, choosing fairly between identical candidates. All particles hop at the same rate α>0, every co-located pair reacts at the same rate κ>0. No absolute heading is assigned to B, C or any other species.

**BB and BC alone give identical weight histories. IBB and IBC do not.** In a two-heavy experiment the first reaction law is independent of species. Both leave two fresh lights and a heavy at one site. The heavy may have kept its old heading or drawn a fresh one. Either way reflection gives the same future weight law from that one site. In a larger group, the locations left behind can break this symmetry relative to the surviving direction.

## Whole-packet result

Let L=i+a, H=b+c, N=L+H. Measure the probability S(t) of no weight loss and J(t)=mean remaining weight minus S(t). Use order-r derivatives at zero and subtract the reference containing L copies of I and H copies of B. Write D=α²κ³/n². Then all terminal weight probability contrasts vanish through order four, and

    ΔS₅ / D = −bc(N−2)/2
    ΔJ₅ / D = a [(a−1)(N−2)+H(L−4H+3)]/4.

Thus even among **all lights**, IAA and III have different weight histories. This difference was absent when lights always chose a fresh direction per hop. Absolute spatial reflection invariance survives, as does exchanging B and C.

## Which histories can matter?

Mark each loss by z in the transition generator, leaving the negative diagonals unchanged. The last operation applied to one gives (z−1) times the visible encounter rate. An averaged initial hop contributes zero, since independent uniform positions and independent fair headings are stationary for free motion.

Until a first actual hop a particle's heading can be left undecided. Neither the rates nor the matching rule inspect the direction. A match at an initial contact merely keeps an independent unused fair draw. There is at most one matched output. Repeated contacts without intervening motion also preserve independent unused headings for the remaining particles.

After forgetting the species within the light and heavy classes, the fresh-heading control is blind to the contrasts at all orders. For a difference from this control, one particle has to move, survive a later contact retaining its direction, then move again. Its first hop has to follow a contact in an averaged generator term. Its last hop has to precede the final measurement contact. Consequently the only order-five sequence that can matter is

    contact → hop → contact → hop → visible-pair count.

The first contact includes its negative diagonal. The middle contact must produce a retained particle. The hop diagonals cannot transmit a direction. For the second hop compare the retained step with a fresh step. This gives half the difference between continuing forward and reversing. The final count uses visible pairs. Earlier contacts that already lost weight contribute to J, the others to S, because the final polynomial factor is zʲ(z−1) when j losses preceded it.

## Why triples suffice

A connected history on four originals with three contact constraints is a tree. Each joining constraint aligns independent uniform origins and supplies 1/n regardless of displacement. Hence its forward and reverse contributions cancel. Disjoint components cannot contribute a lower-order contrast. Two originals are blind by the same one-site reflection argument, also for light-light and light-heavy inputs. This leaves triples. Two joins supply 1/n². Relative offsets built with two hops have span at most two, so their equality tests do not change for n≥3.

| Original triple | ΔS₅/D | ΔJ₅/D |
| --- | ---: | ---: |
| IAA | 0 | 1/2 |
| AAA | 0 | 3/2 |
| IAB or IAC | 0 | 1/4 |
| AAB or AAC | 0 | 1 |
| IBC | −1/2 | 0 |
| ABB or ACC | 0 | −2 |
| ABC | −1/2 | −2 |
| BBC or BCC | −1 | 0 |

All other triples vanish. Count the mixed heavy pairs with a third particle, and sum the light terms over unordered triples, to obtain the formulas. The verifier enumerates 680 full generator derivatives. The control independently enumerates only the ordered contact and hop sequence, including the sign of the first diagonal, and checks four larger packets.

This signal comes from the rule that equates a matching species with a surviving particle. That rule is supplied. The motion alone does not distinguish the labels, and there is no net preferred direction.
