# One ordinary clock setting and three frequencies for every packet size

Experimental · [Finite probabilities](RING_STOP.md) · [Whole-packet comparison](RING_PACKET.md) · [Verifier](ring_thin.py) · [Control](ring_masks.py)

There is a way to avoid estimating derivatives altogether. Add **I+B+C** to X, giving unknown counts L=i+a≥1 and H=b+c≥2 including stock. Weigh once to get W=L+2H. On fresh copies independently retain each particle with probability p=1/W. Observe the retained weight. For samples weighing four, use the five-site ring at unit hop and contact rates with fully directed heavies, independent uniform starts and a single independent exponential clock of rate 1/5. Weigh once when the clock rings.

Three exact frequencies on the original trial denominator suffice.

1. The probability of retaining nothing is (1−p)ᴺ. It gives N=L+H, hence H=W−N and L=2N−W.
2. The probability of retaining weight four **and** still seeing four at the end gives bc.
3. The probability of retaining weight four **and** losing at least two units gives a.

## Why the two readings separate

Write fᵣ=pʳ(1−p)ᴺ⁻ʳ. Use the two-component response F=(chance of no loss, chance of at least two losses) for each possible retained packet of weight four. Four lights give one label-independent response. Two lights and one heavy always give the same first component. Their second component is affine in the number of A particles, because only the first reacting light can change the heavy direction before the last loss. A pair of heavies is either like or opposite.

| Retained packet | No loss | At least two losses |
| --- | ---: | ---: |
| Four lights | 0.168362589 | 0.570886215 |
| BB | 0.640249894 | 0.180672267 |
| BC | 0.614314724 | 0.193697325 |
| IIB | 0.294991389 | 0.300843519 |
| IAB | 0.294991389 | 0.300451431 |
| AAB | 0.294991389 | 0.300059343 |

Subtract the computable vector

    binom(L,4) f₄ F(LLLL) + H binom(L,2) f₃ F(IIB) + binom(H,2) f₂ F(BB).

Terms for infeasible samples are zero. The remainder is exactly

    bc f₂ [F(BC)−F(BB)] + aH(L−1) f₃ [F(IAB)−F(IIB)].

This follows by counting mixed heavy pairs and counting each A with one other light and a heavy. The first coordinate gives bc, since the last difference has first component zero. Subtract the mixed pair term in both coordinates. Now the second coordinate gives a whenever L≥2. If L=1 the only light is the supplied I. The unordered heavy counts are the roots of x²−Hx+bc. Remove one from each and subtract the supplied I.

The program uses exact rational probabilities, including a separate calculation for four lights by translation and reflection. It checks 625 packets. The control enumerates labelled retention masks. No unbounded clock precision, time series or heavy-label detector is needed in this example. It does require a weight-dependent sampling operation, known motion, and arbitrarily accurate **frequencies** for unbounded inputs. One trial is insufficient. Independent reflection of each input remains invisible.
