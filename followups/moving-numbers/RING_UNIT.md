# Equal speeds of reaction and hopping suffice

Experimental bound · [Timed parity](RING_TRIGGER.md) · [Merging](RING_MERGE.md) · [Verifier](ring_unit.py) · [Control](ring_unit_check.py)

The high contact rate can be removed. The price here is space and elapsed time. With n=4,096 sites, put **two unknown light inputs** together at n/4. Place two identical heavies at 0 and n/2. Each particle hops at rate one. Each co-located pair reacts at rate one. Use the same light and heavy direction rules and fair contact order as before. No one intervenes. At time 22n=90,112 check whether the ordinary weight is below four.

In **22 independent launches**, report odd if at least five final weights were below four. The two error probabilities are below 0.56% and 0.70%. This computes the XOR of two hidden inputs with a final weight test. It does not need a toggle. Every launch pays for the long track, time window and two identical heavy references.

## A size-dependent guarantee

For n≥4,096 divisible by four, m≥1 lights initially together and the same two heavies, let x be an upper bound on the chance of a positive result for even parity, y a lower bound for odd. The following suffice, clipped to [0,1].

    d = 1.2(m−1)/√(n/8) + 4m exp(−n/40)
    u = 2 exp(−n/353)
    v = (2/3)¹² + exp(−n/53)
    w = (2/3)¹² + exp(−n/26)
    x = d+u
    y = max(0,1−x−v) (1−w) (1−1.2/√(2n)) / 2

For two lights, n=4,096 gives x<0.054, y>0.457. The code uses these rounded bounds for exact binomial tails. At n=10⁸, m=2 can instead mean one unknown light and one supplied random [toggle](RING_SIX_COPIES.md). The six-trial bound is then below 0.97%. These are sufficient constructions, without claims of minimum track lengths.

## Proof

**First reduce the lights.** In the light-only process compare one marked ancestor with each other by time n/8. The [two-tag bound](RING_MERGE.md) and a union bound give the first term of d. Couple to freely moving heavies until a premature meeting. Any particular tagged light moves as an unbiased walk, even if it merged with others. Its initial distance from each heavy is at least n/4. Bound either sign of displacement, using rates 3/2 forward and 1/2 backward for the worse direction. The second term covers both signs for both heavies against every tag. This reasoning never conditions the light walks on avoiding the heavies.

**Like heavies.** Before a reversal the heavy gap is a symmetric rate-one walk each way. Reaching zero on the ring requires a change of n/2 in one direction on the line. The maximal bound over 22n time units is u. With even parity, a successful light reduction cannot alter either heavy direction. Hence the upper bound x.

**Use repeat visits.** Starting at time n/8 in the reduced system, give the survivor and one heavy 13n units. Their relative drift is one step per unit time. A net advance of 12n guarantees at least twelve completed visits to zero gap, starting from any offset. At each visit the free pair has two hop clocks and one contact clock. The probability of failing to react before departure on the first twelve visits is (2/3)¹². Generate the free paths and independent contact clocks in advance. Use a union bound with the insufficient-advance event, since conditioning on a fast advance can bias the holding times. An earlier reaction of the light with the other heavy also works. Account for a premature heavy meeting through u. With odd parity, the first light-heavy order reverses the heavy with probability one half.

**After reversal.** Allow 6.5n units for the directed gap, now advancing at rate two. Again twelve traversals suffice to give the bound w. The newborn lights at heavy contact have at least 2n units left. Ignoring their contacts with the remaining heavy can only postpone the next visible loss, which is bounded by the same-site two-light result. The windows fit since 1/8+13+6.5+2<22.

## Exponential estimates

For a walk with rates f,b on the line, displacement D and parameter r the exponential martingale is exp[rD−tψ(r)], where ψ=f(exp(r)−1)+b(exp(−r)−1). For a positive crossing use stopping at the first crossing with ψ≥0. For an insufficient final advance use r<0 and Markov's inequality. The program checks tψ(r)−hr per site for the following time and distance multiples.

| Event | f,b | Time | Distance | r | Exponent at most |
| --- | --- | ---: | ---: | ---: | ---: |
| Premature light meeting | 3/2,1/2 | 1/8 | 1/4 | 2/5 | −1/40 |
| Like heavies | 1,1 | 22 | 1/2 | 1/88 | −1/353 |
| Light approach | 3/2,1/2 | 13 | 12 | −1/26 | −1/53 |
| Opposite heavies | 2,0 | 6.5 | 12 | −1/13 | −1/26 |

All exponent and probability comparisons are rational enclosures. The large rings were not simulated.
