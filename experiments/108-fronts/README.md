# 108 · Why eleven rules survive

**For each odd p ≥ 9, exactly 11 of the 256 elementary rules distinguish these rings at the first possible update.** This is a result for the general family of [104](../104-detectors/). Change the marked positions, the update law or the measured quantity and the count can change. In particular the sparse seven-slot case of 104 had 51 successful rules.

Ten rules always work. The eleventh is rule 22 when p leaves remainder 3 on division by four and rule 151 when it leaves remainder 1. The count stays fixed while some of the signals change sign or strength. A boundary moving through the input pattern generates **Pascal's triangle modulo two**.

## Why the endpoints matter

The two rings have matching counts of every consecutive word through length 2p. At length 2p+1 only eight words differ in frequency. Their two endpoints can each change independently. A third switch selects one of two interiors. Every output depending on just two of the three switches cancels in the population difference.

After p synchronous nearest-neighbor updates one output can just depend on both endpoints. To do so, each endpoint must pass its effect inward **at every update**. There is only one path fast enough on each side. Even one failure along either path kills the interaction for that interior.

For a fixed interior the last three inputs are a function L of the left endpoint, a middle bit M independent of both endpoints, and a function R of the right endpoint. The endpoint interaction is the product of three integers.

1. Change in L on switching the left endpoint on.
2. Change in R on switching the right endpoint on.
3. The joint effect of both outer inputs on the last gate when the middle is M.

Subtract these products for the two interiors to get the population difference X minus Y. The [plan](PLAN.md) gives the formulas.

## From 256 to 11

Reflection followed by a swap of zeros and ones turns the second interior into a slight shift of the first. It also changes a rule f into its partner f*. This lets us analyze one family of inputs with two boundary locations. The following groups count rules in this transformed calculation. The partner must be included before deciding whether a particular original rule can distinguish the rings.

| Rules | What happens on the transformed inputs |
|---:|---|
| 36 | The last gate has no joint effect for either middle bit. |
| 191 | At least one endpoint disappears in the first three updates. |
| 14 | A gate blocks at least one endpoint as it reaches the boundary between the two patterns. |
| 5 | The background stays fixed or alternates. A path fails just before the last gate. |
| 4 | Both interiors give equal interactions because reflection pairs cancel modulo two. |
| 6 | Some interactions survive. These rules and their partners determine the answer. |

The 14 boundary cases are where extrapolation from a few radii would be risky. Instead of testing infinitely many rings, track two strips of ten bits moving outward from the boundary. Beyond each strip the initial pattern has period one or two, so the two strips have a closed update rule. Each pair eventually repeats.

The [certificate](cycles.csv) contains 166 distinct state visits across 28 orbits, one for each rule and boundary location. The longest orbit visits 12 distinct states before repeating. Each cycle has period 1, 2 or 4. For every possible arrival time at least one endpoint fails within the specified four updates. The [checker](check.py) reconstructs the states on wider intervals independently and checks every entry into a cycle and every phase of the cycle. The proof that this covers all odd p ≥ 9 is in the [finite certificate argument](PLAN.md#elimination-by-a-finite-certificate).

## The complete answer at first reach

These are signed differences of numbers of occupied sites, with X first. Rules omitted from the table give zero.

| Rule | Difference at update p, for odd p ≥ 9 |
|---|---|
| 160, 250 | +1 |
| 122, 161 | +2 |
| 26, 181, 182 | −2 |
| 146 | +2 if p+1 is a power of two, otherwise −2 |
| 164, 218 | +1 if p−1 is a power of two, otherwise +2 |
| 22 | 0 if p ≡ 1 modulo 4. Otherwise −1 if p+1 is a power of two and +2 in the remaining cases |
| 151 | +2 if p ≡ 1 modulo 4, otherwise 0 |

For rule 146, the relevant interior consists of a solid region meeting an alternating pattern. In a coordinate moving one site per update, the solid region stays fixed. On the other side every second bit stays zero. The intervening bits use exclusive OR of adjacent values from their previous row. This is the recurrence for adding adjacent entries of Pascal's triangle modulo two. A similar calculation for rule 22 works every **two** steps on the background. The endpoints need separate checks because they can lie on the other parity.

At first reach rule 146 reads the parity of the binomial coefficient

    C(p−1, (p+1)/2).

It is odd exactly when p+1 is a power of two. The sign change occurs at both prime p, such as 31, and composite p, such as 15, 63 and 4,095. At 137 the sign is negative. Forcing the **center bit of each input word** to one before applying rule 146 moves the boundary by two sites. The coefficient becomes the middle entry of the same even row, which is even. This changed measurement gave −2 for all 75 tested radii, including those with positive readings originally.

## Tests and proof scope

All 17,464 predicted differences at p ≥ 9 agreed exactly. Including the smaller controls gave 18,232 rule comparisons. At p = 3, 5, 7 the earlier counts 30, 15 and 12 were reproduced. We checked all 256 rules at 71 radii through 1,025. At 2,047, 2,049, 4,095 and 4,097 we checked the twelve candidates and two additional controls. These checks use the eight local words, with [104](../104-detectors/) supplying the equality to the full-ring difference.

The result for arbitrary odd p ≥ 9 combines the written argument in [PLAN.md](PLAN.md) with the verified finite cycles. The scope of the [Lean proof](Fronts.lean) is narrower. It proves locality, persistence of a lost endpoint along a fastest path, and the product formula for arbitrary binary gates and any positive reach. It also proves the eight-word difference for **any integer readout** on the two sparse 27-slot rings. The complete 256-rule classification is outside that formal proof.

To regenerate separate tables and check the reference data, run from the project root

```sh
python run.py 108
python -B experiments/108-fronts/check.py --details
```

With Lean 4.28.0 and Std, run `lean experiments/108-fronts/Fronts.lean`.

* [classification.csv](classification.csv) gives each rule's partner, final gate interactions, initial lost-path steps (0 if none in the first three) and group.
* [cycles.csv](cycles.csv) lists strip states, successors and four blocking indicators per side, in order of the offsets i=0 through 3 in the plan.
* [trials.csv](trials.csv) records the eight outputs packed into one byte, the two interactions, their difference, the prediction and the 146 center control. Bit a+2b+4c indexes the initial left endpoint, interior and right endpoint choices. The driver uses multilinear Boolean polynomials. The checker uses truth tables and a different bit order.
