# A real deadline reveals a very small difference

Experimental · [Survivor memory](RING_MEMORY.md) · [Refresh clocks](RING_REFRESH.md) · [Verifier](ring_finite_memory.py) · [Control](ring_labelled_memory.py)

Start IBB or IBC on three sites, independently uniform. All directions start fair. Hop and pair rates are one. Read whether **any** weight has been lost at an independent exponential time of rate 1/2, discarding the actual time. With perfect retention at matches, here are the probabilities of **no** loss. The last column is a necessary number of independent binary readings for both errors at most 1%, using the [affinity bound](RING_AFFINITY.md). Entries are rounded for display. The program uses rational probabilities.

| Refresh rate ρ | IBB | IBC | Necessary trials |
| ---: | ---: | ---: | ---: |
| 0 | 0.396981287 | 0.396970713 | 27,655,540,816 |
| 1 | 0.397227644 | 0.397219390 | 45,389,698,348 |
| 10 | 0.398043439 | 0.398041736 | 1,066,112,375,666 |

At ρ=1 the gap is only 8.25 per million. A real difference in distributions need not give a useful experiment. The lower bounds apply to this particular censored reading and launch, leaving timing, placements and other weight categories open.

## Exact finite computation

Before the first contact all three particles move identically. Given their unlabelled trajectories up to that contact the colliding pair is heavy-heavy with probability 1/3. Otherwise a loss already occurred. Only that heavy pair can react without a loss. It creates a heavy and two lights at the same site. Together with the bystander there are now four particles and **every** further contact causes a loss.

BB creates three fresh headings. BC keeps one of the two donor headings with equal chances and draws two fresh ones. Thus, if the probability of retention is p, interpolate the IBC column linearly from IBB at zero to the stated value at one. There is just one contact opportunity to transmit memory.

For each configuration s solve for its probability f of reaching the weighing before any loss. Multiply f(s) by the sum of hop, effective flip (ρ/2 per particle), contact and weighing rates. Set this equal to the weighing rate plus the transition rates to surviving states times their f values. A loss contributes zero. The positive weighing rate ensures uniqueness by strict diagonal dominance. Translation, reflection and permutation leave 34 states. The control keeps all three input roles explicitly and uses the product table to generate the surviving branches. The two answers agree exactly at ρ=1. With hops switched off the gap vanishes.
