# Does fast mixing justify looking arbitrarily early?

Experimental · [Location and speed models](ROOMS_AND_SPEEDS.md) · [Verifier](mixing_birth.py) · [Control](two_state_race.py)

**No. For the same particles, the same motion and the same reaction law, the first short-time coefficient can differ by a factor of two.** It depends on where the collision products start. A comparison between matched chambers is more robust.

## Two locations with finite mixing

Take the two-room case. At a global Poisson refresh of rate ν>0, redraw every location independently from its own distribution. At launch do the same. A pair reacts at rate two when together and zero when apart. Start with two heavy particles whose probability of co-location is p>0. Their first meeting leaves W unchanged and creates I,A and one heavy. Place all three at that site, or independently redraw their locations. Each light particle uses either room with probability one half. Only the next reaction produces the first visible drop.

An observer weighs once at an independent exponential time of rate q. Seeing a lower weight is equivalent to a first loss before that time. For the initial hidden wait the chance of finishing before the clock rings is

    F = 2p(q+ν) / [q²+(ν+2)q+2νp].

For example, splitting the initial state by whether the pair is together, its two conditional chances solve (q+2+ν)x=2+νF and (q+ν)y=νF with F=px+(1−p)y. The mean hidden wait is 1/(2p)+(1−p)/(νp). Replacing finite motion by its averaged hazard loses a term.

On an independent draw the products are all together with probability one quarter. Their total reaction rate is then six. Otherwise it is two. Define

    A = 1/[4(q+ν+6)] + 3/[4(q+ν+2)]
    G = [1−(q+ν)A] / [1−νA]
    G₆ = (6+νG)/(q+ν+6).

The same first-step calculation gives the full probability P=FG for dispersed birth and P=FG₆ for local birth. The stop clock is memoryless. The second phase is identical across heavy inputs for either birth convention.

## Change the order

At fixed q, sending ν to infinity gives 2p/(q+2p) times 3/(q+3) in both cases. Thus q²P tends to 6p if q then increases without bound. At any fixed finite ν, sending q to infinity first gives 12p for local birth and 6p for dispersed birth. The raw probabilities both tend to zero. It is the **leading coefficient**, used by an early-time decoder, that differs.

More generally, when q grows and ν/q approaches c≥0, substitution gives q²P → 6p(2+c)/(1+c) for local birth. The dispersed result remains 6p. This continuously connects the two answers. Fast mixing alone does not fix a measurement whose time scale changes too.

Taking the ratio of P for two inputs at common ν and q cancels the whole second phase. F increases strictly with p. The comparison therefore preserves the ordering without knowing the common birth convention. This robustness requires matched detectors.

The second implementation solves 144 pairs of two-state systems. [Time-scale reduction in stochastic networks](https://arxiv.org/abs/1011.1672) and [local reaction and product placement rules](https://arxiv.org/abs/1503.07279) are established modelling topics. This deliberately simple global refresh is an assumption of this calculation. No measured microscopic parameters are used.
