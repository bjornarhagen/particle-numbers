# Three unknown lights and one shared direction

Experimental · [No reference particles](RING_NO_STOCK.md) · [Contact rule](RING_HEADINGS.md) · [Verifier](ring_shared_light.py) · [Control](ring_shared_control.py)

The input is one unknown light, I or A. Put two copies at zero and the third at 128 on a ring of 256 sites. Give all three **the same fair initial heading**. Hops have rate one, co-located pairs react at rate K=10⁶, matching outputs retain a heading. Read the ordinary weight at time 225. If it reaches one in any of seven independent launches, report A. Otherwise report I.

Both errors are below 1%. This consumes **21 copies** of the unknown light. The only common random variable within a launch is its starting direction. The two types have identical initial motions. The supplied correlation makes one change of heading especially easy to see.

## Why the probabilities separate

Except with probability d≤3/K+exp(−K), the two co-located lights react before any hop, within one time unit. II makes I keeping their common heading. AA makes I drawing a fresh one. Thus in the I case the two remaining lights still move together. A meeting needs a fluctuation of at least 128 in the difference of independent rate-one walks. In the A case half the draws produce opposite directions. Within 223 more units the relative walk should advance at least one whole lap. Reserve a final unit for reaction without either hopping.

Use the [same exponential bounds](RING_TRIGGER.md) as the directed test for a premature meeting and insufficient advance. With u and w the two bounds, respectively,

    P(weight one | I) ≤ d+u < 0.00001
    P(weight one | A) ≥ (1−d)(1−w−2/K−exp(−K))/2 > 0.4999.

## Six launches cannot suffice in this three-copy setting

For any label-independent initial positions and headings the first-contact histories are identical in law. At first contact the output I of AA has a fair direction. This law dominates half the direction law of the I produced by II, even conditional on the full preceding paths. The remaining bystander differs in species but has identical motion. The next encounter leaves a single light of weight one in either case. Hence every weight-history event under A has at least half its probability under I, including if no reaction occurs.

For k separate three-copy launches this factor becomes 2⁻ᵏ, also with adaptive choices based on earlier readings. To classify I correctly at least 99% of the time, the A error must be at least 0.99·2⁻ᵏ. Six fails. This bound assumes fresh trials, three identical copies per launch, no additional particles or later intervention, and observation of weight only.

The improvement over the tiny [uniform three-site signal](RING_FINITE_MEMORY.md) changes inputs, geometry, rates, clock and correlations. It does not isolate a single cause.
