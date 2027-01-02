# What if we choose the starting names as well?

Experimental · [Fixed preparation](RING_DONATION_COST.md) · [Five names](RING_HIDDEN_FAMILY.md) · [Affinity](RING_AFFINITY.md) · [Verifier](ring_all_preparations.py) · [Control](ring_all_preparations_check.py)

Compare s = 0 and 1 with four prepared particles per launch. A contact returns one particle. With probability δ replace the output by an independent uniform name before matching directions. Observe only the weight history. For both error probabilities to be at most 1%, these many launches are **necessary**, with no claim that they suffice.

| Allowed choice | Lower bound |
|---|---:|
| Y₊ Y₊ X₊ E with δ = 1/2, as before | 388,341 |
| Any starting names and sites, δ = 1/2 | 202,112 |
| Any starting names and sites, δ may change at each contact | 13,783 |

The bounds allow adaptive choices across a bounded number of fresh launches. No saved product, identified output or directed replacement is allowed. Hop and reaction rates are label independent. Use full heading retention. Reduced retention can also be simulated by independently discarding some donated headings.

## What could a four-particle history reveal?

The final merger has no later weight to affect. The first donor probabilities agree. Only Y with Y can give different first output laws, and then only by moving probability between the two X names. On a first donation the actual output is known given the donor. Otherwise the first fresh direction is independent of the unresolved name. Only a second contact of this product with an X can reveal the shift. A contact between the other two names has the same donor law under either hypothesis.

As in the fixed example, consider an observer who is told whether a parent donated first and, on the fresh branch, which side donated second or whether that too was fresh. The earlier donation, when it occurs, can be refined to a particular parent independently of the hypothesis. The table of these four probabilities for each first pair x,y and subsequent partner z is enough to simulate the actual observations, including intervening motion. It gives a lower bound on the required launches.

At δ = 1/2 only eight ordered triples give different probabilities. The weakest lower bound is attained in the calculation with opposite Y inputs followed by X₋. This does not prove that any physical placement realizes the full information of that draw.

## Let the experiment choose

On the first fresh branch the next encounter may depend on the intervening path. Given the first donation outcome, paths up to that encounter have the same law under both hypotheses. The next partner therefore gives a mixture of conditional experiments with common mixing weights. Revealing the choice makes the affinity the weighted average of the conditional affinities. Its minimum is no lower than for the most informative fixed choice. The probability of reaching this branch is the same in each model. The same reasoning covers the first pair.

If δ can change, give the observer the replacement coin too. Replacing the first output makes the first result independent of the rule and leaves just one relevant donation, also common. With no replacement on the first contact, the second ordinary donor law is still common even conditional on the first branch. Only a second replacement can help. Thus **ordinary first, uniform second** supplies an upper bound on information for this wider class of protocols. Repeating the eight comparisons gives the third line of the table.

For either setting, if every conditional single-launch affinity is at least ρ, summing over the last observation and working backwards gives affinity at least ρⁿ for an adaptive run of n launches. Pad early stops with identical dummy observations. The same integer square-root and logarithm bounds as in the fixed case give the stated counts. These bounds concern the specified intervention. They do not constrain measurements using an extra standard or a change to a chosen output name.
