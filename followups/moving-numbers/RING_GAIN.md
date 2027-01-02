# A direction-blind placement with a certified sample advantage

Experimental · [Search over starting positions](RING_PLACE.md) · [Uniform starts](RING_STOP.md) · [Verifier](ring_gain.py) · [Control](ring_gain_paths.py)

**For this light-label test, a placement that uses no direction reading can save a factor of at least 11.9 in trial count at rate 1/2.** This compares an achievable count for that placement to a necessary count for independent uniform starts, with both error probabilities limited to 1%. At rate one, checked after choosing the placement, the factor exceeds 31. These are calculations for the specified model.

On five sites, place the supplied heavy at zero. Draw a fresh fair sign. Place the unknown light one step in that direction and the known I two steps in that same direction. Discard the sign. A common random rotation of all sites is harmless. All three one-particle positions can therefore have exactly the original uniform marginals. The initial **correlations** carry the change.

| Exponential rate | Uniform, at least | Mirrored placement, at most | Ratio of bounds |
| ---: | ---: | ---: | ---: |
| 1/5 | 4,309,014 | 779,492 | 5.52 or more |
| 1/2 | 6,100,212 | 512,463 | 11.90 or more |
| 1 | 17,348,356 | 559,551 | 31.00 or more |

At each stop, record only weight 4, 3 or 2. For T independent copies use the more likely of the two hypotheses given the observed counts. If the two probability vectors are p,r, the sum of the two error probabilities is the overlap of their product laws. Since min(u,v)≤√(uv), the overlap is bounded by Aᵀ where A=Σ√(pⱼrⱼ). Hence each error is at most exp[−T(1−A)]. The program rounds each square root up for the sufficient bound and down for the necessary [total variation bound](RING_STOP.md). It uses an upper bound of 4.606 on log(100) checked by positive Taylor terms. No costly batch was simulated.

The independent control propagates all literal spatial states through 260 uniformized steps at the two larger clock rates. It weights the step count by the geometric law of the independent stop, with the omitted tail below 10⁻⁸. All four rational two-loss predictions fall within those brackets.

This test assumes a supplied I, a heavy, and the ability to place the unknown light separately. The alternative with independent positions uses the same three particles. Position control is an additional resource. The result compares two launch rules at the same deadline distribution, without optimizing the clock or comparing different apparatus costs. It is neither an arithmetic speedup nor evidence that nature uses the proposed rule.
