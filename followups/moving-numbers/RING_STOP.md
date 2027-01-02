# Even weight four can be expensive to distinguish

Experimental · [Whole-packet contrasts](RING_PACKET.md) · [Statistical bound](EXPOSURE_RESOLUTION.md) · [Verifier](ring_stop.py) · [Control](ring_stop_check.py)

On a five-site ring with unit rates, observe the weight at one independent Exp(q) time per copy. Use directed heavies, unbiased lights and independent uniform starts. The elapsed time is discarded. Even an observer using all three possible weight frequencies needs **at least 4,309,014 independent trials** to distinguish IIB from IAB with both errors at most 1% when q=1/5. At that setting the largest probability gap is only 0.00039209.

| Stop rate q | BB vs BC | IIB vs IAB | IIB vs AAB |
| ---: | ---: | ---: | ---: |
| 1/20 | 1,180 | 8,273,320 | 2,069,185 |
| 1/5 | 1,335 | 4,309,014 | 1,077,073 |
| 1 | 16,510 | 17,348,356 | 4,333,145 |
| 4 | 3,831,628 | 2,661,401,015 | 665,171,984 |

All entries are necessary counts for the stated binary comparisons. The grid does not give a global optimum. With a common B, the outer light comparison IIB versus AAB is precisely the [doubled preparation](RING_PREPARE.md) for one I versus one A. With zero bias, the within-class label changes have no effect at all.

## Exact calculation

From two lights and a heavy, solve the backward equations for the chance of at least one and at least two losses before the stop. Use the two light positions relative to the heavy and reflect so it moves clockwise. A light-light reaction leaves one light and one heavy. So does a light-heavy reaction. An A meeting a heavy reverses its direction with probability one half. This reflects the remaining relative coordinate. The initial heavy pair calculation instead starts with the [hidden wait](RING_WALK.md) and restarts with I,A and a heavy at zero separation. The clock is memoryless. Subtract the two cumulative probabilities to get weights 4,3,2.

The control substitutes the result back into 2,000 literal state equations. The IAB law is exactly halfway between IIB and AAB, since only the first reacting light can affect the direction before the last loss. For distributions p,r write A=Σ√(pⱼrⱼ). For T independent trials total variation is at most √(1−A²ᵀ)≤√(2T(1−A)). The target errors require total variation at least 0.98. Rounding each square root down at 30 decimal places gives a conservative lower bound on T. No millions of trajectories were simulated.
