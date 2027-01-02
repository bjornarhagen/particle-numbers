# A stopping rule can completely undo the clock control

Experimental · [Independent times](RING_HISTOGRAM_CLOCK.md) · [Verifier](ring_stopping.py) · [Control](ring_stopping_control.py)

Suppose the observation apparatus can see when the weight changes and choose a stopping time inside a window [a,b]. It only reports the final weight. Neither the selected time nor the policy is recorded. The permitted policies may differ between hypotheses. All contacts take finite time, and each lowers the weight by one. No particle is manipulated after launch.

**In this three-light test the full histogram can distinguish the inputs uniformly over these policies exactly when the two binary probability intervals are disjoint.** Counting weight three restores information under [independent timing](RING_HISTOGRAM_CLOCK.md), but it cannot guarantee discrimination in this larger model.

## Construction

Write L and U for the probability of reaching one by a and b, respectively. The observed chance of weight one is between L and U by monotonicity. If the two intervals are disjoint the [endpoint comparison](RING_INDEPENDENT_CLOCK.md) suffices.

If the intervals overlap, choose a common probability q. For each input the following two stopping rules have the same chance of reporting three.

1. Wait until b. This gives weight one with probability U.
2. At a, if the weight is already one or two, stop. Otherwise wait for the first drop and stop immediately, or stop at b if there is no drop. This gives weight one with probability L.

Both report three exactly when there was no reaction by b. That probability is identical under the two labels. The first-contact law cannot see the donor choice. Choose the first policy with probability (q−L)/(U−L), using either policy when U=L. This matches the weight-one probability. The remaining weight-two probability is then forced. The construction uses no knowledge of future events. Independent repetitions produce identical observed data.

For the [32-site placement](RING_CLOCK_LAWS.md) at 0, 4, 16 and window 31–33, one matched distribution is approximately (0.188577, 0.592867, 0.218556) for weights one, two, three. The late policy is used about 93.65% of the time under I and 5.59% under A. The proof uses the exact probabilities in the mixture. Rounded coefficients displayed here are illustrative.

These are two possible worlds with different unrecorded policies. The result makes no claim that a common known stopping rule erases the input. The practical question for an observer inside the model is what triggers its own readout and whether that trigger is also available to us.
