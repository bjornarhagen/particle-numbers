# More descendants cannot repair an early loss

Experimental · [Exact growth](MIXING_READER.md) · [Finite distributions](growth_noise.py) · [Matched loss](shared_loss.py)

**With independent loss, the best possible choice between one and two initial blocks can remain wrong over 21% of the time even after waiting arbitrarily long.** A common disturbance can protect a ratio but can also erase both signals.

Use the table with AA=I, AB=BA=B, BB=2I+2A. The bath U=I+A+B sends I to U and B to 2U. It sends each U to 4U. Begin after the first perfect layer, with h blocks of U, where h is one or two with equal prior probabilities. This is the original I versus B question. Only later counts are visible.

## Independent loss

Each block produces four candidate blocks, each retained independently with probability 1/2. From Zₖ blocks the next count is binomial with 4Zₖ trials. No species is lost separately inside a block. The conditional mean and variance are 2Zₖ and Zₖ. Iterating total expectation and variance gives

    E(Zₖ/2ᵏ) = h,       Var(Zₖ/2ᵏ) = h(1−2⁻ᵏ)/2.

This is the elementary branching-process calculation. The normalized estimate stays noisy. Starting with H independent replicas and averaging instead divides the variance by H.

The variance alone does not exclude a better estimator. Compare the first noisy counts, binomial with four or eight trials. Their overlapping mass, summing the smaller probability at each integer, is 109/256. The best equal-prior classification error is half this, 109/512. Given that count, **every later observation** has the same conditional distribution for the two starts. So the error cannot decrease even with the entire later path. An independent reference cannot improve this bound either. The code computes the first three distributions exactly.

## Common loss

Now use a fresh common binomial factor with four trials at each time, shared by every block of both packets. Each individual block still has the same offspring law. The ratio is exact whenever the reference survives. The survival probability after k steps is (15/16)ᵏ, about 46.1% at twelve steps. A zero reference means no usable reading. It cannot be interpreted as a valid zero answer.

The two experiments have different correlations. Neither is a statement about all stochastic detectors. They put a limit on substituting waiting time for independent preparation in this particular readout. No timing noise, readout noise or hidden per-species loss is included.
