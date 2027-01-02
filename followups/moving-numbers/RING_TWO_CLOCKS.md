# Two unreliable settings that work together

Experimental · [The single-clock threshold](RING_THRESHOLD.md) · [Verifier](ring_two_clocks.py) · [Control](ring_two_check.py)

On each trial draw a placement error probability e from an unknown distribution on the entire unit interval. Use the [mirrored launch](RING_CUBIC.md). Choose one of two exponential stopping rates independently of the apparatus. Keep the setting label and the measured weight. The elapsed time can be discarded.

**Either setting alone permits exact ambiguity. Together they separate I from A for every common distribution of e.** This uses the same error law across clock settings within each possible explanation. The I and A explanations can have different error laws.

## A concrete comparison

Use q=1/2 and q=1. Let Z(q) be the probability of weight four, T(q) that of weight two. Form the single contrast

    T(1/2) − T(1) + Z(1)/16.

Report I if the result exceeds 0.11149, A if below. For the exact probabilities the result is above 0.11155 for I and below 0.11142 for A. To prove this, combine the three cubic response curves **at the same e** and bound each by subdivision into 64 intervals. The verified inequalities persist on averaging over e. The program separately constructs exact one-setting collisions. The coefficient 1/16 is a convenient rational witness. The separation is strict, so a small interval of nearby coefficients also works if the threshold is adjusted.

This answers an identifiability question. Estimating a difference of noisy frequencies to that accuracy can be costly. If placement errors change with the setting itself, the argument fails. For instance the two one-setting collisions can then be selected separately.

## What can a third clock add?

Each frequency is a cubic in e before averaging. The averaged histogram therefore depends only on the first three moments of e. At q=1/2,1,2 the three unchanged probabilities give a linear system for those moments. Its determinant is about 2.51535 × 10⁻⁷ and is exactly nonzero. This recovers the mean rate and the variance, including whether the rate was really constant. The control perturbs individual frequencies to show how errors can be amplified. No sampling efficiency is implied.

Even **all** clocks of this kind leave some error laws indistinguishable. One law gives e=0,1/2,1 with probabilities 1/8,6/8,1/8. Another gives e=1/4,3/4 equally often. Their first three moments are 1/2,5/16,7/32. The fourth finite difference of any cubic vanishes, which proves the equality for every terminal event in this three-particle protocol. A larger group sharing the same hidden rate would have a different polynomial degree.
