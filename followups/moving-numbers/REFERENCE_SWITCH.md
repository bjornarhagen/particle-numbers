# A random switch rejects common clock bias

Experimental · [Clock ambiguity](CLOCK_MIMIC.md) · [Joint probes](SHARED_RANDOMNESS.md) · [Verifier](reference_switch.py) · [Control](switch_states.py)

Give each of two unknown heavy singletons X,Y one fresh heavy partner. Randomly choose whether these two partners agree or disagree. Record that choice S as +1 or −1 with equal probabilities. Their absolute orientations are hidden and fair. Use independent conditional contact and stop times. The two clock rates may be unknown, unequal and correlated across the two vessels. They must be independent of the random choices.

For each vessel record +1 if its weight has dropped before observation, −1 otherwise. Call these two results A,B. Read the average of **SAB**.

Represent X and Y by signs x,y. For matching and mixed heavy rates λ and μ in both arms write

    p(r,q) = 3r / [(q+r)(q+3)]
    Δ(q) = p(λ,q)−p(μ,q).

The first expression is the [drop probability](CLOCK_MIMIC.md). For the first hidden reference sign P, the conditional mean of A is a baseline plus xPΔ(q). For the second the corresponding term is yPSΔ(u). Averaging their product times S over both fair signs cancels the baseline and the terms linear in one sign. Thus

    E[SAB | q,u] = xy Δ(q) Δ(u).

Both differences have the same sign for all positive observation rates if λ≠μ. Variation in clock rates alone cannot change the answer. The ordinary reaction rates need not be known to decide the sign. A mistaken setting with independent probability e multiplies the signal by 1−2e. Errors half the time erase it. A switch that also changes the clock distribution would violate the design.

The switch is an extra supplied operation. Producing known same or opposite reference pairs may itself be hard. A fixed pair of unknown relation cannot supply that randomized contrast.

## How much does this cost?

For independent trials with q=u=1, λ=2 and μ=1, the mean magnitude is only 1/64. With the [one-sided bounded-variable estimate](https://nowak.ece.wisc.edu/ece901_concentration.pdf#page=4), n≥9.22/|E[SAB]|² suffices for a sign error at most 1%. This gives 37,766 paired trials, each requiring two input specimens and two reference particles. A shared rate chosen afresh equally between one and three gives 17/1600 and 81,672 sufficient trials. These bounds are conservative. They price a different interface from [a race between two matched chambers](FINITELY_TIMED.md).

## A constant with an explanation

For fixed common q replace the final rate three by f>0. The absolute difference is proportional to q/[(q+λ)(q+μ)(q+f)]. Its maximum occurs at the unique positive solution

    2q³ + (λ+μ+f)q² = λμf.

With rates 2,1,3 the optimum is 2 cos(π/9)−1 ≈ 0.879385. Substituting v=q+1 reduces the equation to v³−3v=1, the triple-angle identity. Changing the first rate to four gives about 1.08613. Scaling every rate scales q by the same factor. The angle is a consequence of this detector optimization. The experiment does not derive a new natural constant.

The check enumerates 576 combinations of signs, clock settings and assignment errors. Numerical root checks support the algebraic optimum.
