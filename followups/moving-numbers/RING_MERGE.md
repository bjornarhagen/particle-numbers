# How long can two pieces of the input stay separate?

Experimental estimate · [Parity rule](RING_XOR.md) · [Verifier](ring_merge.py) · [Control](ring_merge_check.py)

Let all hops and all co-located pair reactions have rate one. With only lights on the ring, mark two original particles and follow the unique descendant of each. If the initial separation is j steps, then at t≥8

    Pr(still separate at t) ≤ 0.6(j+2)/√t.

The bound holds with any number of other lights present. It quantifies the delay of merging two pieces of an XOR computation when contact is no faster than motion.

## Why the other reactions can be ignored for this question

A collision with a third particle leaves a marked descendant at the same position with the same future hop law. When the two marked positions agree, their direct reaction rate is one. Thus until the marks merge, their gap evolves as a walk with rate one each way, killed at rate one at zero. This is a variant of [coalescing random walks](https://sites.math.duke.edu/~rtd/survey/survb3.html), here with finite-rate reaction on contact. The control compares the actual generator after tracking ancestry with its two-particle projection.

Lift the gap to the integer line starting at j. The ring offers additional killing sites at nonzero multiples of its size. Removing these can only delay reaction.

## A two-step allowance for imperfect reaction

Let hⱼ(t) denote survival for the free gap on the positive integers with **immediate** absorption at zero, h₀=0. It decreases in time, so the equation

    h′ⱼ = hⱼ₋₁ − 2hⱼ + hⱼ₊₁

also gives concavity in j. In particular h₃≤h₁+h₂. The function h_{|j|+2} obeys the finite-rate backward equation off zero. At zero its time derivative exceeds or equals 2h₃−3h₂ by that concavity inequality. Its initial value is one everywhere. The positive killed transition operator therefore bounds finite-rate survival from above by this shifted function. Equivalently integrate the nonnegative derivative residual against that operator, whose bounded jump rates ensure convergence.

Reflect paths at their first zero. For an immediate absorber, subtracting the paths from −j that end above zero leaves hⱼ equal to the sum of 2j free-walk probabilities at sites 1−j through j. Each is bounded by the return probability, by Fourier inversion. That probability is

    (1/π) ∫₀^π exp[−2t(1−cos x)] dx.

On [0,π/3], concavity of sine gives 2(1−cos x)≥9x²/π². On the rest it is at least one. Extending the Gaussian integral gives an upper bound √π/(6√t)+exp(−t)<0.3/√t for t≥8. This proves the estimate.

The finite check conditions on exactly 500 proposals of a rate-three Poisson clock. That count is distinct from physical time. The argument above covers continuous time. An interacting heavy would invalidate the tagged projection, so any subsequent use must separately bound premature heavy encounters.
