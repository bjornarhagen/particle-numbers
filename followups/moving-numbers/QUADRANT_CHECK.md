# Check the random contacts against a known mathematical method

Experimental literature check · [Integer path counts](RANDOM_ORIENTATION.md) · [Verifier](quadrant_check.py) · [Control](quadrant_bounds.py)

**The independent series gives 0.26574190398625 for survival from two A and two B**, within the bounds from the 400-step calculation. It also explains why the inverse golden ratio is only the first term of the answer.

Hoang, Raschel and Tarrago study [harmonic functions for singular quadrant walks](https://arxiv.org/abs/2208.00477). Their compensation method constructs escape probabilities from terms that obey the interior step rule and cancel on the boundaries. Their [introductory example](https://arxiv.org/pdf/2208.00477#page=2) has three moves and a Fibonacci connection. Our two moves are different. We give the specialization and proof directly rather than assuming that all hypotheses of a general theorem apply.

## The two-move series

Start at (a,b) with positive integers. Each step is (+2,−1) or (−1,+2) with equal probability. Stop at either axis. A function x^a y^b equals its one-step conditional mean exactly when

    x³+y³=2xy.

Start with r₀=1 and r₁=(√5−1)/2. If x=rₙ, y=rₙ₊₁, choose z=rₙ₊₂ as the other positive solution of z³+y³=2zy. The cubic has roots x,z,−x−z. Therefore

    x z (x+z) = y³.

This equation has a unique positive z and z/y < (y/x)². In particular each successive ratio is smaller than the last and the series converges absolutely for a+b>0. The first terms after r₁ are approximately 0.197185755376, 0.0194597967614 and 0.000189342019409.

The escape probability is

    1 + Σ from n=0 to infinity of
        (−1)^(n+1) [rₙ^a rₙ₊₁^b + rₙ^b rₙ₊₁^a].

On either positive axis the terms telescope against the leading one. The origin is never entered from a positive starting pair. In the interior every term is harmonic, so the stopped value has constant expectation. The formula is uniformly bounded on these integer states since each bracket is at most 2rₙ. On paths avoiding both axes the two counts tend to infinity by the law of large numbers. There the formula tends to one. On the other paths it stops at zero. Taking the bounded limit proves the claim.

## Controls

The code uses a rationalized quadratic expression for z to avoid subtracting nearly equal numbers. The alternating tail is no larger than the first omitted bracket. The eight-term numerical check agrees with all six [rational probability intervals](RANDOM_ORIENTATION.md) and tests cancellation on nine boundary points. Floating-point agreement is a check on implementation. The identity rests on the argument above.

The first constant is selected by the initial kernel equation with x=1. Later constants follow a different recursion. Similar mathematics in a published walk gives a useful method, without identifying our table with a physical system or establishing any priority claim.
