# A smaller state with a different final test

Experimental · [Linear lower bound](ZERO.md) · [Circle checks](zero_test.py) · [Angle search](angles.py)

**Two real coordinates suffice for a finite sequence of binary multiplications if the last step can compare distances.** This changes what the observer is allowed to do.

Start with a unit vector in the plane. Rotate it by 2π/(N+1) for every zero. A one does nothing. At the end of N steps the product is one exactly when the vector is back at its starting point. The nearest different result is at distance 2 sin(π/(N+1)). Errors of Euclidean length strictly below half that distance can be tolerated by a nearest-class test. Counting by rotations is an established automata idea. Compare [Ambainis and Freivalds](https://arxiv.org/abs/quant-ph/9802062). This example is deterministic classical geometry.

## A sharp limit in one plane

Allow a different rotation angle for each time and symbol. Subtract the known all-one rotation. The resulting angle at each zero is the difference between the two symbol angles. Place the N+1 cumulative sums of these differences, including zero, on a circle. Two lie within circular distance 2π/(N+1). The contiguous block of zeros between those two prefix indices, with ones elsewhere, produces a final vector at most 2 sin(π/(N+1)) from the all-one result. The uniform construction attains the bound.

## Several planes

Take k equal-amplitude planes, total vector length one. Choose the smallest integer m with mᵏ>N. In plane j from 1 to k, rotate by 2π/mʲ for each zero. For any count h from 1 through N, choose the first j for which mʲ does not divide h. The displacement is at least 2 sin(π/m)/√k in that plane. For N=1024 the one-plane safe radius is about 0.00307. With four planes the tested radius is 0.25.

This buys a tradeoff between width and measurement precision. The output is a decision about a sequence of bits. There is no continuously readable scalar product on the plane, and running past capacity eventually wraps a nonzero count to the starting position. A longer calculation that needs a numerical input must include the cost of making that decision available.
