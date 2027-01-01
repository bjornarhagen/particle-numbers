# Which part of the spring determines the product?

Experimental · [Record interaction](RECORDS.md) · [Integer test](force_choice.py) · [Independent rank check](force_rank.py)

**In this particular two-copy design, the gain fixes the cubic coefficient of an odd integer force. It leaves the linear stiffness free.** Even complete tests of integer offsets can miss differences between smooth forces.

## A necessary condition

Let g be a function on the integers. Place opposite unit offsets on the two copies of a tap and subtract the response at rest. The difference they see at displacement h is

    D(h)=g(h+1)−g(h−1)−g(1)+g(−1).

Require the recorded output to equal k(x₁−x₂)(y₁−y₂) for every pair of integer position lists of length two. The output in this wiring is

    D(y₂−x₁)+D(y₁−x₂)−D(y₁−x₁)−D(y₂−x₂).

Set x₁=1, x₂=0, y₁=h+1, y₂=h. Then D(h−1)−2D(h)+D(h+1)=k. Therefore D(h)=(k/2)h²+lh because D(0)=0. This is also sufficient by direct expansion.

For odd g, D is even, so l=0. The recurrence

    g(h+1) = g(h−1)+2g(1)+(k/2)h²

starting from g(0)=0 and g(1) fixes the whole grid. Its solution is

    g(h) = (k/12)h³ + (g(1)−k/12)h.

At gain 12 both h³+4h and h³+99h work. Replacing the cubic by a fifth power fails. Clipping at amplitude four fails on some inputs with coordinates only three units from the origin because a difference and an offset can be larger than either coordinate.

## What is invisible?

If oddness is dropped, the general solution on the grid adds an arbitrary quadratic term, constant and multiple of (−1)ʰ to the free linear term and prescribed cubic. A quadratic contributes the linear term in D. The homogeneous equation for the remaining freedom is period two after removing a linear function. For fixed gain the separate matrix test finds four free parameters, falling to one under oddness. These freedoms describe grid data within the tested stencil.

Real forces can hide more. Add sin(πh) to h³+4h. The result is still odd and strictly increasing because its derivative is at least 4−π. The perturbation vanishes on the integer grid and cancels in D even at arbitrary real h with integer offsets. An offset of one half exposes it. The period comes from the difference between the two probes. No physical significance for π follows.

This is a statement about a specific way of subtracting two shifted laws. If the two oriented links can be designed independently, only their difference enters the test. For example a common term cancels. Even with the prescribed form, the finite network visits only finitely many spacings. Its success cannot establish a universal force law.
