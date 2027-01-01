# Three zeros that can turn the next wave in different directions

Experimental · [Current equation](CURRENTS.md) · [Spin model](SPINS.md) · [Exact grid](loops.py) · [Refinement](loop_grid.py)

**Returning to the starting point is a weaker test than undoing the motion.** Use x,y for unit steps along two internal axes and X,Y for their negatives. Send one right-moving sequence through a weak left-moving probe initially pointing along x. All three preparations use the same four steps. Each component totals zero. Their durations and integrated squared currents agree.

| Sequence | Signed area inside the path | Limiting probe direction |
|---|---:|---|
| xyYX | 0 | x |
| xyXY | 1 | −y |
| yXYx | 1 | −z |

The last two trace the same square from different corners, translated to start at the origin. Their signed planar areas agree as well. A single fixed sensor can distinguish all three by taking the dot product with (1,2,3). The weak limits then give 1, −2 and −3.

## A finite probe in the continuous model

Use the [two-current equations](CURRENTS.md) with κ=π/2. Give each leg one unit of the s coordinate and a constant current a of unit length. Take the initial probe L=δ e₁ over 0≤y≤1. Piecewise constant currents use the same integral equations on each rectangle. Collinear smooth legs of the same areas can be substituted, by applying the change of variables on each leg.

The current L retains length δ. Thus |R−a|≤κδ throughout each leg. At limit zero strength the normalized probe solves ∂s b=κ a×b. One unit step rotates it by a quarter turn about a. Composing those rotations gives the table.

For finite positive δ, subtract this linear rotation from the equation for L/δ. The forcing has norm at most κ²δ. The remaining homogeneous motion preserves length. Integrating over all four legs bounds the final vector error by 4κ²δ, uniformly across the probe and hence also for its normalized integral. At δ=1/100 this is below 0.099. The scalar error after projection onto (1,2,3) is below 0.371, so the three ranges remain disjoint. The first sequence cancels exactly. It retraces every step.

## Discrete comparison

In the [rational grid](SPINS.md) one whole leg is a single update. At infinitesimal probe strength the normalized change solves b′−b=(κ/2) a×(b′+b). Thus κ=2 gives a quarter turn on this coarse grid. We use this value for the exact fraction check of all 24 permutations. The discretization uses a different finite-step angle from the continuum. A separate refinement check uses κ=π/2 and divides each leg into 16 through 128 increments.

These examples motivate keeping track of the order of changes in a particle number. The mathematical theory of path signatures describes order by iterated integrals. [Hambly and Lyons](https://annals.math.princeton.edu/2010/171-1/p02) characterize when bounded-variation paths have the same full signature. We have only tested a particular physical reading. We have no conclusion that one such probe recovers a full signature.
