# Reusing a record more than once

Experimental · [Mechanism](RECORDS.md) · [Network](records.py) · [Several stages](reuse.py) · [Separate impulse check](tails.py)

**A fixed network can multiply a running result by a sequence of independently prepared collision results.** It works for any specified finite number of stages with sufficient precision, length and copies. The running result occupies more sites as the calculation grows. We supply a fresh pair of recording groups for each new multiplication and coefficient of the running result.

## A test of substitution

Use three independent source paths computing

    A(1+x),     Cx,     E·1.

Choose A, C and E independently as 1 or 3+x. All eight launches have the same signed result at −2, namely 2. At 1 the final readings are 2, 8, 32 or 128. The complete coefficient lists were tested at every stage. Replacing a middle zero by 2+x in another run kept the signed result zero and changed the other result from 0 to 12.

| Test | Ticks | Masses | Bits in sufficient grid denominator |
|---|---:|---:|---:|
| Six factors, every coefficient, degree 1 and capacity 4 | 47 | 8,736 | 225 |
| Six factors, evaluation at −2 in the links, capacity 3 | 43 | 2,572 | 206 |
| Eight factors, evaluation at −2 in the links, capacity 3 | 45 | 3,737 | 822 |

The last two tests preset one reading. In the first, both readings are applied to the same result. The bit counts are for one denominator alone. They omit the integer part of a position, intermediate arithmetic, the wiring and all other memory. They are sufficient bounds for this design. We have no lower bound of this size.

## Timing

Fix L≥1 multiplication stages beyond the independent source products. Let d≥0 and K≥1 bound the source degrees and counts. Allow R≥0 extra read ticks. Choose

    e=4d+2K+8,     s=e+L+R+3,     t₀=s+e,     T=t₀+L+R.

Each arithmetic path has half-width T+2d+4. Each detector line has 2T+5 sites from 0 onward. Its tap is at s. All links exist from launch. At t₀ each unperturbed detector carries the complete coefficient record because its transported sum includes ticks 0 through e−1. The coefficient differences stay constant for the required later rows, although individual positions can move.

For stage j starting with j=1, use a fresh independently recording set of X lines. Each tap receives the [oriented forces](RECORDS.md) from the positions of the preceding result Y. On each of these fresh X lines there is one interaction location for this stage. Y can occur at many locations, including both s and s+2. Its weights are used in the new offsets. A valid output of this stage is available at t₀+j. The spatial subtraction removes its earlier impulses. A tap interaction cannot reflect back into that subtraction in time because 2s>T. The remote end is even farther away.

## Keeping reactions small enough

All unit masses receive equal and opposite pair impulses and then drift. The scales Sⱼ are positive integers. A unit at level j is 1/Sⱼ of a physical position or unit-time velocity. All values are stored in the final, finest units. Rounding is to nearest with ties away from zero.

1. Let F be the largest number of detector lines attached to any path site. Set S₀=1+4FKT(T+1). Apply the [original path force](PROBES.md) to physical gaps. The endpoint of a detector receives nearest((path position−endpoint position)/8080) divided by S₀.
2. At stage j let Dⱼ be the maximum incident edge count in that stage and b the greatest absolute offset. In units of the preceding grid set C=2(KT+1)Sⱼ₋₁/S₀. Round the difference in these units. The magnitude of the recentered cubic on |h|≤C is bounded by H=2g(C+b). Set Sⱼ=Sⱼ₋₁(1+16TDⱼH). Apply the integer result of the recentered cubic divided by Sⱼ.
3. The ordinary linear links on the detector lines use the exact physical difference at full precision, with no rounding.

To prove this works, prescribe the endpoint impulses from the ideal collision paths. Solve the linear lines. Now prescribe the first layer of oriented impulses using these trajectories. Superpose their responses, including the equal reactions on Y. Repeat with each finer set of links. This is a proof device. The simulator updates all layers together from the same row.

A unit impulse on a detector line gives at most one displacement unit through T updates. The image at the near free end has opposite parity to the direct impulse. The other end cannot return in time. The initial endpoint-driven motion has magnitude at most KT/S₀. The displacement from all impulses at level j on a given line is bounded by TDⱼH/Sⱼ < 1/(16Sⱼ₋₁). Scales grow by at least a factor 17. The whole tail beyond any level i is therefore less than 1/(15Sᵢ). This also proves inductively that the proposed tap differences are inside C at every new layer. Their coarser parts are integer multiples of 1/Sᵢ. Even two tails cannot change a rounded decision on that grid.

Path recoil at each site is at most FKT(T+1)/(2S₀)<1/8. The proof for the [weak probes](PROBES.md) applies. The original path forces are unchanged. Detector displacements have magnitude at most (KT+1)/S₀. Thus the endpoint impulse decisions also agree with those prescribed. The proposed combined trajectory satisfies every actual update and is unique.

## Reading successive levels

The unperturbed source gain is 2 in S₀ units. If the previous gain in its own units is G, then stage j gives gain

    24 (Sⱼ₋₁/S₀) G

in Sⱼ units. This follows from 12 for the oriented product and 2 for the fresh X source, expressed in the preceding grid. The output weights themselves remain integers summing to zero. They combine readings on the two copies at two spatial positions. The next interaction uses those weights without a stored external answer. At an intermediate level the exact statement concerns positions rounded per tap at that level. The position in finer units can include nonzero recoil. The final level needs no additional rounding.

This induction covers a sequence of products with fresh collision records. It leaves open indefinite reuse of one finite apparatus, robustness to timing shifts and the behavior of more general reciprocal networks.
