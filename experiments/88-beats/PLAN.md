# 88 · When do two interacting clouds return together?

[85](../85-rays/) paired directions at equal numbers of breaths in **separate** simulations. Here two clouds occupy one box and evolve together. Watch the right cloud at the instant the left one finishes each turn. Can a ratio we deliberately set at launch make both directions return together? Is a prime target any more accurate than a nearby composite? Do repeated returns stay on schedule?

We follow the fast internal directions, separately from the slower breathing modes of [65](../65-coupling/). The test measures returns over a finite time. It cannot establish long-term locking.

## Set the target before launch

Use the axially symmetric equations, initial layers, box of radius 48 and axial half-width 80, damping and ledger of [71](../71-tails/). Start both centers at rest with no breathing push. Prepare stationary profiles at radial spacing 1/16 and radius 128. Let wₗ = 0.984. Set wᵣ = wₗ(1 − 1/n) for each of four matched pairs of **requested** return counts.

| Prime n | Composite n |
| ---: | ---: |
| 97 | 91 |
| 101 | 95 |
| 109 | 115 |
| 113 | 119 |

Each pair differs by six and both columns average 105. The continuum rigid rotations would return together after n left turns. For two untuned controls set wᵣ = 0.974 and 0.975 and use the nearest integer to wₗ/(wₗ − wᵣ) as a reference target. In every case also predict the grid-corrected period from the imposed rates alone. For step d and positive magnitudes of rotation,

```text
Ω(w,d) = 2 asin(wd/2)/d
T₀ = 2π / (Ωₗ − Ωᵣ)
K₀ = T₀ Ωₗ / (2π).
```

## Runs and challenges

* On each grid (h,d) = (1/2,1/5) and (1/3,2/15), run all ten targets with separation 48 and 40, both directions rotating positively with zero initial offset. Run the left and all ten right profiles **separately** at the positions for separation 48. Assemble a comparison from these isolated readings at matched physical times. This removes the requirement that an unperturbed numerical profile rotates exactly at its prescribed rate.
* At separation 48 add right starting angles +π/2 and −π/2 for targets 97 and 91. Also keep angle zero and reverse only the right rotation for these two targets. For opposite rotations the relative **physical** angle advances roughly at the sum of the rates. The comparison clock below still subtracts their absolute advances. The opposite rotation changes the actual interaction.
* Run through 960. Extend 97, 91, 109 and 115 at both separations through 6,720, including the corresponding four isolated right profiles and the isolated left. Extend all phase-offset and opposite-rotation challenges on these grids too. Seek eight beats. Keep missing events and loss of concentration visible.
* At (1/4,1/10) repeat the first 960 for 97 and 91 at both separations, the +π/2 and reversed challenges at 48, and the corresponding three isolated controls. This gives 85 physical launches in all. No target count, damping adjustment or subsequent nudge enters the evolution.

## Two measurements at the same instant

Average the two complex field values on either side of each launch center at the innermost radial cell. Follow their phases from launch, sampling every 1.2 time units and unwrapping by nearest increments. Let L(t), R(t) be advances in turns with signs adjusted for the respective initial directions of rotation. Use B(t) = L(t) − R(t). A full beat occurs at the first upward crossing of B = 1, then 2 and so on. Report recrossings. At every whole left turn k, interpolate the common instant tₖ and both readings linearly in unwrapped phase. The angular miss from the original right direction is the distance of B(tₖ) from an integer.

Also measure whether the **fields** return. Use both balls of radius 12 around the fixed launch points. Compare the current complex field v with its initial value using

```text
D²(t) = sum volume |v(t) − v(0)|² / sum volume |v(0)|².
```

Sum over both balls. No shifting, rotation or fit to the final fields is allowed. Interpolate the total powers linearly. For each complex overlap with its launch field, remove the fast factor exp(±it) before linear interpolation, then restore it at the common instant. Compute D from the two overlaps and powers. This tests the complex field in the balls, not the whole state or its velocities. Use the same rule on the two isolated controls. Check interpolation against every solver step in the extra h = 1/4 trials.

Check both charge ledgers including midplane transfer and the total energy ledger with work and the discrete defect through each saved interval, requiring absolute errors below 10⁻⁷. Record net charge crossing the plane separately. Every 24 time units require each occupied side to have peak power above 0.04 in the undamped interior and its power-squared centroid at least 10 units from the midplane on its own side. For pairs require the midpoint power below 1% of the weaker peak. At every phase sample require center magnitude above 0.05 and signed increments strictly between zero and 0.9π for the direction being measured. A failure makes comparisons from that time onward unresolved. Keep failed cases in denominators.

## Tests that can fail

1. **First beat.** Predict the nearest whole left turn to the first beat by rounding K₀. Also ask whether the requested n minimizes |B(tₖ) − 1| over k in [0.75n,1.25n]. Score both against all eight tuned launches at each separation on each main grid. For an accurate schedule require at least six of eight correct for each comparison at each setting. Require D(tₙ) below 0.10 in at least six of eight to claim the field returned close to its initial shape at that time. Report the untuned controls separately.
2. **Prime comparison.** Use e = n |B(tₙ) − 1|, approximately the timing miss in left turns. For each tuned pair compare e at the composite with e at the prime and subtract the same difference measured on the two isolated controls. Require a prime advantage of at least 0.25 turns for every pair at separation 48 on both main grids, with the same sign of the raw advantage at 40. Report the unadjusted differences and the effects of the phase and orientation changes. This narrow challenge tests sensitivity to a number we supplied.
3. **Predict later beats without refitting.** For each long run let Tⱼ be the time of beat j and Kⱼ = L(Tⱼ). Predict Tⱼ = j T₁ and Kⱼ = j K₁ for j = 2 through 8. Require each time error below 0.10 T₁ and each count error below 0.25 turn. Report the two tests separately. Compare with j T₀ and j K₀ and with the isolated observations. Report the shape distance and angular error at the repeated **same index** jn even if the actual beat has drifted elsewhere.
4. **Resolution.** In the shared first-beat cases compare K₁ and D(tₙ) across three grids. Call a numerical value stable if h = 1/3 and 1/4 agree within 0.25 turn for the count and 0.01 for D. Require differences below 0.01 turn and 0.005 in D when refining the measurement interval alone at h = 1/4.

The grid repeats, coupled histories and their derived events are related measurements. We will report absolute errors and individual failures. Near equality of two clocks over this interval does not imply that the field generates a preferred prime.
