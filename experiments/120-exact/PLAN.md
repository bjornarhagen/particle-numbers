# 120 · When exactly does a local rule give the permanent winding?

The four-mark witness of [110](../110-motifs/) suggests that well-separated groups can produce a whole family of windings. [117](../117-assemble/) tests this numerically and protects continuations from assembled late checkpoints. Here the goal is an implication from the **exact launch** to **all later times after a fixed decision time**, with a sharp minimum length of observation for a class of rings.

This plan precedes inspection of the new results in 117. It uses the known witness and fixes one selection rule for a challenge based on 117. That challenge will be a verification of a selected example. There is no random sample and no estimate of a success probability.

## Launch, groups and tests

Copy the fixed speed convention of [117](../117-assemble/PLAN.md). Use slots of width 4, A = 6/5, damping γ = 3/50, h = 1/q, d = 2/(5q). In one slot sample

    t = 2 min(x,1−x),    x = (j+1/2)/(4q),    f = t³(10−15t+6t²).
    p = 3/40,    μ = p mean(f),    V = p mean(f²) − μ².

For bit b the speed is s = A (b f−μ)/√V. Take u₀ = 1 and u₋₁ = 1−i d(1+dγ/2)s. The density used in this formula is **fixed**, even when groups or gaps change. This retains the nonzero mean speed of 117. Deleting a mark changes the energy and total charge. The comparisons with reflected groups preserve them.

| Group | Mark offsets | Shortest window | Forecast |
| --- | --- | ---: | ---: |
| B | 0, 6, 13, 16 | 17 | +1 |
| T | 6, 13, 16 | 11 | +1 |
| U | 0, 6, 13 | 14 | 0 |
| V | 0, 6, 16 | 17 | 0 |
| Z | 0, 13, 16 | 17 | 0 |

All groups occupy a common 17-slot interval. A prime on a label denotes reflection about its midpoint, x ↦ 16−x. The forecast for T asks whether the shortest asymmetric triple carries the original turn. This could fail if an extra mark matters.

1. Compute all five isolated groups at q = 8. Also compute B at q = 16. Each block has 209 slots. Place the interval at 96,…,112. The decision time is **150**. Record the winding at this time, its entire signed history and the minimum distance and energy bounds. Check protection of the isolated block. Keep failures at 150 in the score. Do not move the checkpoint.
2. Test assemblies of **exactly three** groups with arbitrary start spacings 209,…,464 slots. Include ties, every order and both orientations independently. First take the class containing only B and B′ on each grid. Then test the larger class allowing all five groups and their reverses on the coarser grid. Report the minimum observation lengths on every fully certified class. Require both single-group classes to give the predicted signed eleven-slot rule and the coarser deletion class to agree with that same rule. Even if the latter forecast fails, test the formula and lower bounds below.
3. As a separate power-matched comparison use B followed by T′ with start separation 209. Its reversal has T followed by B′. Repeat the two-group pattern three times with spacings 418,419,420 between successive pattern starts. These six groups are outside the three-group class. Check all pair counts, equality of word counts through thirteen, inequality at fourteen and distinctness up to rotation and reflection. Seek a separate guarantee for the two windings ±3(W_B−W_T). They need not differ.
4. As a test of the gap requirement use one compressed pattern from 117 at q = 8. The original pair in this test uses n = 1344 and the first two spacings g and g+1. Consider g = 27,…,32,34,36,40,48. Among stable pairs in 117 where X differs from +3 or Y from −3, take the lowest g then prefer X when both sides miss. Stability means resolved endpoints with agreement across all scheduled grids, no event after 120 and late chord distance at least .7. If there is no stable miss use g = 27, X. Disclose the selection. This uses prior numerical evidence to try to break the rule. Compare with the widely separated pattern of spacings 433,447,464 on the same side. Every individual word count at width eleven must still match. Check whether any winding difference holds from the exact launch. Use the same decision time whether the test passes or fails.

## Exact launch to a finite checkpoint

Use the [119 energy argument](../119-launch/PLAN.md#enclose-the-exact-trajectory). In particular let eᵢ be the error in a reference layer, vᵢ = (eᵢ−eᵢ₋₁)/d, P = −Δₕ+λ and Eᵢ = (‖vᵢ‖²+⟨eᵢ₋₁,P eᵢ⟩)/2. Use λ = 6,4,2 with switches at 20 and 40. Put

    a = 1−(d/h)²−d²λ/4,    U² = 1/λ+d²/(4a),    B₀ = max(1+λ,3M²−1−λ).

Then a > 0 and the pointwise error is at most √(2/h) U √Eᵢ. On lowering λ to λ′ multiply the energy-root bound by √(1+d²(λ−λ′)/(4a)). The radius M must cover the reference and exact current layers. Round the largest reference squared amplitude up on the 2⁻¹⁶ grid then add one grid step. Require this result below 256 and the pointwise error at most 2⁻⁸⁰ at **every** step.

Let Pᵢ = b₀−floor(2 max(0,i)/q) and Sᵢ = 2^Pᵢ. Start with b₀ = 1,152 bits and rerun at 1,664 then 2,176 only if the pointwise enclosure fails. Use 128 fixed bits as a deliberately weak control. Preserve failed attempts. As in 119 round the older initial imaginary coordinate to the nearest dyadic by exact comparison of rational squares, with ties towards positive infinity. The reference current coordinate initially has no error. Thus S₀√E₀ ≤ √(L/(8d²)). Each step rounds the full update once in each coordinate at the next precision. With l,r the neighbors, w the current value and y the preceding value, the expressions to round are

    q =  8      [6730w + 640(l+r) − 3994y − 10|w|²w] / 4006,
    q = 16      [13445w + 1280(l+r) − 7994y − 5|w|²w] / 8006.

The older layer may have one extra bit. Its integer coefficient is even. Use exact integer numerators and the same tie policy at every step. For an integer bound Rᵢ on Sᵢ√Eᵢ use

    Rᵢ₊₁ = ceil[(1+d B₀ U/√a) Rᵢ Sᵢ₊₁/Sᵢ] + ceil[(1+dγ/2)√(L/(4a))/d].

The last term covers every local rounding residual in acceleration units. Use upper square-root bounds on a 2⁻⁴⁰ grid for all multipliers, including the change of λ, and round the resulting bounds up to integers. For the compressed challenge one may compute the compact interval of 2g+18 active slots with 96 blank slots added at each end, using its own L. The remaining blank slots are inserted as below.

The finite stencil expands a 17-slot source by at most one grid index per tick on each side. The uniform background outside can be updated with a single value. This is an identity for the rounded recurrence, even when active values are also numerically equal to that background. Only trim regions justified by the stencil. At time 150 the reach is 93.75 slots. At least 2.25 slots at each end of each block are uniform in **both** final layers. The same locality holds separately for the exact recurrence.

Use [119's bilinear test](../119-launch/PLAN.md#how-many-zeros-intervene) on the reference positions rounded down to multiples of 2⁻⁴⁰ with a two-unit allowance in each component. Record all candidates. Require resolved signed counts to reproduce the winding of the spatial polygon. A transient counting failure does not invalidate an independently proved terminal winding.

## From one block to permanent turns

Round the final two reference layers to nearest multiples of 2⁻⁴⁰. The exact trajectory lies within 2⁻⁴⁰ in complex modulus at each vertex because 2⁻⁸⁰ + 2⁻⁴⁰/√2 < 2⁻⁴⁰. Compute the exact winding, a lower chord bound and an upper half-step energy using the [115 box argument](../115-protect/PLAN.md#tests). Use its original rational margins and both sufficient bounds.

The exact state of any separated assembly through time 150 consists of copies of the exact blocks, optionally reversed, with extra slots from the common uniform background. The two rounded layers have the same property. For each join the departing block's last edge ends at exactly the same rounded coordinates as before. Its box error estimate allows arbitrary deviations at either endpoint inside the prescribed radius. Thus the upper energy for the full circumference may add the upper energies of its parts, including one bound per extra uniform slot. Winding adds and the minimum chord takes the least value.

For each class take the worst upper block energy and least lower chord among its allowed groups. Enumerate **every total length** in 627,…,1392 slots and every possible absolute winding from the signed sums of three block windings. This checks even combinations whose occurrence is uncertain. To claim the full class require every test to pass, including the box radius needed to preserve winding under interpolation. No independence assumption enters this calculation.

## A sharp length if protection succeeds

For each triple j in T,U,V,Z count occurrences of its taps minus occurrences of the reversed taps. Use every starting position and require the selected bits to be one. Other bits are unrestricted. Call the result cⱼ. Define c_B in the same way for all four taps. These are linear functions of the histograms of consecutive words. No test of width 17 or shorter can touch two groups in the separated class.

For B and B′ alone, if W_B ≠ 0 then W = W_B c_T exactly. In B the only triple of span eleven has the orientation of T. In B′ the sign reverses. No histogram through width ten can distinguish a pattern of all B from one of all B′ at the same starts. Every such word sees at most two marks and the full pair counts agree. Use three distinct spacings to exclude a global reflection.

For the deletion class the universal formula is

    W = Σⱼ Wⱼ cⱼ + (W_B − Σⱼ Wⱼ) c_B,     j = T,U,V,Z.

Each triple contributes only its own signed count, and B contributes one of each. The longest span with nonzero coefficient is sufficient. To see that it is necessary, compare three identical triples against their reflections for each nonzero Wⱼ. For any shorter window the word counts agree. This leaves only one case where a further lower bound may be needed. If the last coefficient is nonzero and W_V = W_Z = 0, compare B,T′,U′ with B′,T,U. Through width sixteen no word sees both endpoints of B. In that range the histogram of B equals the sum for T and U minus that for their shared pair at 6 and 13, using the same block size. The pair has a reflection-invariant histogram. Hence the two three-group histograms agree through sixteen while the signed windings differ by twice the last coefficient. This proves minimality even for arbitrary nonlinear processing of the histogram. The identically zero rule requires no samples.

## Records and replay

Save all attempts in `controls.csv`, terminal tests in `trials.csv`, step bounds in `envelope.csv`, two rounded layers in `states.csv`, bilinear candidates in `patches.csv` and assembled decisions in `classes.csv`. The fast checker can verify the geometry, bounds and late tests given the recorded trajectories. Require independent `--replay` of the high-precision states to verify the full computation. No statement about a continuum solution or a different grid follows.
