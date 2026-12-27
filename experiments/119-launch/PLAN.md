# 119 · From an exact launch to a permanent winding

Can we prove the winding selected by the wave, starting before **any** of its zeros? [115](../115-protect/) can protect a pair of late numerical layers. Its argument alone leaves open whether the exact evolution from the launch ever reached that pair. Here we bound every rounding error from the start. The target is the exact discrete equation on a specified mesh.

## Four cases fixed from 103

[103](../103-neighborhoods/) previously observed the following results in floating point. We seek verification on the same mesh. These cases were selected because of the contrast.

| Label | Pair and side | Marked slots | Expected winding |
|---|---|---|---:|
| A | 16 X | 0 1 6 10 12 19 | 0 |
| B | 16 Y | 0 6 7 12 16 25 | +1 |
| C | 19 Y | 0 2 5 12 20 23 | 0 |
| D | 19 X | 0 2 5 9 12 21 | 0 |

Compare A against B, and C against D. The second comparison reverses the order used in 103. The two signed differences of cyclic word histograms coincide through width seven. At width seven both equal the [eight-word difference](../104-detectors/). They first disagree at eight. Verify all those statements and matching ordered pair counts within each pair. This gives a test of the seven-slot explanation. If all four winding claims pass, a sum of a common local function on seven or fewer neighboring slots cannot reproduce the final windings. The true contrasts then differ by one, so any such predictor in real units misses at least one winding by at least 1/4. This only tests real **linear combinations of word counts**. The local function itself may be arbitrary. Nonlinear processing of the histogram or rounding the final sum would be a different question.

Use L = 216, h = 1/16, d = 1/40, γ = 3/50, and 27 slots each 8 units or 128 cells wide. This is setting 10, time mesh of 103. In a marked slot the initial pulse is

    t = 2 min(x, 1−x),  x = (j+1/2)/128,  0 ≤ j < 128,
    f = t³ (10−15t+6t²).

Set f to zero in an unmarked slot. For the whole grid take μ = mean(f), V = mean(f²)−μ² and initial speed s = (11/5)(f−μ)/√V. The time layers begin at

    u₀ = 1,   u₋₁ = 1−i d (1+γd/2) s.

Use the centered [72 recurrence](../72-slips/ring.cpp) in exact arithmetic. Evolve a reference trajectory to time 150, or 6,000 steps. Seek a [115 certificate](../115-protect/PLAN.md) at that checkpoint. Keep failures visible.

The previous floating-point records in [103 changes](../103-neighborhoods/changes.csv), rows 4894, 4895, 4931, 4930 in that order, suggest another test. The first nonzero pair contrast is +1 on **both** pairs at tick 967 (time 24.175). The two contrasts themselves first disagree at tick 1,157 (time 28.925). Check those timings from the certified signed zeros. Compare the positive and negative counts and last active ticks too. In this order the earlier sign totals were (86,86), (85,84), (95,95), (94,94) and the last ticks 1,688, 1,652, 1,873, 1,606. The earlier code used two triangulations. A disagreement about individual counts would need explanation even if the net winding agreed.

## Enclose the exact trajectory

For vectors use the real inner product weighted by h and norm ‖·‖. Write eᵢ for approximate minus exact displacement, vᵢ = (eᵢ−eᵢ₋₁)/d, zᵢ = (vᵢ₊₁+vᵢ)/2, and mᵢ = (eᵢ+eᵢ₋₁)/2. For λ > 0 introduce the positive operator P = −Δₕ+λ and

    Eᵢ = ‖vᵢ‖²/2 + ⟨eᵢ₋₁, P eᵢ⟩/2
       = ‖vᵢ‖²/2 − d² ⟨vᵢ, P vᵢ⟩/8 + ⟨mᵢ, P mᵢ⟩/2
       ≥ (a ‖vᵢ‖² + λ ‖mᵢ‖²)/2,    a = 1−(d/h)²−d²λ/4.

Here ‖−Δₕ‖ ≤ 4/h² by the difference inequality. Use λ = 6 for steps starting before time 20, 4 from 20 to below 40 and 2 thereafter, so a > 0. At a decrease from λ to λ′ multiply the old bound on √E by an upper bound on √(1+d²(λ−λ′)/(4a)). This follows from the second line, discarding the decrease in the midpoint term.

Cauchy–Schwarz applied to mᵢ+d vᵢ/2 gives

    ‖eᵢ‖ ≤ √(2Eᵢ) U,   U = √(1/λ+d²/(4a)).
    max_j |eᵢ(j)| ≤ √(2/h) U √Eᵢ.

The force is F(u)=(1−|u|²)u. On a disk of radius M, the real derivative of F+λI has eigenvalues 1+λ−|u|² and 1+λ−3|u|². Its operator norm is bounded by B = max(1+λ,3M²−1−λ). The disk must enclose the reference and true current layers.

The error equation is

    (vᵢ₊₁−vᵢ)/d + γzᵢ + P eᵢ = Rᵢ
    ‖Rᵢ‖ ≤ B ‖eᵢ‖ + ‖ρᵢ‖,

where ρ is the local rounding residual in acceleration units. Pairing with d zᵢ gives Eᵢ₊₁−Eᵢ = d ⟨zᵢ, Rᵢ−γ zᵢ⟩. Bound ‖zᵢ‖ by (√Eᵢ₊₁+√Eᵢ)/√(2a). Dividing by the sum of square roots, or treating the zero case directly, gives

    √Eᵢ₊₁ ≤ (1+d B U/√a) √Eᵢ + d ‖ρᵢ‖/√(2a).

Only the **current** displacement requires a radius hypothesis for this step. Start with the exact u₀. At each step require the preceding bound on the pointwise error to be at most 2⁻⁸⁰. If the squared reference magnitude stays below 256, take M² as its observed maximum rounded up on a 2⁻¹⁶ grid, plus one grid unit. This covers the error since 32·2⁻⁸⁰ + 2⁻¹⁶⁰ < 2⁻¹⁶. Any failed test breaks the induction and disallows a certificate from that run.

### Every arithmetic operation that matters

Let Sᵢ = 2^qᵢ with qᵢ = p−floor(max(i,0)/5), starting at p = 1,536. Use signed integers for real and imaginary parts in units 1/Sᵢ. Lowering the precision gradually saves work because errors introduced near the end have less time to grow. If the bound fails, rerun that whole trajectory with 512 more initial bits, stopping at 2,560 bits. Keep the failed attempts in the records.

Round the imaginary part of u₋₁ to nearest by comparing the exact rational square of its scaled magnitude to squared half-integers. Its component error is at most 1/(2S₀), so E₀ ≤ L/(8d² S₀²). Round every subsequent coordinate only once per step, to nearest at the next scale, with ties towards positive infinity. In terms of exact reference values w and its neighbors l,r and preceding value b, the point to round is

    [13445 w + 1280 (l+r) − 7994 b − 5 |w|² w] / 8006.

These integers follow by multiplying the centered update by 8,000. Every product and division before rounding can be done with integers. Taking a floor just inside an outer floor after addition of integers and division by a positive integer leaves the result unchanged. This permits a right shift of the cubic term. A residual in one complex vertex has magnitude at most (1+γd/2)/(√2 d² Sᵢ₊₁). Thus the addition to Sᵢ₊₁√Eᵢ₊₁ is at most (1+γd/2)√(L/(4a))/d.

Maintain an integer upper bound on Sᵢ√Eᵢ. Round the initial square-root bound and the residual addition up to integers. Round d U/√a, √(2/h) U and the change-of-λ multiplier upwards to multiples of 2⁻⁴⁰. After a change of λ and after each growth step including the scale ratio Sᵢ₊₁/Sᵢ, round the resulting energy-root bound upwards to an integer. Use exact integer square roots and upper rounding throughout.

## How many zeros intervene?

At every step classify the bilinear space-time cells. For this purpose round reference coordinates **down** to units of 2⁻⁴⁰. An error of two such units per real component encloses the true field. Use the cyclic order

    previous j, current j, current j+1, previous j+1.

A strictly positive common projection of all corners excludes a zero throughout the patch. First try the coordinate directions, then corner vectors and normals to the six lines through pairs of corners. For direction n and component error δ require every dot product to exceed δ(|n₁|+|n₂|).

For the other patches require all four consecutive position determinants to have one strict sign and all four corner Jacobians to have that same sign. For a determinant of vectors a,b whose coordinates can move by ε, allow ε(‖a‖₁+‖b‖₁)+2ε² of error. Use ε = δ for the positions and 2δ for the Jacobian columns built from differences.

Each boundary increment of argument then has the same sign and lies strictly between zero and π in magnitude. Their sum must be a multiple of 2π, hence ±2π. This forces a zero. The Jacobian determinant of a bilinear map is affine in the two parameters, so the four strict Jacobian signs imply invertibility of the derivative everywhere. A bilinear map's difference between two points equals its derivative at the midpoint applied to their difference. This proves uniqueness. Subdivide undecided patches into four equal rectangles, up to depth eight. Use exact interpolation of the rounded vertices and the same component allowance on every subrectangle. Mark an unresolved cell if any test still fails.

Also record a lower chord bound for every incoming time layer. Cap the minimum of the rounded polygon at 2⁻⁸. Use exact chord projections near zero, then round the minimum down to the nearest 2⁻⁴⁰ unit and subtract three such units for the component errors. Clamp a negative lower bound to zero. These per-step records allow later tests of how far a launch mark could affect the winding.

The oriented cell boundaries cancel on shared edges. When every cell is resolved, signed counts through each step give the winding of the exact current layer. The first layer has winding zero. Compare the final count with an independent calculation on the spatial polygon. This tests the proposed mechanism and the discrete interpolation. The terminal certificate is separate and does not require a successful count of transient zeros.

## From the last two enclosures to all future times

Round both final reference layers to the nearest multiples of 2⁻⁴⁰. The true complex error per vertex is at most 2⁻⁸⁰ + 2⁻⁴⁰/√2 < 2⁻⁴⁰. Apply [115's rounding-box argument](../115-protect/PLAN.md#tests) with this last radius, using exact winding, lower chord and upper half-step energy. Use both 115 tests, with the stated strict margins. Require at least one to pass on each of the four jobs for the full conclusion. This concerns a specific discrete grid and time step. No limit to a continuum, persistence under arbitrary perturbations, or guarantee about a floating-point implementation follows.

## Controls and reproduction

* With fixed 128 bits on each job, test the pointwise requirement until it first fails. Expect the estimate to be insufficient before 150. This would show only that the bound is conservative at that precision.
* Start from the **rounded** initial pair as exact data. Check that the first step on this pair really has a nonzero rounding residual. Without this residual the error bound would incorrectly stay zero.
* Reflect the final states in space and check for the opposite winding and the same certificate. For the even pulse, reflection of the initial pattern reverses the exact trajectory in space by uniqueness of the recurrence. This is an identity check.

Save job summaries and final test values in `trials.csv`, per-step amplitude ceilings and error bit lengths in `envelope.csv`, final two layers in `states.csv`, cell witnesses in `patches.csv`, and the separate controls in `controls.csv`. A fast checker will audit these records, the bound propagation conditional on the stated maxima and the terminal tests. Full verification additionally requires replay of the integer trajectories, using a separate implementation of the rounding and update. Exact error propagation depends on the reference arithmetic, including its local maxima. Reading the summary tables alone cannot check that part.
