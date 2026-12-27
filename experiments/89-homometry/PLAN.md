# 89 · Can two launches with the same two-point statistics leave different integers?

Freeze these tests before the new runs. [83](../83-thresholds/) showed that two velocity profiles with equal energy could leave different windings. Here we also match **every Fourier power** and **the distribution of pairs of initial velocities at every separation**. Can the field respond to information hidden by all these measurements?

## What the geometry supplies

Divide a periodic line into N equal slots. Put one copy of a pulse in each of four marked slots. Counting every ordered pair of marks gives a list of cyclic separations with multiplicities. Two sets with the same list are called homometric. The 12-slot example is also a pair of chords with identical interval counts in [Callender and Hall's handout](https://myweb.fsu.edu/ccallender/z-relationhandout.pdf#page=1).

| N | Set A | Set B |
| ---: | --- | --- |
| 8 | 0, 1, 2, 5 | 0, 1, 3, 4 |
| 12 | 0, 1, 4, 6 | 0, 1, 3, 7 |
| 13 | 0, 1, 3, 9 | 0, 2, 5, 6 |

Verify the lists, exclude rotations and reflections of the slot patterns and compare **all** ordered triples of offsets. Keep the 8-slot pair separately identified because one mask is a translated complement of the other. Count every four-mark mask on each ring and report how many have a partner beyond rotation or reflection.

For a binary mask b, write C(j) = Σ b(i)b(i+j). At any fixed within-slot position, the second point displaced by a fixed distance lies at a known position in a slot j places away. The counts of the four binary pairs are C(j), 4−C(j), 4−C(j) and N−8+C(j). Thus every joint distribution of two velocity readings matches. This covers nonintegral slot displacements as well. The autocorrelations match, so their Fourier transforms give equal powers. Also check discrete powers directly for every pair of full launches. Require maximum discrepancy below 10⁻¹¹ times maximum power and equal sorted initial values.

On 13 slots every nonzero ordered difference appears once. Four marks with this property require N = 4×3+1. For every nonconstant slot Fourier mode the unnormalized power must be 4−1 = 3, since the nontrivial roots of unity sum to −1 after omitting the unit term. This calculation is for the slot mask. The velocity spectrum also contains the pulse shape. Check that multiplication of the slot labels by two modulo 13 maps A to B and preserves the power while changing spatial order. As a countercheck, enumerate all five-mark masks on **21** slots for the same one-of-each property. A composite example would disprove the suggestion that such coverage requires a prime. These are geometry tests before any field evolution. There is no assumption that primality itself controls a wave.

## Inputs and controls

Use [72's damped complex wave](../72-slips/PLAN.md) with u = 1 and u_t = i s at launch, zero initial winding and no later inputs. Use the same spatial and time differences. The physical slot length D is 8 or 16. The circumference ND changes, so compare A and B on **the same ring**. At x = (i + 0.375)h write z for its fractional position within the slot, from 0 to 1. A pulse p(z) rises from 0 to 1 as Q(z/α), then falls to 0 as Q((1−z)/(1−α)). Use

```text
C(t) = 3t² − 2t³
Q(t) = 10t³ − 15t⁴ + 6t⁵
H(t) = 35t⁴ − 84t⁵ + 70t⁶ − 20t⁷.
```

Take cubic C and seventh-degree H with α = 1/4, quintic Q with α = 1/8, and symmetric Q with α = 1/2. The first two vary curvature at fixed rise length. Compare the RMS second derivative of each unscaled pulse in physical space. This changes the wave profile on a periodic line. There is no imposed curved geometry in the equation.

For a subset S of marks use

```text
μ = (4/N) mean(p)
σ² = (4/N) mean(p²) − μ²
s = strength × (b_S p − μ)/σ.
```

The means use all samples of one slot. The **full** launches have mean zero and the same RMS and energy. Keep the same background and gain on every smaller subset. Removing a pulse then affects only its own slot, though the total charge and energy can change. Do not recenter or rescale these sublaunches.

* Take γ = 0.06 and 0.16. Use RMS strengths 0.4, 0.7, 1.0, 1.3, 1.6, 1.9, 2.2 and 2.6. This gives 384 matched pairs of conditions, including all four pulse shapes.
* Use h = 1/8, 1/16 and 1/32 with d = 0.8h. Evolve every proper subset of each pattern to 320, reusing exact slot translations only. Generate and save all forecasts before running the full patterns. Evolve each full pair through 640.
* Repeat every full launch at h = 1/16 with d = 0.4h. Also repeat at h = 1/16, d = 0.8h after reflecting the continuous input in space, using the original grid shift. Predict reversal of W. At symmetric pulse shape the reflection-symmetric masks on eight slots should give zero if the grid resolves the symmetry.

## A prediction that expires

Let F(S) be winding at a specified time for the launch containing exactly the pulses in S, with background as above. For a full four-mark set let Bⱼ be the sum of F(T) over all its subsets T of size j, including multiplicities under translation. Use these two forecasts

```text
F₂ = B₂ − 2B₁ + 3B₀
F₃ = B₃ − B₂ + B₁ − B₀.
```

By inclusion and exclusion, these retain the contributions of interactions among up to two or three marked slots. F₂ is identical for A and B. The full residual F−F₃ isolates the term requiring all four slots in this expansion. Equality of residuals for the two patterns need not mean either residual vanishes. Use signed changes and signed final answers throughout.

There is a short exact prediction from the stencil. Winding is a sum over bonds. One bond after k steps can depend only on initial values in a connected interval of length at most (2k+1)h. For any group T of occupied slots, let m(T) be N minus the largest cyclic gap between successive slot indices. The infimum interval length touching all these slots is (m(T)−1)D. As long as

```text
(2k+1)h < min (m(T)−1)D   over all |T| = j+1,
```

each bond can involve at most j pulses. In the higher-order alternating sum one absent pulse then cancels each term with an identical term of opposite sign. Require Fⱼ = F at **every** resolved step in this protected range, j = 2, 3. Use the same discrete field and a local ray-crossing rule for every reading. The model has no guarantee beyond this range. Empty and single-pulse terms are included. Compare actual first divergences and first forecast failures to these bounds.

## Tests that could fail

1. A decisive counterexample to the two-point description requires a **different** A and B winding at 320. Each individual result must agree on all three meshes, the shorter step and the sign-corrected reflection. Require no ambiguous crossings, no slips after 120 through 640 and minimum late chord magnitude at least 0.7 on all ten full runs. Count each condition only once. Report every case, including mesh and stability failures. Compare the mirror-symmetric pulse separately to the directional pulses. Report how many paired conditions differ on each ring. Compare across sizes descriptively because the circumference and patterns also change.
2. Score F₂ and F₃ at 320 for every pair. Require both signed values correct on all three main grids, resolved subset evidence and a stable matched pair in the sense above. An unresolved case remains in the denominator. For a useful improvement require at least 80% exact paired forecasts by F₃, an improvement over F₂ of at least 10 percentage points, and at least 75% exact **signed differences** in the decisive counterexamples. If none differ, there is no evidence about recovering a lost distinction. Also report every nonzero four-pulse residual regardless of whether the difference prediction worked.
3. Check every winding sample against cumulative signed slips for each choice of space–time diagonal as in 72. Require no edge or diagonal within 10⁻⁸ of zero and no discrepancy, maximum half-step energy accounting error below 10⁻⁶ and absolute adjacent-layer charge not exceeding the initial magnitude by 10⁻⁶. Verify terminal winding independently by angle summation. Save a compact final reading at eight vertices per slot for each full launch. Use the half-plane minima of [83](../83-thresholds/) to check when it suffices. Any unresolved compact reading must be visible. The direct terminal angle sum remains available even when sparse sampling fails.

These tests isolate information lost when a full arrangement is reduced to two-point measurements. The subset calculations require extra physical launches. They are a test of how the response depends on the initial pattern, with no claim that one pattern computes the other.
