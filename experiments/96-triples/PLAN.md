# 96 · What if every triple of launch readings matches?

[89](../89-homometry/) showed that equal two-point launch statistics could hide a different signed winding. Here the input patterns must agree on all one-, two- and three-point readings averaged over translations. We know the geometry from enumeration. We have not observed the new field evolutions.

## Construct the pairs before evolving anything

Divide the ring into N = 2q slots. Choose one mark from each pair of opposite slots. Let bᵢ be the binary occupancy and xᵢ = 2bᵢ − 1. Since xᵢ₊q = −xᵢ, every odd product of shifted x values has zero translation average. A product of up to three b values expands in shifted x products. Two masks with all the same ordered pair counts therefore have the same three-point counts as well. Expanding products of b and 1−b gives the full joint distributions, including unoccupied slots.

The same result extends to a pulse of fixed shape inside each occupied slot. Conditional on position within a slot, the offsets of the other two measurements determine their slot separations and within-slot positions. The equal joint probabilities of the bits fix the joint distribution of all three velocities. Integrating over the within-slot origin gives the result for arbitrary displacements. A known absolute origin supplies extra information.

Enumerate all masks satisfying the opposite-slot rule for q = 3,…,13. Use the lexicographically smallest sorted list of marked indices over rotations and reflections as the orientation of each representative. Group by all ordered pair counts. Use **every** unordered pair of distinct representatives in a group at N = 24 and 26, in lexicographic order. Earlier enumeration gave six pairs and three pairs, respectively, and none for q < 12 within this construction. Verify all triples and count unequal fourth readings indexed by three increasing distinct positive offsets from the first slot. For each pair measure the shortest contiguous binary word length m for which the two histograms differ. Six pairs require four slots and three require six slots. Changing q from 12 to 13 also changes size and geometry, so these examples cannot test for a prime effect by themselves.

## Field and controls

Use the [72 damped wave](../72-slips/PLAN.md) and the corrected distance measurement in [95](../95-chords/PLAN.md). The initial field is 1 with zero winding. Its time derivative is i s. Reuse the [pulse definitions](../89-homometry/PLAN.md#inputs-and-controls) from 89. For pulse p at the fractional position in a slot use

    μ = mean(p)/2
    σ² = mean(p²)/2 − μ²
    s = strength × (bᵢ p − μ)/σ.

Sample at (j + .375)h. Use discrete averages over one slot. Verify equal sorted velocities, equal RMS, equal energy and relative maximum Fourier power discrepancy below 10⁻¹¹ in each comparison. The masks are fixed across strengths.

* Take both slot widths 8 and 16, the seventh-degree pulse with a quarter-slot rise and the symmetric quintic, γ = .06 and .16, and strengths .4, .7, 1, 1.3, 1.6, 1.9, 2.2, 2.6. This gives 576 matched settings.
* Run both masks through 320 on h = 1/8, 1/16, 1/32 with d/h = .8. Repeat on h = 1/16 with d/h = .4. On h = 1/16 and d/h = .8 add three separate controls. Reflect the whole continuous input while retaining the sampling offset. Reverse the velocity sign. Replace bᵢ p − μ by xᵢ p and renormalize to the same RMS. This gives 8,064 runs.
* Reflection should reverse the winding. Reversing velocity should conjugate the field, reversing all signed changes. For the last control s changes sign on translating by half the circumference. Therefore the translated field must be its own complex conjugate relative to the original. Translation preserves winding and conjugation negates it. Require zero winding at every resolved time step in this control, even if opposite slips occur together. For the main launch sᵢ + sᵢ₊q is proportional to p − 2μ and the same argument does not apply.

## A short prediction and a risky extrapolation

A bond after k steps depends on an interval of length at most (2k+1)h in the initial data. While (2k+1)h < (m−2)D, with D the slot width, this interval cannot touch m distinct consecutive slots. The two patterns then have the same counts of every possible initial neighborhood for that bond position within its slot. Winding is a sum of local oriented ray crossings. Require the windings to agree at every step in this protected interval on each main grid. This is a property of the stencil.

Test the stronger guess that six-slot pairs diverge later than four-slot pairs even after accounting for width. Record first winding divergence on each main grid, including temporary differences. Compare a six-slot and four-slot pair at the same N, width, shape, damping and strength. Require both to diverge by 320 and all relevant runs resolved. Count wins, ties and losses for the six-slot pair. Call the ordering useful only if the six-slot pair is strictly later at least 75% of the time on each grid, with at least 20 comparisons per grid. Report missing or censored pairs separately. Repeated comparisons share inputs and are descriptive.

## Decisive difference

Require the signed windings at 320 to differ, agree for each pattern over the three grids and the shorter step, and reverse on the reflected and velocity-reversed controls. All twelve corresponding runs must be resolved, have no slips after time 120 and maintain minimum spatial chord magnitude ≥ .7 from 120 through 320. Require the two half-turn controls to be resolved with zero winding at every step. Count a setting once, retain all failures and report the controls separately. One such difference defeats the claim that all translation-averaged triples determine final winding in this discretized family. No difference would leave the question open for other inputs.

At every solver step require the winding to match cumulative signed events on both spacetime triangulations, no edge or diagonal within 10⁻⁸ of zero, maximum half-step energy accounting error below 10⁻⁶ and peak absolute charge within 10⁻⁶ of its initial magnitude. Check final winding independently by the signed angle sum. Report the additional sparse measurement at eight sites per slot with the half-plane test of 89, retaining all failures. Report first differences, grid and sign failures and strength dependence. All stability statements end at 320.
