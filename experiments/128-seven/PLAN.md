# 128 · Can exactly seven slots determine the permanent winding?

On the two 27-slot pairs of [119](../119-launch/), the same seven-slot contrast produced **different** permanent answers. This ruled out a common sum of seven-slot readings there. [120](../120-exact/) supplied a different pulse and a restricted class of sparse rings for which an eleven-slot rule worked exactly. We now return to the pulse of 119, including its original density in the velocity formula.

The question concerns an entire class, including arbitrary group orientations and variable spacings. How many consecutive bits must we count, at every position on the initial ring, to know the winding at **every time from 150 onwards**? Will those same bits determine the shape of the limiting wave up to overall angle?

## Move three-mark groups apart

Use h = 1/16, d = 1/40, γ = 3/50, strength 11/5, slot width 8. Keep the initial layers, pulse polynomial and normalization from [119](../119-launch/PLAN.md) with the fixed reference density 2/9. Each slot has 128 spatial sites. Deleting three marks on a 27-slot ring or adding blank slots changes the total charge and energy. Do not recenter the speed on the new mask.

Use a block of 106 slots. Place a triple in slots 49,…,56, offset from slot 49 as follows. A reflected triple reverses the eight-slot interval. Its winding has the opposite sign by spatial reflection. Denote the orientation with offsets as printed by +.

| Triple | Offsets | Predicted winding | Predicted last tick with any zero | Critical tick | Predicted site before adding 49·128 | Sign |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 026 | 0,2,6 | +1 | 1,413 | 967 | 496 | − |
| 017 | 0,1,7 | +1 | 1,452 | 1,204 | 533 | + |
| 037 | 0,3,7 | 0 | 1,384 | 1,157 | 470 | − |

Earlier **short-ring** data informed these guesses. The first two numerical columns use [111](../111-subsets/trials.csv) rows with ids 2098, 2081 and 2116 at the time mesh. The critical events are the inverse predictions in [127](../127-sites/PLAN.md), based on observed events in 119. This plan precedes inspection of the triple output of 124 or 127 by the author and precedes any launch on the new padded blocks. This is a targeted test of a mechanism.

## What can change when we add space?

For all three groups compare the **entire signed event list** through tick 6,000, including opposite signs that cancel. Predict that every zero recorded on the 27-slot ring of [124](../124-triples/) moves to the indicated translated cell, with the same time step and sign. Predict no extra zeros in the padded ring. For each single zero predict that both its within-step and within-cell coordinates move by less than 2⁻²⁰. Use the verified intervals of 127 for the source and its same determinant test for the target. For a negative control shift the spatial prediction forward another 128 sites and record the number of matches. Test the three critical cells explicitly.

These forecasts include some **exact** padding identities. Index events by their upper time tick i and their left bond site j. Lift j from the 27-slot ring to the unique representative x in [−1216,2240). This length-3456 interval centers the eight-slot group. Map j to x+49·128 on the new grid. For last marked offset e, the next distinct old-layer sources on the left and right when comparing the two periodic extensions are at

    l = 128(e+1)−1−3456,    r = 3456.

If min(x−l,r−x−1) ≥ i, every one of the four patch corners agrees **exactly**. Indeed the current launch layer is the same everywhere. An update through tick i reaches at most i−1 sites into the preceding launch layer. This also proves equality of the whole bilinear patches. Count these separately from any matches outside this sufficient condition. A new zero in a previously blank region could defeat a prediction about the entire list even when all the old zeros are forced to remain. Numerical brackets alone cannot prove equality of coordinates.

## The classes and their sharp widths

Join exactly three blocks with arbitrary orders, signs and start spacings in 106,…,180, including the return to the first block. Insert additional blank slots between blocks. For the narrow class use only 026 or its reflection. For the wide class allow all the groups including 037 and every reflection. For a triple j count its three marked taps anywhere in the ring and subtract the count with the taps reversed. Other bits are unrestricted. Thus

    c026 = count(0,2,6) − count(0,4,6),
    c017 = count(0,1,7) − count(0,6,7),
    c037 = count(0,3,7) − count(0,4,7).

These are functions of the cyclic binary word histogram at widths seven, eight and eight respectively. All gaps between groups exceed the largest tap span. Within this family the counts simply give the net number of groups of each orientation. With Wⱼ the isolated winding at 150, test

    W = W026 c026 + W017 c017 + W037 c037.

Predict that the narrow class needs exactly seven slots, that the wide class needs exactly eight and that 037 consistently contributes zero. Test all three coefficients even if a prediction misses.

For necessity take three identical groups and compare with the same starts and all three groups reversed. Use three distinct spacings 106,107,108 so no rotation or reflection identifies the rings. Indeed the long gaps mark the group boundaries, and a list of three distinct spacings differs from its reversal up to rotation. All ordered pair counts agree, including at long lags. The mask is a sum of disjoint translates of one triple. Its ordered differences are all sums of a start difference and a triple difference, and reversal preserves the triple differences with multiplicities.

Every word shorter than the span of this triple sees at most two marks. The pair counts therefore determine every such word count by first counting the two-mark words, then the one-mark words and the empty word. Yet the windings on the two rings differ by six times the single-group winding. Thus if any coefficient is nonzero, the longest span among the nonzero terms is necessary even for an arbitrary nonlinear rule on the histogram, given also the length and all pair counts. An identically zero rule requires no samples. Verify these examples directly. Additionally compare (+026,+017,+037) against (+026,−017,−037) at the same spacings. Predict identical seven-word histograms with nonzero c026, but permanent windings +2 and 0. For this mixed example no full pair match is assumed.

## Exact-arithmetic obligations

1. Use the [119 enclosure](../119-launch/PLAN.md) with the true length L = 848 in the energy estimate. Keep the same integer-arithmetic rounding schedule. Use a 128-bit fixed-precision control then initial precisions 1,536, 2,048 and 2,560 until the first complete enclosure or exhaustion. Preserve failures. For the driver we may truncate the uniform exterior on each step. Before advancing tick i+1 retain the outermost two uniform sites on **each** end of the stencil-reachable interval. Closing this shorter array periodically gives each outer endpoint the same neighbor values it would have had on the full grid. Repeat the uniform value to restore the omitted sites after that step. Recompute every vertex on the full grid in the independent integer replay.
2. Require a signed zero count for every candidate cell in the 119 bilinear test and a match to the directly calculated winding. Compare events with the archived source as above. An unresolved count invalidates a history claim. It does not by itself invalidate a separate test from the enclosed final layers.
3. Test the terminal boxes as in [120](../120-exact/PLAN.md). By time 150 the stencil has reached at most 46.875 slots on either side. The original 49 blank slots on each side ensure uniform ends in both layers, with the same exact state for all three groups. Check common rounded ends too. Compute a box for a full extra blank slot. For each class enumerate all total lengths n = 318,…,540 and all possible absolute windings from sums of three allowed signed responses. Use the least lower chord bound in the class and energy upper bound

       H = 3 maxⱼ Hⱼ + (n−318) H_blank.

   Each H includes the allowance for the complex ball of radius 2⁻⁴⁰ on each layer. Joins have identical rounded endpoints to those within the original blocks. The segmentwise error bound permits arbitrary deviations within each endpoint ball. The total winding adds because the joins contribute zero angle on the rounded ring. Require at least one [115](../115-protect/) protection criterion to pass for every assembly to certify the class. Predictions concern the exact discrete update after the stated launch.
4. Apply the unmodified [125](../125-limits/PLAN.md) tests for convergence to a uniform twist on each protected assembly, using its exact rational H. Predict success for all. Its signed winding fixes the increment 2πW/(128n) and the radius via the stationary equation. Do not infer an absolute final phase or a uniform convergence time.

Use the five trajectory tables of 119, `contacts.csv` for every matched or unmatched cell and `classes.csv` for the assembly decisions. Require the independent full `--replay` of the integer trajectories. Comparisons to other studies depend on their corresponding verified inputs. No claims for arbitrary 27-slot masks, variable background or a continuum limit follow.
