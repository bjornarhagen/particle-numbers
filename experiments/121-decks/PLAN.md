# 121 · How much information must a winding prediction retain?

A seven-slot histogram can fail two different tests. A particular weighted sum of its counts might fail. Or the entire histogram might be identical for launches that end with different windings. This study tests the second possibility. It also asks how much more information a weighted sum must read than an arbitrary function of the counts.

## Cases and prior evidence

Use the exact [119 launch](../119-launch/PLAN.md#four-cases-fixed-from-103). Keep L = 216, h = 1/16, d = 1/40, γ = 3/50, strength 11/5, 27 slots and the even pulse fixed. Change only the six marked slots.

| Name | Pair in 103 | Marked slots | Earlier winding |
|---|---|---|---:|
| A | 25 X | 0 1 3 9 12 22 | −1 |
| B | 25 Y | 0 1 3 13 19 22 | −2 |
| C | 27 X | 0 2 4 9 12 18 | +1 |
| D | 27 Y | 0 2 4 9 18 21 | −1 |

These were chosen from [103](../103-neighborhoods/) for their observed outcomes. Its floating-point records 5002, 5003, 5026 and 5027 gave 93, 92, 95, 93 positive events and 94 negative events each. The last active ticks were 1,787 on A and B, and 1,766 on C and D. Compare the signed counts of zeros of the bilinear patches with these triangulation counts. Check the following earlier observations.

* The first nonzero winding differences A−B and C−D were both +1 at tick 1,373 (time 34.325).
* These two differences first disagreed at tick 1,591 (time 39.775). The four windings were then (−2,−3,1,−1).

The mask identities and ranks below were checked before the new runs. The new question is whether the exact discrete evolution from those launches confirms all four labels, and whether it protects them indefinitely.

## What the inputs share

Write Hₖ for the vector of occurrence counts of every length-k binary word, reading forward with wraparound. Write R for reflection. Reflecting slot j to 26−j reverses all cells since the even pulse is centered on each slot. The symmetric update commutes with reflection. Winding changes sign. Include RA, RB, RC and RD by this identity and check the rounded final states under reflection as in 119.

The four masks have separate orbits under rotations and reflections. Check all 27 rotations of each of the eight oriented masks. Within each pair all ordered difference counts agree, including zero. For every k through eight, Hₖ(A) = Hₖ(B) and Hₖ(C) = Hₖ(D). In particular a function of *all* those histograms, even supplemented by all pair counts, has to give the same answer on both members of each pair. The spatial power spectra agree within each pair too, since they are the Fourier transforms of the ordered difference counts. Convolution with the common pulse and subtraction of the common mean preserve that equality.

At width nine the first new signed differences have a simple form. Only the endpoint bits 0 and 8 vary independently. Exactly one interior position is occupied. For A−B it switches from offset 3 to 2. For C−D it switches from 6 to 5. For a window measurement f and an interior mark j let

    D(j) = f({0,j,8}) − f({0,j}) − f({j,8}) + f({j}).

The two sum differences are D(2)−D(3) and D(5)−D(6). Test this on every word indicator. Reflection sends the first to the negative of the second. Hence

    H₉(A) + H₉(RC) = H₉(B) + H₉(RD),
    H₉(RA) + H₉(C) = H₉(RB) + H₉(D).

The upper identity first breaks at width ten. The lower identity follows by reflection.

## Two tests on the eight launches

Score the winding and its absolute value separately. Minimize the largest absolute error over these eight inputs. Allow real predictions. A final rounding or nonlinear transform of a weighted sum is outside the second class below.

1. An arbitrary function of Hₖ can assign any one number to each distinct row. An optimal value for each row is the midpoint of the largest and smallest observed labels on that row. A group containing two labels distance d apart requires maximum error at least d/2.
2. A sum of an arbitrary common local function of k consecutive slots is precisely a linear combination of Hₖ. At width nine either four-term relation forces maximum error at least 1/4 if the corresponding combination of the true labels has magnitude one. This applies to both proposed targets. An extra additive correction depending only on ordered pair counts cancels in each relation.

The table gives the predictions computed from the earlier outcomes. The row counts and ranks concern only the inputs. Ranks are over the rationals.

| Width | Distinct rows | Rank | Arbitrary signed | Arbitrary absolute | Linear signed | Linear absolute |
|---:|---:|---:|---:|---:|---:|---:|
| 7 | 3 | 3 | 1 | 1/2 | 1 | 1/2 |
| 8 | 4 | 4 | 1 | 1/2 | 1 | 1/2 |
| 9 | 8 | 6 | 0 | 0 | 1/4 | 1/4 |
| 10 | 8 | 8 | 0 | 0 | 0 | 0 |

At seven and eight the rank equals the number of distinct rows, so the optimal midpoint predictions can already be realized by linear combinations. At nine the two relations have disjoint supports. For each relation with coefficient vector r and target vector y subtract r(r·y)/4 from y. This changes each of its four entries by exactly the lower-bound error. The resulting vector satisfies the two relations. Rank six makes the two relations complete. At ten the eight rows are independent, so every assignment can be realized. Supply explicit rational word weights attaining each bound and check them on every row. Verify rank by an independent nonzero square minor and the upper bounds above.

If the earlier labels hold, rounding the fitted width-nine sums to the nearest integer is already exact on these eight inputs. The largest error before rounding is 1/4, strictly below half a turn. Width eight would still fail even with such rounding. This is an exact representation problem on eight labelled inputs including reflections. No generalization to arbitrary masks or prediction on unseen data is claimed.

## Computation and records

Use the unmodified trajectory routine of 119 in a new process with this study's four masks. Repeat all precision, rounding-residual, orientation and energy controls. Keep the algorithms of 119 unchanged, including its pointwise error ceiling of 2⁻⁸⁰, fallback precisions and 6,000 steps. Check both terminal tests using [115](../115-protect/). For a permanent label require at least one test to pass from the enclosed checkpoint. Require zero undecided cells for the full timing claim. Recheck every integer update independently using `check.py --replay`. The fast check alone is conditional on the reference summaries.

Use the same files as 119 for the four reference trajectories. In `matches.csv` record masks, lags, word counts, ranks, chosen columns, weights and both kinds of predictions for each of the eight cases at widths seven through ten. If a label differs, retain the actual outcomes for comparison. An unresolved launch prevents the eight-input conclusion. The two original pairs were deliberately selected from earlier data. Reflection gives dependent observations by construction.
