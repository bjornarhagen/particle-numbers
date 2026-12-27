# 122 · A short fit can hide how much freedom it has

**A sum over thirteen neighboring slots can reproduce all 65 recorded winding histories in [111](../111-subsets/), if the weights may change at every tick.** Thirteen slots were necessary on 36 histories. The fit leaves only two independent restrictions on the 56 freely assignable signed answers. At sixteen slots, even those last restrictions vanish.

These are retrospective measurements. We gave the fitter the answers. A unique physical rule, an explanation of the time dependence and a successful prediction on an unseen ring would each require more evidence.

## Three questions with different answers

Take setting 2, strength 2.21 and damping .06. Of the 59 six-mark inputs, 35 passed the stability screen on all five grids. On this selection the minimum widths were as follows.

| Information available | Minimum slots | What the rule can do |
|---|---:|---|
| Counts of all words of that length | 11 | Look up an arbitrary answer by the whole list of counts |
| The same counts plus all pair distances | 10 | Look up an answer using both lists |
| Counts of words, combined by a weighted sum | 12 | Assign one weight to each local word and sum around the ring |
| A weighted sum required to fit **any** signed answers | 13 | Fit all 33 independent labels of this selection |

Inputs 724 and 726 have the same ten-slot counts. One has marks at 0, 2, 5, 12, 20, 23. The other moves 12 to 13. Their windings are +1 and −1 on every grid. They have different pair distances, so giving a lookup rule those distances removes this particular obstruction.

For the sum, even at eleven slots there is a further obstruction. For any prediction W from such a sum obeying the reflection sign on these examples, we must have

    W718 + W721 + W723 + W729 + W735 + W739
       − W726 − W727 − W730 − 2W738 = 0.

The recorded left side is −2. At least one answer must therefore be wrong by at least 2/11 in absolute value. The same bound holds for unrestricted sums on the reflection-closed data, because subtracting the reflected predictions and halving cannot increase the largest error. At twelve slots the table supplies a successful fit of rank 31. [The plan](PLAN.md) explains how to read the upper and lower witnesses.

The stability screen required resolved runs, matching endpoints at 320, no event after 120 and minimum late chord at least .7 on all five grids. Its selected masks can differ by setting. On setting 9 just 15 survived. There a successful eleven-slot sum imposes **no** extra restrictions on the signed answers.

## How often is the endpoint easier than the whole history?

We kept each of the thirteen settings and five grids separate. The 65 results share inputs and numerical methods. Each of the following counts uses all 59 measured inputs plus their reflections. The 113 distinct orientations leave 56 freely assignable labels because reflection negates winding and one orientation is symmetric.

| Slots | Endpoint lookup | Lookup plus pair counts | Endpoint sum | Sum at every tick | Rank of sums out of 56 |
|---:|---:|---:|---:|---:|---:|
| 7 | 0 | 8 | 0 | 0 | 4 |
| 8 | 0 | 0 | 0 | 0 | 8 |
| 9 | 5 | 16 | 5 | 0 | 10 |
| 10 | 49 | 41 | 22 | 1 | 21 |
| 11 | 11 | 0 | 1 | 9 | 29 |
| 12 | 0 | 0 | 11 | 19 | 41 |
| 13 | 0 | 0 | 26 | 36 | 54 |
| 14 or 15 | 0 | 0 | 0 | 0 | 54 |
| 16 | 0 | 0 | 0 | 0 | 56 |

Each count gives the number of cases whose **minimum** was that width. An arbitrary lookup needed fewer slots than a sum in 38 cases. Pair counts helped the lookup in 26. In 35 cases a sum needed more slots for the history than for the endpoint. To check the full history it suffices to fit every signed change, since differences and cumulative sums preserve the space of possible answers. Each lower witness first failed strictly after the [hard stencil guarantee](../103-neighborhoods/PLAN.md#learn-once-on-a-different-ring). These first failures at one slot below the required width ranged from time 36.6 to 54.5.

**What do the two remaining restrictions say?** Inspecting the exact-word basis after the run gave the following equations. Each W is indexed by [mask number](../111-subsets/masks.csv). Every signed sum of width 13, 14 or 15 must obey both on this sample.

    W729 = W744 + W743 + W737
    W734 + W724 + W714 + W689 = W732 + W726 + W712 + W690

Both hold at every recorded tick in every setting and grid. They use disjoint labels and neither follows from reflection alone. Rank 54 then shows these two restrictions are sufficient as well. Any violation on a new setting would rule out even a fifteen-slot sum for that response. The saved fit provides no reason to assume they will persist. To regenerate these relations, use `Words.constraints(13)` in [the checker](check.py) on the first return value of `wave_input()`. The other three relations on the 59 measured masks are one self-reflection and two reflected pairs.

## A smaller rule worth challenging

At strength 2.2 and damping .066, setting 12, all 59 inputs passed the stability screen. Let D(0,2,5) count starts with marks at offsets 0, 2 and 5 minus starts with marks at the reflected offsets 0, 3 and 5. Leave all other bits free. The same nine-slot formula fitted every endpoint on every grid.

    W = −D(0,1,3) + 2D(0,2,5) + 2D(0,2,6) − D(0,1,3,7) + D(0,2,8)

Here 46 independent restrictions remain. No eight-slot sum can fit, since W693−W694−W695+W696 would have to vanish and equals −2. The whole histories required eleven or twelve slots. The formula says nothing about those earlier states.

### A retrospective deletion check

We then applied these five terms to smaller inputs already measured in 111, at the same setting and with the original six-mark launch normalization. The first six spot checks passed. The full comparison found **29 misses in 2,848 deletion endpoints**. Inputs 49, 244, 276, 285, 302, 589 and 634 each missed by one on all four principal grids. Of those seven, only 49 was also measured on the extra grid. It missed there too.

The alternating sums over all deletions exposed two missing contributions. Add

    D(0,2,7) + D(0,1,6,8).

The two counts vanish separately on 57 of the 59 complete inputs. On 697 and 698 the first contributes −1 and the second +1. Thus **no observation of those 59 endpoint values could tell the two formulas apart**. Deleting marks can leave the triple on its own. For instance, mask 49 has marks at 0, 2, 22, a reflected copy of 0, 2, 7. Its winding is −1 and the original formula gives zero.

With these two terms added, all 3,143 recorded endpoints at this setting agree. That includes the 295 six-mark readings already fitted. This was a correction selected after inspecting the deletion results. The [earlier 111 forecasts](../111-subsets/README.md) went in the other direction, from smaller sets to full masks. This check uses endpoints at 320 throughout. It is separate from the planned tests and the stored certificates. To repeat it, count the seven signed products on [each input](../111-subsets/masks.csv) and compare with the `turns` column for setting 12 of [the original trials](../111-subsets/trials.csv).

## All six-mark rings of length 27

There are 10,966 different patterns up to rotation, keeping orientation. Pair counts always agree for two reflected copies. We separated those ties from all others.

| Word width | Unordered pairs still tied | Of these, mirrors | Other ties also matching all pair counts |
|---:|---:|---:|---:|
| 6 | 92,794 | 1,865 | 144 |
| 7 | 27,750 | 1,150 | 88 |
| 10 | 897 | 160 | 26 |
| 12 | 68 | 52 | 4 |
| 13 | 29 | 29 | 0 |
| 17 | 1 | 1 | 0 |
| 18 | 0 | 0 | 0 |

The last pair is 0, 4, 8, 13, 17, 22 against 0, 4, 8, 13, 18, 22. At width 18 every input can be identified, even without pair counts. These are geometric facts. We have no wave data for most inputs here.

How much of a detector can these pair-matched tests recover? At eleven slots, [118](../118-probes/) allows 465 independent interactions whose sign reverses under reflection and 548 unchanged by reflection. Terms with more than six marks vanish on this small family. The remaining 286 sign-reversing coefficients are **all** detectable in principle from the collection of pair-matched differences. For unchanged coefficients the rank is just 125 of 341. This is a statement about the complete collection of differences. An individual pair need not distinguish any specified interaction.

The first missing example is simply a count of five consecutive marks. A retrospective explanation follows from the lag counts. At most three adjacent pairs preclude such a run, while five adjacent pairs force all six marks together. Four adjacent pairs leave two runs, with lengths 1+5, 2+4 or 3+3. Their internal distance-two counts are 3, 2 and 2. A single vacant slot between runs adds one to this count. The only possible ambiguity is therefore 1+5 with both vacant gaps at least two, versus another split with one gap of one. The latter lies within seven slots. In the former, place the long run at 0 through 4. The lone mark must be between 7 and 24, so its shortest circular distance to 0 or 4 is at least seven for at least one endpoint. The remaining lags distinguish the cases. The [108-slot control](rank.csv) makes this same detector differ by one at the same density and with equal pair counts.

## Why the three late errors in 111 agree

This was a retrospective test of [111's proper-subset forecasts](../111-subsets/README.md#why-did-order-five-work-so-often). Across 3,068 signed histories of the sixth-order term, only twelve ever became nonzero. They came from three inputs at setting 11, strength 2.2 and damping .054, each on four grids.

All three masks have marks at 0, 1, 3 and 15. Call the other two switches x and y.

| Mask | x and y positions | Sign σ |
|---:|---|---:|
| 693 | 7 and 13 | −1 |
| 695 | 9 and 11 | −1 |
| 696 | 17 and 21 | +1 |

Take the last event tick of the symmetric triple 0, 3, 15 alone. It was 658, 1318, 2637 and 2639 on the base, fine, finer and shorter-time-step grids. For each of the 64 ways to keep or delete the six marks, write bⱼ for the bit retained at slot j. On both patch diagonals the changes at this tick obeyed

    signed change = σ b₀ b₃ b₁₅ (1−b₁)(x+y−xy)
    total events  =   b₀ b₃ b₁₅ (1−b₁)(2−x−y+xy).

The triple alone gives two opposite events. With slot 1 present both disappear. Without 1, either or both side marks leave one event of sign σ. Deleting any core mark leaves none. This describes the counts at a tick. It cannot locate an individual zero across different launches.

The coefficient of the product of all six switches is σ. By inclusion-exclusion that is the jump in the sixth-order term. It was zero just before this tick and stayed at σ afterwards. On the base grid, masks 693 and 695 also had a transient −1 from time 63.8 until 64.1. In every case the full input had already stopped changing before the final correction. The smaller deletion runs account for all twelve endpoint misses.

## Audit

Run `python run.py 122` from the project root. Check the stored results with `python -B experiments/122-visibility/check.py --details`. The [driver](visibility.py) uses products of selected bits. The [checker](check.py) independently generates the rings from circular gaps, counts exact substrings including internal zeros, and verifies the ranks and histories using integer and rational arithmetic.

* [universe.csv](universe.csv) gives all widths and example pairs. In [rank.csv](rank.csv) the sector is odd for a sign change under reflection and even for no change.
* [fits.csv](fits.csv) gives the thresholds. `powered` includes pair counts, `linear` is the endpoint sum and `arbitrary` is the first width fitting every signed assignment.
* [witnesses.csv](witnesses.csv) gives lower bounds and fits. A negative mask ID in a lookup denotes reflection. In a fit, binary code s has a mark at offset j when bit j is one, starting at the low bit. Subtract the reflected product count. In a lower or history witness the indices are mask IDs. For a sixth-order trace the width field holds the mask ID and the terms give signed changes by tick.

The algebra is exact on the stored integers. The inputs come from numerical evolutions of the discrete model. We did not enclose the trajectories as in [119](../119-launch/).
