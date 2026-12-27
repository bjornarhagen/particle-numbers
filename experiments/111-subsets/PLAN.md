# 111 · Was seven right for the wrong reason?

[103](../103-neighborhoods/) got a striking answer on a 27-slot ring. At width 8, even pulse, strength 2.2 and damping .06, both patterns in pair 16 had zero turns at time 32. At 320, X had zero and Y had one. Seven-slot counts forecast both final integers. Eight through eleven missed the difference. Another pair, 19 with X and Y swapped, already shows that the seven-slot difference alone cannot always be right.

The time-32 library tells us exactly which terms canceled on pair 16. Offsets (0,1,6) contributed +1 on each mask. Offsets (0,4,6) contributed −1 on X alone and (0,6,7) contributed −1 on Y alone. **Did the last triple lose its turn?** If so, the short calculation might have removed a temporary effect. Another possibility is that both triples retained their turns and a more distant group changed the answer.

## Geometry before the new launches

Enumerate the 189 equal-pair-count comparisons of six marks on 27 slots as in [103](../103-neighborhoods/PLAN.md). Keep every comparison with the same signed seven-word difference as pair 16 after optionally swapping X,Y and reflecting both masks. Require equal six-word counts. Sort by the original pair of lexicographically least representatives. For each chosen orientation rotate each mask to its least sorted tuple. There are seven comparisons. The known sparse example is index 2 and the known counterexample is index 4. The other five are new.

Next take **every** six-mark mask up to translation with exactly the same individual seven-word histogram as any of these fourteen masks. This gives 59 masks in fourteen classes. Against the earlier launches, check all rotations and reflections to mark prior exposure. Four masks were already studied and 55 are new. Within classes there are 120 pairs that even an arbitrary function of the individual seven-word counts cannot distinguish. Count the matches at eight, nine, ten and eleven as well. Requiring equal pair counts at every lag leaves two of the 120. Keep these stronger controls separate.

## Delete marks, holding everything else fixed

Collect every subset of every selected mask, removing duplicates only by translation. This gives 747 masks including the empty ring, 96 triples and the 59 complete patterns. Use the centered even launch of [103](../103-neighborhoods/PLAN.md) at D = 8 with **fixed** normalization p = 2/9 for all subsets. Deletion changes occupied slots into the same background that was already present everywhere else. It changes the total energy and usually the charge. Comparisons of complete patterns keep the density, energy, mean speed and speed histogram fixed.

Use the 103 setting above and twelve nearby settings. Starting from (A,γ) = (2.2,.06), vary just one parameter per run.

* Add ±.01, ±.03 or ±.08 to A.
* Add ±.001, ±.003 or ±.006 to γ.

Use (h,d) = (1/8,.1), (1/16,.05), (1/32,.025) and (1/16,.025). Add (1/64,.0125) for all complete masks and triples. Run every trajectory through 320. This is 40,859 trajectories. Run all proper subsets first, then write all subset forecasts, then launch the full 59 masks. This separation allows a prospective test on the new arrangements and changed parameters.

## Exact bookkeeping

Write W(S,t) for winding after launching only the marks in S, including the same fixed background in every trial. Define

    K(S,t) = Σ over T ⊆ S of (−1)^(|S|−|T|) W(T,t).

Then W(M,t) is the sum of K(S,t) for S ⊆ M. This is inclusion-exclusion. It measures what a group adds beyond all its proper subsets. Such a term can contain several mutually canceling changes. It need not identify a separate physical object.

Use span s(S) equal to the shortest number of consecutive slots containing S, including the endpoints and allowing a wrap. The empty set has span zero. Every complete mask has span at least 16. If a space-time patch depends on too short an interval to see all of S, it is independent of at least one switch in S, so it cancels in K(S,t). Therefore for s ≥ 2 require K = 0 through step (s−2)(D/h)/2 inclusive. For two complete patterns agreeing through k consecutive slots require identical winding through step (k−1)(D/h)/2. These are discrete stencil bounds.

The empty, one-mark and two-mark launches have reflection symmetry and therefore zero winding. Check the same property for every other reflection-symmetric mask. Whenever both orientations are present require the entire winding histories to be negatives. Verify that all proper subsets needed by a sum are present on the four principal grids. At the extra resolution, triples give K = W by symmetry without requiring smaller runs.

For each principal grid and setting separately, forecast each full endpoint by summing proper subset terms at time 120. Use span limits k = 7,8,9,10,11 and, separately, size limits 3,4,5 with no span limit. At k = 7, X minus Y for each of the seven aligned pairs must equal K({0,4,6},120). This follows from the eight unequal word counts, so we also have an independent prediction at the extra resolution. The middle-grid forecasts are the primary readings. Score endpoints at 320.

## Planned challenges

1. **Specific cancellation on the sparse pair.** At the original setting require the three time-32 contributions from 103 to agree on all four principal grids. At both 120 and 320 require K(0,4,6) = −1 and K(0,6,7) = 0 on all five grids. Require the remaining terms to have net zero difference on all four principal grids. Check whether nonzero terms hide under a zero net. If the test fails, identify the terms by span and order, their first changes and the last changes of the endpoints. Repeat the comparison on the twelve perturbations. The time-32 attribution from 103 was derived at a single resolution.
2. **Transfer to independent arrangements.** Score the measured seven-slot rule on the five new aligned pairs and thirteen settings. Require at least 60% exact signed differences among all 65 comparisons, at least five percentage points better than zero. Separately require at least half correct among stable differences that changed from time 32, with at least twelve such cases. Compare holding the actual reading at 19.2 and 32, the fixed forecast −1, and the longer and higher-order rules. The fixed seven-slot projection trained in 103 gives −1 + 2p before rounding on this whole set. Report the sensitivity to completion probability, including p = 0, 2/9, 1/4, 1/2 and 1. Half rounds away from zero. Report wins and damage when the time-32 reading would have been right, both signs of error and both endpoint integers. Keep the two previously studied geometries separate.
3. **Can even the complete seven-word counts suffice?** A single pair with identical histograms and stable different endpoints disproves that rule for this family. Test all 120 pairs at all settings, marking the subsets with longer matches and the two stronger equal-pair-count controls. Report how many failures persist at every setting, whether a change of sign occurs and the longest preserved word length among failures. Give an explicit example when available. The settings, classes and shared masks are dependent.
4. **Numerical challenges.** Use the [corrected chord test](../95-chords/) and the [72](../72-slips/) wave. Require the signed sum on each diagonal to agree with winding at every step, no ambiguous patch at 10⁻⁸, final angle agreement, and energy accounting and charge excess errors below 10⁻⁶ absolute. Record both signed and unsigned counts by tick. A stable endpoint requires all five target grids resolved, agreeing on winding, free of events after 120 and with late chord minimum ≥ .7. Verify sparse angle sums at eight sites per slot on full masks. A stable comparison requires both endpoints stable. Count grid disagreement or an unresolved contributing reference as a miss on all-comparison scores. Require matching power within 10⁻¹¹ of peak on pairs sharing all lag counts. Check the original four exposed masks on the four overlapping grids against the earlier reported winding results. Report separately whether each subset forecast agrees across the four principal grids.
