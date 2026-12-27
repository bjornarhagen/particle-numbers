# 111 · Seven was right for the wrong reason

**The eight-slot triple kept its turn.** On the sparse example from [103](../103-neighborhoods/), both the seven- and eight-slot contributions ended at −1. They canceled in the comparison. A different triple, spanning **nine** slots, supplied the missing difference. The earlier seven-slot calculation had guessed the final answer by leaving out two offsetting contributions.

The [planned test](PLAN.md) found a sharp limit to that success. On five new arrangements and thirteen settings the seven-slot rule got **5 of 65** signed differences right. Even full knowledge of the individual seven-word counts can fail. Among stable comparisons with matching counts, 480 of 1,010 had different windings. Two examples still matched through ten slots.

There is a useful positive result. Combining separate calculations on **every proper subset** of the six marks got 570 of 573 stable individual endpoints right. This is expensive and uses time 120 in the smaller launches. The three misses reveal where that explanation stops working.

## Which group changed the answer?

At slot width 8, strength 2.2, damping .06 and the centered even pulse, [masks 699 and 702](masks.csv) are the old pair 16. In the old coordinates X has marks 0,1,6,10,12,19 and Y has 0,6,7,12,16,25. Mask 702 rotates Y by six slots. Both launched fields had zero turns at time 32. Their final windings were 0 and +1 on all five grids.

Delete marks while keeping the background fixed. For each group let K be its winding minus everything already attributed to smaller groups inside it. This is [inclusion-exclusion](PLAN.md#exact-bookkeeping). A single mark or pair has reflection symmetry and zero winding. For triples K is therefore the winding measured with just those three marks present.

| Triple offsets | On X in old coordinates | On Y in old coordinates | K at 32 | K at 120 and 320 |
| --- | --- | --- | ---: | ---: |
| 0,1,6 | 0,1,6 | 6,7,12 | +1 | 0 |
| 0,4,6 | 6,10,12 | absent | −1 | −1 |
| 0,6,7 | absent | 0,6,7 | −1 | −1 |
| 0,2,8 | absent | 25,0,6 | 0 | +1 |
| 0,2,9 | 10,12,19 | 25,0,7 | 0 | +1 |

These readings agree on all five grids. At 32 the first three rows give both zero endpoints. The later shared 0,2,9 response adds one on each side. The first two negative contributions still cancel in X minus Y. The triple **25,0,6** adds one on Y alone, giving the final difference −1. It first gained a turn at time 34.30 on the middle grid, lost it at 34.65 and regained it at 35.70. The final change of the actual difference came later, at 43.10. This decomposition attributes the net endpoint. It does not place a particular physical zero at the time when an isolated launch changed.

On the middle grid the other nonzero terms are all on X. They are −1 on (0,1,12), +1 on each of (0,1,6,12) and (0,1,10,12), and −1 on (0,1,6,10,12). The first changes of these terms occurred at 49.55. Their net is zero. These four terms also appeared on the coarsest and finer grids, but all four ended at zero on the grid with the smaller time step. The net attribution survives this test better than its individual pieces. The extra grid measured complete masks and triples only.

Across the twelve perturbations the middle-grid result was as follows. The residual is the actual difference minus K(0,4,6) plus K(0,6,7). All three primary triple readings were unchanged between 120 and 320 on every grid.

| Strength | Damping | X,Y at 320 | K(0,4,6) | K(0,6,7) | Residual |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2.19 | .060 | 0,1 | −1 | 0 | 0 |
| 2.21 | .060 | 0,0 | −1 | −2 | −1 |
| 2.17 | .060 | 0,1 | −1 | +1 | +1 |
| 2.23 | .060 | −1,0 | −1 | −1 | −1 |
| 2.12 | .060 | 0,1 | −1 | 0 | 0 |
| 2.28 | .060 | −1,−1 | −1 | −1 | 0 |
| 2.20 | .059 | −2,0 | −2 | −2 | −2 |
| 2.20 | .061 | 0,1 | −1 | 0 | 0 |
| 2.20 | .057 | −1,−1 | −1 | −2 | −1 |
| 2.20 | .063 | 0,2 | −1 | +1 | 0 |
| 2.20 | .054 | 0,0 | −1 | 0 | +1 |
| 2.20 | .066 | −2,1 | −2 | 0 | −1 |

The originally predicted disappearance of the eight-slot term, together with the specified time-32 readings, the surviving −1 on seven slots and zero residual, held at strengths 2.19 and 2.20 with damping .060 and .061 respectively. It failed at the original setting. At strength 2.17 the eight-slot triple split across meshes. At damping .057 the triples and final pair split. At .063 the final pair also split.

## The harder transfer test

Take every new pair with the same signed seven-word difference, including all thirteen settings. A stable pair requires both full windings to agree across all five grids. Only 40 of 65 passed this screen. We count the other 25 as misses. Among the stable cases 37 differences were nonzero and 36 changed after time 32 on the middle grid.

The table compares forecasts against the endpoints at 320. Each subset rule uses the middle-grid measurements of proper subsets at 120. A span limit bounds the number of consecutive slots containing a subset. An order limit bounds its number of marks, regardless of spacing.

| Rule | Difference correct / 65 | Both endpoints / 65 | Correct among 36 changes | Spoiled time-32 hits | Too low / high | Four-grid forecast agreement / 65 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Always 0,0 | 3 | 1 | 2 | 3 | 20 / 17 | — |
| Fixed 0,1 | 8 | 3 | 8 | 4 | 23 / 9 | — |
| Hold at 19.2 | 3 | 0 | 2 | 3 | 20 / 17 | — |
| Hold at 32 | 4 | 0 | 0 | 0 | 21 / 15 | — |
| Span 7 | 5 | 3 | 5 | 4 | 26 / 9 | 56 |
| Span 8 | 5 | 1 | 4 | 3 | 25 / 10 | 52 |
| Span 9 | 19 | 17 | 16 | 1 | 18 / 3 | 52 |
| Span 10 | 31 | 31 | 27 | 0 | 1 / 8 | 44 |
| Span 11 | 33 | 33 | 30 | 1 | 3 / 4 | 42 |
| Order 3 | 12 | 10 | 10 | 2 | 21 / 7 | 47 |
| Order 4 | 31 | 31 | 27 | 0 | 5 / 4 | 38 |
| Order 5 | 40 | 40 | 36 | 0 | 0 / 0 | 42 |

Seven slots missed the required 60%, the five-point gain over zero and half of the changed cases. Twenty errors reversed the sign. On the two previously studied geometries it scored 7 of 13 on the sparse pair and 1 of 13 on the old control, with 11 and 8 stable pairs respectively. The order-five calculation got all 11 and all 8.

The fixed projection in 103 instead completed missing bits with probability p. Before rounding it gives −1+2p on all the aligned differences. For p = 0, 2/9 and 1/4 the prediction is −1, giving 8 of 65. For p = 1/2 it gives zero and 3 of 65. For p = 1 it gives +1 and 20 of 65. Ties round away from zero. This sensitivity makes the single earlier success a poor basis for choosing a completion rule.

## Can the whole word histogram suffice?

These comparisons use a different construction. Move marks while keeping the entire individual histogram fixed. The table includes nested sets of matches and counts only disagreements between stable endpoints as splits.

| Words agree through width | Comparisons | Stable | Stable splits | Pairs with both signs of the difference across settings |
| ---: | ---: | ---: | ---: | ---: |
| 7 | 1,560 | 1,010 | 480 | 48 |
| 8 | 468 | 327 | 178 | 15 |
| 9 | 156 | 111 | 40 | 2 |
| 10 | 26 | 17 | 2 | 0 |
| 11 | 0 | 0 | 0 | 0 |

At strength 2.21 and damping .06, masks 723 and 725 have marks (0,2,5,12,15,23) and (0,2,5,13,16,23). Both have the same counts through width ten. Their windings were 0 and +1. Masks 724 and 726 also matched through ten and gave +1 and −1. Neither pair is related by a reflection. These examples disprove a rule based only on counts through ten for this family. We have no matching pair at eleven to challenge that width here.

The two pairs also matching every lag were 729 with 733 and 743 with 746. Both are reflections. Of 21 stable comparisons there were 16 splits. Excluding these leaves 464 splits in 989 stable comparisons at width seven. No pair split stably at all thirteen settings. Shared masks and nearby parameters make these repeated checks dependent.

## Why did order five work so often?

The proper-subset sum is exact whenever the remaining six-mark term vanishes. A local change insensitive to even one of the six marks cancels from that term. Every full mask spanned at least sixteen slots. The [stencil](PLAN.md#exact-bookkeeping) gives a time interval in which **all** six-mark contributions must vanish. The calculation then tests whether this lasts until the final changes.

Across all 59 complete masks and thirteen settings, 573 of 767 endpoints agreed across the five grids. The order-five rule got 570 of those. Its four principal predictions agreed on 593 of 767 endpoints. At matched resolution it got 3,056 of 3,068 endpoints. Only three masks had a nonzero six-mark term even transiently on any of the principal grids. All three had the shortest span, sixteen, at strength 2.2 and damping .054.

| Mask | Order-five forecast | Actual | Six-mark correction |
| ---: | ---: | ---: | ---: |
| 693 | +1 | 0 | −1 |
| 695 | +1 | 0 | −1 |
| 696 | 0 | +1 | +1 |

On the middle grid all three corrections appeared at 65.90. On the other principal grids the last changes came at 65.80, 65.925 and 65.975. Four- and five-mark launches changed together while the complete targets were already quiet. The correction is a difference of experiments. It does not require a simultaneous physical slip in the full field. Once an event can depend on the entire span, the stencil gives no further guarantee. It does not explain by itself why the other cases stayed quiet.

## Evidence and reproduction

All 40,859 trajectories passed the individual checks. Neither diagonal changed the signed history. The unsigned counts differed on 2,581 trajectories. Energy errors stayed below 5.62 × 10⁻¹⁰, peak charge discrepancies below 4.90 × 10⁻¹¹ and relative power discrepancies below 6.96 × 10⁻¹⁶. The minimum late chord exceeded .878. The last event was at 65.975. Every sparse endpoint check passed. The four previously studied masks reproduced the earlier signed results on all overlapping grids.

Run `python run.py 111` from the project root. Run `python -B experiments/111-subsets/check.py --details` to audit the tables, all subset identities, the signed symmetry and stencil constraints and the forecasts. [forecasts.csv](forecasts.csv) was prepared before launching the full targets. [trials.csv](trials.csv) contains the run summaries, [changes.csv](changes.csv) the signed and unsigned changes and [snapshot.csv](snapshot.csv) the sparse final phase readings. All statements about these trajectories are numerical and specific to the tested grids.
