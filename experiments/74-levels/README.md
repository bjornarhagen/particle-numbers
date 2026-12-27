# 74 · A cloud can reveal its starting shape and hide its age

**Three exceptionally clear groups appeared in the field readings. They identified the three starting profiles.** Inside each group the cloud had already contracted a different number of times. On two new profiles, the groups distinguished only 2 of 80 pairs with different counts at the same time and energy.

We disturbed each cloud once and then let it evolve. Every launch had a partner with the opposite radial current. Each pair began with equal energy, charge and field magnitudes. That gave us two clocks running at close to the same rate but with different phases. At the same time, one cloud could have contracted once more than its partner.

## What the observer saw

We recorded one field snapshot every 100 time units from 1,100 to 5,000, regardless of the breathing rhythm. Each snapshot gave the three field components at eight radii. We aligned the internal directions at radius 1 to remove a common rotation. The observer saw neither earlier readings nor the launch, elapsed time or count. We tested the core and the exterior separately.

We let a grouping algorithm try 2 through 16 groups on the 480 training snapshots. It kept the separation with the best **silhouette**, which compares distances within a group with distances to other groups. A value near one means the groups are well separated. We then froze the group centers and assigned each of the 880 remaining snapshots to its nearest center.

Only afterward did we count the peaks of charge inside radius 12, starting at time 1,000. The two smoothing windows gave the same count on all 1,360 readings. Successive peaks were 427 to 789 time units apart.

| Input | Groups selected | Silhouette | Equal counts grouped together | Different counts separated |
| --- | ---: | ---: | ---: | ---: |
| Core | 3 | 0.995 | 43.9% | 59.3% |
| Exterior | 3 | 0.916 | 47.9% | 55.1% |
| Synthetic staircase | 8 | 0.961 | 100% | 100% |
| Smooth decay | 2 | 0.654 | 94.1% | 51.2% |
| Pure oscillation | 7 | 0.565 | 14.9% | 85.6% |

The last two columns use all pairs from distinct launches in the new-profile block. The [plan](PLAN.md) required an average of at least 90% on each test block. Neither physical measurement passed. For the core, the three training groups each held all 160 snapshots of one profile. Even the smooth decay cleared the separation threshold of 0.60. A clear split alone is weak evidence of discrete levels.

The synthetic staircase advances once at each of seven independently jittered times. We withheld its number of levels from the algorithm. It recovered every level in all four test blocks. The controls also include a small oscillation at the event rhythm.

## What if we supply the answers during training?

For this second test we used the training counts as labels. Each group predicted its most frequent count. A second rule copied the answer from the nearest training example. The clocks had access to elapsed time, and the scaled clock also used the launch parameter w to estimate the event rate by a linear fit on the training runs. All entries are exact matches.

| Readout | New profiles | Changed push shape | Intermediate strength | Finer grid |
| --- | ---: | ---: | ---: | ---: |
| Core group | 14.1% | 15.8% | 14.4% | 14.4% |
| Nearest core | 13.1% | 12.5% | 13.1% | 13.8% |
| Nearest exterior | 13.8% | 91.3% | 13.1% | 13.1% |
| Elapsed time | 33.8% | 32.9% | 33.8% | 33.1% |
| Scaled clock | 71.3% | 75.4% | 71.3% | 71.9% |
| Absorbed charge fraction | 53.1% | 2.1% | 0% | 0% |

**Why did the exterior get 91%?** The changed-shape runs reused the three training profiles. Looking back at the 240 nearest training snapshots, all came from the same profile as the query and 217 matched its time exactly. Removing training examples taken at that exact time reduced correct counts from 219 to 47. This extra check shows how a detailed waveform can help identify a moment in a familiar trajectory. The effect did not transfer to new profiles.

We also asked for a continuous quantity, the fraction of the initial charge absorbed at the edge. In the new-profile block the core groups predicted this with mean absolute error 2.229 × 10⁻⁸. Always guessing the training median gave 2.227 × 10⁻⁸. The [score table](scores.csv) includes the continuous errors for every applicable rule. An observer who already knew the absorbed fraction could sometimes estimate progress. That readout depended strongly on the launch.

## Where did counting begin?

We restarted one run at time 2,500 from exactly its two field layers. The restart and the uninterrupted evolution ended with identical layers. At time 5,000 the count was **nine since time 1,000, or five since restart**. The field cannot select an arbitrary external starting convention. Our main comparisons kept the convention fixed.

These tests do not rule out a record in other observables or in a system where the starting event physically resets a counter. They test these instantaneous samples, the specified grouping method and weak spherical contractions.

## Reproduce

Run `python run.py 74` to regenerate [34 launches](trials.csv), [peak signals](series.csv), [snapshots and assignments](states.csv) and [scores](scores.csv). The [driver](levels.py) uses the equations of [17](../17-radial/). The largest relative charge accounting error was below 5.6 × 10⁻¹⁴. The fit profiles were w = 0.984, 0.986 and 0.988. The new profiles were 0.985 and 0.987. All later comparisons except the changed shape also used these new profiles.

Nearest matches use the first training row in a tie. For the scaled clock, linear interpolation at an intermediate w can put two examples equally close. We made the tie rule explicit to within 10⁻¹⁰ cycles after checking the effect of roundoff. This left all scores unchanged. To reproduce the extra time exclusion, set exterior distances to training rows with the same time to infinity before taking the nearest neighbor.

The [checker](check.py) recomputes the event counts, the search for groups, the synthetic controls and all 44 score rows. The many pairs share snapshots and the snapshots share launches. The percentages describe these records.
