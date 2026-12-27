# 148 · What happens when the groups face different ways?

**The orientation of neighboring groups can turn one loss into a gain.** On two rings with identical counts of all nine-slot words, this gives zero permanent turns on one ring and two on the other. For any number of groups with spacings from 11 to 18 and arbitrary orientations, ten-slot counts determine every winding reading through tick 2,100. This makes ten the smallest sufficient width.

## Reversing one group at a time

[139](../139-contact/) considered repeated groups 0,2,6 on a ring and the reflection of that whole ring. Here we allow **each** group to be forward (+) or reversed (−). Measure from the first marked slot of a group. A reversed group has offsets 0,4,6. Keep the [same sampled wave](PLAN.md) and let each spacing between starts range independently from 11 to 18, including the final spacing back to the beginning.

A spacing g has a history H(g,t) from [139](../139-contact/). This counts the net gain of turns up to tick t in a sector between forward groups. To adapt that history assign each sector the following signed contribution.

| Left and right groups | Contribution |
| --- | ---: |
| ++ | H(g,t) |
| −− | −H(g,t) |
| +− or −+ | 0 |

### Why opposite groups can cancel

Cut each group halfway across slot 3. For a sector of spatial bonds, count each of the two boundary bonds with weight one half. All others have weight one. Adding the sectors counts every bond exactly once, and reflecting a sector now treats its two ends the same.

With opposite end groups, extend the two groups periodically at equal spacings, alternating directions. Reflection in the middle of the sector preserves the marks. It preserves the entire trajectory because the initial pulse and wave update respect that reflection. Thus each event has a partner at the reflected bond at the same tick with opposite sign. On a bond bisected by the reflection axis the two endpoints would have identical histories, excluding a single transverse crossing. Checking all candidate cells also excludes unresolved zeros.

A new ring need have no reflection symmetry. Here the distance from the two end groups to the other marks matters. The [comparison argument](PLAN.md#whats-different-when-the-groups-face-each-other) uses the alternating reference only for this particular sector. It transfers all zero classifications through tick 2,100 as long as both amplitude and error checks pass. This also applies to the two sectors on either side of a shared cut. For like groups the same argument uses the forward reference or its reflection.

## Nine slots miss a difference of two turns

Both test rings have 69 slots, with starts at 0,13,27,41,55. The first spacing is 13 and the other four are 14. Only the orientations differ.

| Ring | Orientations | Winding at tick 1,592 | Event at 1,593 | Permanent winding |
| --- | --- | ---: | --- | ---: |
| A | +++−− | +1 | Loss on bond 1,409 | 0 |
| B | −−+++ | +1 | Gain on bond 1,149 | +2 |

Both rings have three forward groups and two reversed groups. In nine consecutive slots any marked subset crossing a gap can only be the pair of nearest endpoints. They are seven or eight slots apart. The closest third mark would add at least two slots of separation, requiring a word of length at least ten. Each cross-group pair count agrees. Internal subsets also agree because the orientation counts agree. By inclusion and exclusion the two complete nine-slot word histograms coincide. We checked directly that ten slots are the first to distinguish them.

The crossing of the **13-slot spacing** explains the difference. On A its groups both face forward. On B they both face backward. The bond at 1,409 reflects to 128(13+7)−2−1,409 = 1,149 and the sign reverses. One ring loses the turn that the other gains.

The winding predictions agreed at all 6,001 readings on both test rings. Each had 436 signed zeros. Every predicted sign, tick and bond matched, with no extras. Shifting all predictions by one slot gave zero matches. The [boundary checks](boundaries.csv) found no occupied cut bonds and no symmetry mismatches. All eight alternating reference rings kept zero winding at every reading. At spacing 11, for example, the +− sector contained 45 gains and 45 losses while −+ contained 54 of each. The net history misses this distinction.

The ten new launches resolved all 17,892 candidate cells, passed both [115 protection tests](../115-protect/) and passed [125's convergence test](../125-limits/) at time 150. The permanent conclusions cover these rings and their exact repetitions. The general conclusion for arbitrary arrangements stops at tick 2,100. Matching the two test rings beyond that time extends the observations only on those rings.

## Reading the result from ten-slot counts

For j from 6 to 9, form cⱼ by counting marked triples with offsets 0,2,j and subtracting the count with offsets 0,j−2,j. Extra marks in between are allowed. Each triple fits in ten slots, so counting complete ten-slot words with repetitions suffices. Let σ be +1 for a forward group and −1 for a reversed group.

The count c₆ adds σ over all groups. For j=7,8,9 the contribution from a group with its successor is zero unless their spacing is j+4. At that spacing the contribution is minus the mean of the two signs. All 32 local cases fit into one short check. Start at any mark of the first group. Looking up to nine slots ahead reaches at most the next group. The second group starts at least 11 slots ahead of the first start and the third starts at least 22, beyond even the reach of the last mark at offset 6.

For g≥14 the histories H(g,t) equal the isolated forward history U(t) from [124](../124-triples/) within the proved interval. Each group belongs to two adjacent sectors, so summing the sector signs with weight one half per endpoint gives c₆. Correcting the three short spacings gives

    W(t) = c₆ U(t) + Σ_{j=7,8,9} cⱼ (U(t)−H(j+4,t)).

At tick 2,100 the 11-slot contribution has returned to U=1, while the contributions at 12 and 13 have vanished. Thus W=c₆+c₈+c₉. The order of words around the ring is unnecessary in this calculation.

## Verification

Use `python run.py 148` at the project root. Run `python -B experiments/148-mixed/check.py --details` for independent checks and add `--replay` to reconstruct the ten new trajectories. Verification from launch also uses the full replays of [124](../124-triples/), [136](../136-approach/) and [139](../139-contact/).

The [launch tables](trials.csv) follow [119](../119-launch/) and [125](../125-limits/). The [boundary records](boundaries.csv) check reflection and the two cuts. The [transfer records](transfers.csv) compare signed zeros by tick, bond and sign. The [changes](changes.csv) give the predicted and measured windings when any value changes, plus endpoints.
