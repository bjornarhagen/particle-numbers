# 150 · How many groups can we protect at once?

**Any cyclic order of 13- and 14-slot spacings now has a proved winding history through tick 6,000. Every order with up to eleven groups permanently keeps one turn per 14-slot spacing.** Two new launches suffice, together with two from [139](../139-contact/). The conclusion applies to forward groups on the specified discrete wave.

## A turn count from one-slot frequencies

Use only forward groups. Each has marks at offsets 0,2,6. Allow a short spacing of 13 slots or a long spacing of 14 between successive starts, including the closing gap. Let n be the number of slots and M the number of marks. If there are k groups and m long gaps, then

    M = 3k,    n = 13k + m.

The [plan](PLAN.md) asks whether the total winding at tick t equals kU(t)−(k−m)[t≥1593], where U is the isolated history of 0,2,6 on 27 slots. Substitution gives a rule using only n and M.

| Time | Winding |
| --- | --- |
| Before tick 1,593 | M · U(t)/3 |
| From tick 1,593 within the guarantee | n − 13M/3 |

The second line uses U=1 from tick 1,413 onward. Thus a reader given only the numbers of zero and one slots can recover the entire winding history in this family. This simple consequence became apparent after the plan. The restrictions matter. A new spacing or reversed group can change the contribution while leaving those two counts unchanged.

## Four references for every order

Imagine standing at the start of a short gap. The previous and next gaps may be short or long. There are four choices. Another four have a long gap in the middle. The four periodic references together cover all eight choices.

| Ring | Spacings, S=13 and L=14 | Triples seen in cyclic order |
| --- | --- | --- |
| g13 in [139](../139-contact/) | S | SSS |
| g14 in 139 | L | LLL |
| A | SSL | LSS, SSL, SLS |
| B | SLL | LSL, SLL, LLS |

At each group cut the ring 3½ slots after its start. A sector runs from that cut to the next. Aligning four groups, from the one before the sector to the one after its far endpoint, fixes the launch close to every bond in the sector. Any remaining change starts at least 2,880 grid sites away. The [weighted comparison](PLAN.md#why-a-triple-can-suffice) bounds the difference it can cause through tick 6,000 by 2⁻³⁰⁰ in field amplitude.

The same proof transfers every zero and every exclusion within a sector. It preserves the tick, bond and sign of each zero while allowing a change of position inside the cell. The four references cannot be combined by gluing their complex fields exactly. At the cut between two sectors the two reference values can differ slightly. The true field lies within the error bounds from both references.

## Which claims survived?

Every one of the six sectors on the two new rings matched the corresponding one-group list of signed events. That gives 525 exact matches of tick, bond and sign, no omissions or extras, and zero matches after shifting the predictions by one slot. Each short spacing has 44 gains and 44 losses. Each long one has 44 gains and 43 losses. The net histories matched on every tick. All 4,068 candidate cells of the new launches were resolved. Rings A and B passed both protection tests and the [125 convergence test](../125-limits/) with permanent winding 1 and 2 respectively.

The [plan](PLAN.md) predicted permanent protection for all orders through eight groups. The first failures of the sufficient energy bound were at **twelve**. These are the complete certified classes from that test. Read m as the count of long spacings.

| Groups k | Certified m |
| --- | --- |
| 1–11 | Every m |
| 12 | 0–5 or 8–12 |
| 13 | 0–4 or 11–13 |
| 14 | 0–3 or 12–14 |
| 15–17 | 0–3 or k−1 through k |
| 18 | 0–2 or 18 |
| 19–21 | 0–2 |
| 22–28 | 0–1 |
| 29–32 | 0 |

Both protection tests passed for 111 classes. A further 41 passed the midpoint test alone. The other 408 had no certificate **from this worst-order test**. They can still contain protected rings. For example, a ring of 32 long spacings repeats the protected single-group ring 32 times. By uniqueness the whole trajectory repeats and the winding multiplies by 32.

## From local approximations to a permanent statement

At time 150, the terminal layers rounded to the nearest multiple of 2⁻⁴⁰ give a convenient reference. Rounding, integration errors and the local transfer error together move each complex value by less than 2⁻⁴⁰. A sector contains local kinetic and potential terms and a gradient term for each bond. The last bond reaches into the next sector. We bound it using both endpoints from **one** reference. This counts every energy contribution exactly once, even though the sector is open.

The [sector records](sectors.csv) give a center and an error for each contribution. Sum the upper endpoints along any spacing list to bound the full energy. We also need the true distance of each chord from zero. The same radius of uncertainty applies to the entire chord by linear interpolation.

To cover every order at once, keep the two most recent spacings. Appending the next spacing completes a triple and gives the energy cost of the middle one. For each starting pair, ending pair, number of steps and number of long gaps, retain the largest possible total. Return to the starting pair to close the ring. The [bounds](bounds.csv) keep a word attaining the largest upper bound for each k,m. A different calculation based on runs of equal letters verifies the maxima.

For example, suppose one spacing occurs n times in r runs, of which s are singletons. It sits between two copies of the other spacing s times, starts a nonsingleton run r−s times and ends one r−s times. That leaves n−2r+s positions with both neighbors the same. The two letters have the same number of runs when both occur. Any allowed run lengths for them can be interleaved. Thus no higher-order correlations are needed to maximize this energy bound.

## Why the first two tests failed

The midpoint test compares an upper bound on the energy along a path of midpoint polygons with a lower bound on the cost of a possible winding change. At k=12 the largest upper bounds for six and seven long spacings come from collecting the long spacings into a single run.

| m | Largest upper H | Midpoint path bound | Barrier after correction | Pass |
| ---: | ---: | ---: | ---: | --- |
| 5 | 1.115736 | 1.161337 | 1.178758 | Yes |
| 6 | 1.293319 | 1.346177 | 1.329668 | No |
| 7 | 1.470901 | 1.531018 | 1.509464 | No |
| 8 | 1.648483 | 1.715858 | 1.717497 | Yes |

The bound on energy grows with the number of long spacings. So does the cost of changing a winding of that size. It is the **gap** between these bounds that matters. At eight long spacings the barrier has just overtaken the energy bound again.

The arrangement still matters for the energy itself. On the two four-group examples, adding the appropriate [sector contributions](sectors.csv) gives disjoint intervals for the true half-step energy at time 150.

| Order | Center to nine decimals | Error including displayed rounding |
| --- | ---: | ---: |
| SSLL | .381662065 | < 4 × 10⁻⁹ |
| SLSL | .309380427 | < 4 × 10⁻⁹ |

Both arrangements have the same winding at every tick and permanently keep two turns. These intervals come from the local comparisons, without launching either four-group ring directly.

## Verification

Run `python run.py 150` at the project root. Run `python -B experiments/150-chains/check.py --details` to audit sector placement, local energies, maximal costs and both [115 protection routes](../115-protect/). Add `--replay` to reconstruct the two new launches. Verification from launch also requires the full replays of [124](../124-triples/) and [139](../139-contact/). The [trial records](trials.csv) use the [119](../119-launch/) conventions and the convergence tests of [125](../125-limits/).
