# 130 · We broke both short winding fits

**Reducing damping broke two relations that had held at every tick in all 65 histories of [122](../122-visibility/).** At damping .03 both relations failed on all four grids. At damping .04 the first relation still missed by one at the end on every grid. Individual windings varied enough that no nonzero endpoint contrast passed the full stability test.

The first departure was much easier to predict than the final result. Using only runs with marks removed, we got the first tick and signed value right in **20 of 22** histories with a violation. Two further histories had false alarms. In a separate test at the earlier damping .066, a rule that had fitted 3,143 recorded endpoints passed only **five of twelve** new pairs.

## What a violation means

Use the 59 six-mark rings on 27 slots from [111](../111-subsets/), together with their reflections. Each W is the signed winding on the indicated [mask](masks.csv). At every tick compute two contrasts.

    U = W729 − W744 − W743 − W737
    V = W734 + W724 + W714 + W689 − W732 − W726 − W712 − W690

Suppose we give each possible fifteen-slot word a weight and sum the weights of all windows around the ring. If the answers reverse sign on reflection, **U and V must both vanish**. This follows exactly from the word counts. On this family, thirteen slots already allow every signed answer satisfying those two equations. Sixteen allow any signed answers at all. The [rank argument](PLAN.md#two-exact-tests-on-the-original-59-masks) was checked independently.

The waves are free to disobey the equations. A single violation at a tick means the minimum width of such a sum is exactly sixteen for those answers. A width-sixteen fit here tells us very little about the physics. Even arbitrary labels obeying reflection would fit, with independently chosen weights at each tick. A nonlinear function of the list of counts is a different model.

| Damping | Grids ever violating U | Grids ever violating V | U at 320 | V at 320 |
|---:|---:|---:|---|---|
| .05 | 0 | 0 | 0, 0, 0, 0 | 0, 0, 0, 0 |
| .04 | 4 | 2 | 1, 1, 1, 1 | 0, 0, 0, 0 |
| .03 | 4 | 4 | −1, 0, 1, 0 | −1, −1, −2, 0 |
| .02 | 4 | 4 | 2, 1, 1, 1 | 2, −1, 3, −2 |

The grid order throughout is base, fine, finer, time. A total of 17 of the 32 contrasts remained nonzero at time 320. The strict stability test requires every contributing full input to agree across grids, have no events after 120, pass the solver checks and have minimum late chord at least .7. At .04, for instance, both 729 and 743 ended at +1 on base and +2 on the other three grids. These two changes cancel in U. Agreement in a difference can hide grid dependence in each launch.

## Two ways the short sums failed

We held the launch normalization fixed while deleting marks. At each tick, Dⱼ is the same U or V contrast applied to the sum of windings of all j-mark subsets of each input. Thus D₆ is measured on the full masks. Subtracting all lower orders gives the contributions R₃ through R₆ by [inclusion-exclusion](PLAN.md#which-marks-can-change-the-result). Their sum is the contrast, and omitting the six-mark term gives the forecast D₅−D₄+D₃.

* **U cancels every triple, even across the whole ring.** At .04 it first became +1 at times 66.7, 66.95, 67.25 and 67.0. On each grid, the only term in D₆ that changed at that tick was ring 729 with marks at 0, 2, 6, 8, 15, 18. The only change among the weighted smaller terms was +1 from ring 549, the same pattern with slot 18 removed. These five marks span sixteen slots. On the three more refined grids the fifth-order contribution alone explains U throughout. On base, the fourth and fifth orders had already canceled each other for seven ticks, and the sixth order later became nonzero.
* **V retains just two triple shapes.** Its third order is twice W on 0, 7, 15 minus W on 0, 7, 16. At .03 the first triple gained a turn and the second made no net change. V first became +2 at times 65.9, 65.65, 65.625 and 65.625. At that instant all higher orders summed to zero individually. At .02 the same triple still gave the whole first answer, but its sign on base was opposite to the other three grids.

These statements concern signed sums. Simultaneous jumps do not establish that a particular zero followed the same path after deletion. The event contributions above can be read off by joining the nonzero weights in [terms.csv](terms.csv) to the signed increments in [changes.csv](changes.csv) via [trials.csv](trials.csv).

The proper-subset forecast passed its planned threshold of at least half the first violations. Both misses were V at .04. On base it was one tick late. On fine it sounded early with the wrong sign. Both false alarms were also V at .04, where the sixth order canceled what the proper subsets predicted on finer and time. For **V alone** the two-triple formula got nine of ten first violations right with no false alarms, one more hit than the proper-subset rule. It cannot detect U.

For the endpoint forecast, using the smaller inputs at time 120 missed **16 of 32** contrasts. Waiting until 320 still missed **13 of 32**. The two forecasts differed in seven cases. The first successful changes give little assurance about the end.

## The separate test at .066

The [old five-term sum](../122-visibility/README.md#a-smaller-rule-worth-challenging) gave zero on both sides of every new pair. We had added two terms after checking the smaller launches from 111. Together they count the triple at offsets 0, 2, 7 with slot 8 vacant, minus its reflected version. The [twelve pairs](PLAN.md#twelve-unseen-pairs-at-the-earlier-high-damping) put an extra mark at that neighbor on side Y. The revised prediction was (+1,0) on every pair. No winding data went into choosing the pairs.

| Pair IDs | Base (X,Y) | Each of fine, finer and time | Both sides stable | Matches revised rule |
|---|---|---|---|---|
| 0, 6, 7, 8, 10 | (+1,0) | (+1,0) | Yes | Yes |
| 1 through 5 | (−1,+1) | (−1,0) | No | No |
| 9, 11 | (0,0) | (0,0) | Yes | No |

The signed differences alone gave the same verdict. The old prediction (0,0) passed two pairs. Two counterexamples to the revised rule were stable on both sides. Even on the five unstable pairs the X inputs were individually stable at −1, two turns below their prediction. Each includes marks 6 and 7 together. This grouping is a retrospective clue to test. Moving a mark can affect several interactions at once.

### Can any nine-slot sum still fit?

**Yes, on the individually stable inputs.** This is a further fit selected after seeing the results. Applying the four-grid stability test to each input separately retained all 747 earlier masks at this setting, including deletions, and 19 of the 24 new ones. The rank of signed nine-slot counts rose from 11 to 17. The new inputs therefore exposed six independent choices of weights that the old measurements could not constrain.

Write D for the number of starts with the indicated positions marked minus the count with those positions reflected, leaving other slots free. Add the following four terms to the [seven already used](PLAN.md#twelve-unseen-pairs-at-the-earlier-high-damping).

    2D(0,1,5,7) − D(0,1,2,7) − D(0,1,2,8) + D(0,1,2,7,8)

Each term vanishes on all 747 earlier inputs. The new sum fits all 766 retained endpoints. Nine slots are necessary. On [earlier mask 35](../111-subsets/masks.csv), with marks at 0, 2 and 8, no eight-slot word contains all three. Its eight-slot counts match its reflection, forcing a signed prediction of zero. Its measured winding was +1.

There is a direct warning against extrapolating again. The very same fit gives −1 on all five excluded Y inputs. They gave +1 on base and zero on the other grids. To reproduce the comparison, use `turns` at setting 12 on the four principal grids of [111](../111-subsets/trials.csv) and at setting 4 here. For each retained input subtract its reflected nine-bit histogram and take the rational row rank. Evaluate the eleven signed counts by checking all 27 starts. This check is separate from the planned predictions and the automated audit.

## Detailed accounting

In the next tables each pair in the first two data columns is (first tick, signed value). All four-tuples list orders 3, 4, 5, 6. A dash means never nonzero. For .05 every tuple was zero through the run and there were no first ticks. To convert ticks to time divide by 10, 20, 40 or 40 respectively. All lower bounds from the discrete stencil held.

| Damping and grid | U first | Forecast first | R at first | First tick of each R | R at 320 |
|---|---|---|---|---|---|
| .04 base | (667,1) | (667,1) | (0,−1,2,0) | (–,660,660,730) | (0,1,−1,1) |
| .04 fine | (1339,1) | (1339,1) | (0,0,1,0) | (–,–,1339,–) | (0,0,1,0) |
| .04 finer | (2690,1) | (2690,1) | (0,0,1,0) | (–,–,2690,–) | (0,0,1,0) |
| .04 time | (2680,1) | (2680,1) | (0,0,1,0) | (–,–,2680,–) | (0,0,1,0) |
| .03 base | (647,1) | (647,1) | (0,0,1,0) | (–,639,639,719) | (0,−1,3,−3) |
| .03 fine | (1307,1) | (1307,1) | (0,0,1,0) | (–,1273,1273,1449) | (0,0,−3,3) |
| .03 finer | (2551,−1) | (2551,−1) | (0,0,−1,0) | (–,2542,2542,2895) | (0,0,1,0) |
| .03 time | (2609,1) | (2609,1) | (0,0,1,0) | (–,2535,2535,2851) | (0,−2,4,−2) |
| .02 base | (633,1) | (633,1) | (0,1,0,0) | (–,633,636,707) | (0,1,−3,4) |
| .02 fine | (1273,1) | (1273,1) | (0,1,0,0) | (–,1272,1272,1400) | (0,1,−2,2) |
| .02 finer | (2505,−1) | (2505,−1) | (0,0,−1,0) | (–,2504,2504,2742) | (0,−1,5,−3) |
| .02 time | (2515,−1) | (2515,−1) | (0,0,−1,0) | (–,2564,2515,2753) | (0,−3,4,0) |

| Damping and grid | V first | Forecast first | R at first | First tick of each R | R at 320 |
|---|---|---|---|---|---|
| .04 base | (691,−1) | (692,−1) | (−1,−1,2,−1) | (691,691,691,691) | (0,−3,5,−2) |
| .04 fine | (1495,−1) | (1434,1) | (0,0,0,−1) | (–,1434,1434,1434) | (0,0,0,0) |
| .04 finer | – | (2857,1) | – | (–,2857,2857,2857) | (0,0,0,0) |
| .04 time | – | (2841,−1) | – | (–,2841,2841,2841) | (0,0,0,0) |
| .03 base | (659,2) | (659,2) | (2,0,0,0) | (659,798,715,715) | (0,1,−6,4) |
| .03 fine | (1313,2) | (1313,2) | (2,0,0,0) | (1313,1398,1398,1398) | (0,3,−8,4) |
| .03 finer | (2625,2) | (2625,2) | (2,0,0,0) | (2625,2794,2794,2794) | (2,−9,7,−2) |
| .03 time | (2625,2) | (2625,2) | (2,0,0,0) | (2625,2809,2809,2773) | (0,1,−1,0) |
| .02 base | (645,2) | (645,2) | (2,0,0,0) | (645,717,717,717) | (0,0,2,0) |
| .02 fine | (1297,−2) | (1297,−2) | (−2,0,0,0) | (1297,1388,1388,1388) | (5,−19,25,−12) |
| .02 finer | (2597,−2) | (2597,−2) | (−2,0,0,0) | (2597,2861,2726,2726) | (4,−15,14,0) |
| .02 time | (2602,−2) | (2602,−2) | (−2,0,0,0) | (2602,2907,2772,2772) | (1,1,−8,4) |

## Audit and limits

Run `python run.py 130`. Verify the saved tables with `python -B experiments/130-constraints/check.py --details`. The [driver](constraints.py) uses the [111 solver](../111-subsets/subsets.py). The [checker](check.py) recomputes term weights by bit intersections, checks the two ranks, verifies event accounting and rebuilds all contrasts. [responses.csv](responses.csv) stores **increments** of D and R, including explicit start and end rows. Sum by tick to recover the values. Settings 0 through 3 correspond to .05 through .02 in descending order. Setting 4 is the .066 control.

All 2,080 trajectories passed the numerical checks. Maximum recorded energy error was 2.12 × 10⁻¹⁰ or less. Reflection and the symmetric mask gave the expected signs at every tick. The power comparison runs within each group of complete masks with matching lags. All 24 new control masks have different lag lists, so their zero relative differences compare each signal to itself.

The word and subset identities are exact on the recorded integers. The wave calculations use floating point. They give no enclosure of the trajectories, no proof of permanence after 320 and no claim about a continuum limit.
