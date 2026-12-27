# 114 · Losing marks can expose a hidden difference

**Randomly erase half the marks on average, and a tied detector develops a mean difference of exactly 1/2.** The effect has a simple cause. Random erasure turns a parity reading into a test of whether any selected mark was present. That test was available on the clean input too.

The mean is a poor guide to a single trial. On the 27-slot example, independent erasures gave the predicted positive sign only **46.04%** of the time. Repeating a read of the same damaged inputs never improves that result.

## How the loss changes the reading

Take odd p ≥ 3. Use the [general family from 104](../104-detectors/PLAN.md#families-to-challenge) with 9p slots. The 27-slot case here has **twelve** marks per ring. The sparse [seven-step example](../100-obstructions/) had six. Measure the X population minus Y after p updates of rule 90. Each slot takes the exclusive OR of its two neighbors at every update.

At step p each output is the parity of the inputs at a certain set of offsets O in its window of length 2p+1. Paths occurring an even number of times cancel. The offsets are 2j for which the binomial coefficient C(p,j) is odd. If the binary expansion of p has b ones, then k = 2ᵇ offsets survive. In particular 0 and 2p are included.

Without erasure, switching the k−2 interior inputs together leaves parity unchanged. With independent fair erasure of the original marks, an empty set of marked inputs still gives zero. If there is at least one active mark, its surviving bit is an independent fair coin. The parity is then fair no matter what the other bits do. Summing the probabilities gives half the original count of windows with any active mark. That count differs by one. The ordinary OR on the entire window still ties on the clean rings because other positions are already occupied.

For retention probability t the exact mean gap is

    2t² [1−(1−2t)^(k−2)].

It is zero at both extremes. The [derivation and controls](PLAN.md#which-noise-helps) use the same eight exceptional words as 104. Before step p every shorter word has equal multiplicity on the two rings. Thus these independent input channels preserve the earlier ties in expectation. Individual trials can break them.

| Examples of p | Active taps k | Retention maximizing mean gap | Maximum mean gap |
|---|---:|---:|---:|
| 3, 5, 9, 17, 33, 65, 129 | 4 | .75 | .84375 |
| 7, 11, 13, 137 | 8 | .85163 | 1.27507 |
| 15 | 16 | .90917 | 1.55332 |
| 31 | 32 | .94506 | 1.73190 |
| 63 | 64 | .96743 | 1.84310 |
| 127 | 128 | .98107 | 1.91012 |

The optimum depends on the binary digit count. For example 137 behaves exactly like 7 here. Changing the readout or the error matters. Symmetric independent flips at probability 1/4 leave parity tied but make the OR on all inputs distinguish the rings in expectation. With p = 3 that OR gap is 9/512. Keeping exactly six of the twelve marks on each ring gives a positive parity gap of 16/33. A common whole-ring flip, common total erasure or symmetric display noise all leave the parity means tied.

## What a repeat measures

We enumerated every thinning of both twelve-mark inputs. Independent trials allow 2²⁴ equally likely pairs of inputs. Sharing one random mask on the same physical sites, with the rings at their original orientations, leaves 2¹⁸ outcomes.

| Noise on the two inputs | Positive | Tie | Negative | Mean | Variance |
|---|---:|---:|---:|---:|---:|
| Independent | 46.04% | 15.78% | 38.17% | 1/2 | 101/4 |
| Shared at rotation zero | 44.53% | 15.99% | 39.49% | 1/2 | 101/4 |

These have equal means and variances but different sign probabilities. Two independent redraws halve the variance of the mean. Two reads of one frozen draw leave it unchanged. The one-sided variance bound gives a **sufficient** 1,919 independent trials to make a nonpositive mean at most 5% likely. This is a conservative guarantee. An observer who sees the surviving bits at registered sites can reconstruct both original masks by taking their sitewise OR. Nine independent trials are enough to reach 95% probability of recovering both masks exactly. That observer has much more information.

## Why rotating the second ring helps

After scoring we noticed that the same rotation minimized the variance for every p tested. **Shift Y by 2p before using a shared erasure mask.** For p = 129 the variance falls from 2,717/4 for independent erasures to 15/4. A rotation never changes the mean in this comparison.

Here is a retrospective proof for this family. Let c(A) be the number of starts where the active marked positions form the particular nonempty set A of absolute sites. Under shared fair erasure the centered parity readings from two different sets are uncorrelated. A fair bit present in just one of them makes the expected product of their parity signs zero. The same set has identical surviving bits on both inputs. Hence

    4V = Σ over nonempty A of [c_X(A)−c_Y(A)]².

The background B repeats every 3p slots. In a period it marks positions 1 through p−1 and then p+1,p+3,…,2p−2. X adds 0,2p,4p. Y starts with the same three extra marks and its background is B+p. Shifting Y forward by 2p restores B and leaves the same extra marks at 2p and 4p. Only 0 on X and 6p on shifted Y remain unmatched.

### Counting the affected sets

Write C for the common input. For a new mark m, each of the k starts m−a with a in O changes an old set Sₐ of C into Sₐ together with m. An empty old set has no variance. The two new marks have disjoint surroundings.

* For m = 0 the old sets are the positive differences u−a for u in O with u > a. They are distinct by their largest entries 2p−a, with one empty set at the last tap. There are k new sets and k−1 nonempty old ones.
* For m = 6p take the same description relative to m, with two endpoint changes. At a = 0 drop 2p, and at a = 2p include −2p. All k old sets are now nonempty. The changed first set can coincide only with the second, since its largest entry is 2p−2. Equality requires every even offset from 0 through 2p in O. To see this, equality says the positive interior offsets are exactly the positive offsets generated by subtracting two from taps greater than two. Starting from 2p forces all the others.

When these sets coincide, two equal old terms and two equal new terms each contribute four instead of two to the sum of squares. By the binary expansion criterion all taps are present exactly when p is one less than a power of two. Thus the minimum gives

    4V = 4k−1, with four added when p = 2ʲ−1.

### Why other rotations cost more

Any active window touching an unmatched mark contributes at least one to 4V. Such sets cannot occur on the opposite ring, and repeated copies only raise the sum of squares.

If the backgrounds differ, each ring has at least two unmatched marks separated by 3p cyclically, and one ring has at least three spaced by 3p. To verify this, write d for the shift of B on the second ring modulo p.

* At d = 0 with different backgrounds, use offset 2 within a block. Its unique occupied block per period changes on shifting, and no extra mark can occupy that offset.
* For 0 < d < p the first background has a mark at offset d repeated three times, where the second background has none. At most one of those three can be covered by the second ring's extra marks, which are distinct modulo 3p. Interchanging rings gives the reverse bound. For odd d, offset d+1 has two marks per period in the second background and one in the first. For even d, offset 1 has two in the first and one in the second. Neither set of extra marks can touch those offsets. This gives a whole unmatched triple on one side.

The k windows at any two of these marks in the same ring are disjoint as sets of starts. Thus 4V ≥ 5k, strictly larger than the displayed minimum since k ≥ 4.

Only two other rotations restore the background. At −p all three extra marks on each ring are unmatched. The three families of starts overlap only once per adjacent pair, so 4V ≥ 6k−4. At 5p the unmatched marks are 2p,4p on X and 5p,7p on shifted Y. Each pair shares just one start, giving 4k−2 in all. Two further old sets containing the common mark 0 are lost. At start 0 the remaining set includes the interior taps as well as 0. At start 7p it contains only 0. These are distinct and no other affected start includes 0, raising the bound to 4k. When all taps are present, starts 2p+2 and 2p+4 give the same marked set containing 4p. The removed and added sites are both blank. The same duplication occurs at 5p+2 and 5p+4 on shifted Y. These raise the bound by at least four more. Both bounds are strict against the corresponding minimum.

## Verification

The independent checker reproduced all 165 channel rows, 6,000 variance rows, 15 controls and both exact sign laws. It rebuilds the active offsets by propagating an exclusive OR backwards, recomputes the moments one Bernoulli bit at a time and matches physical subsets by their relative positions. We checked the retrospective minimum formula and its uniqueness against all 15 rotation profiles separately. The claims concern this detector and this repeated background. Neither the mean-gap optimum nor the variance optimum proves optimality for identifying an unknown input.

Run `python run.py 114` to reproduce the tables or `python -B experiments/114-noise/check.py --details` to verify them. [channels.csv](channels.csv) compares exact means with the predictions. [variance.csv](variance.csv) stores four times the variance and the sufficient repeat counts. [controls.csv](controls.csv) gives the optima, aligned and extreme variances, bitwise recovery counts and the small sign laws. Its shared-law columns use rotation zero. The column `aligned_x4` names the planned rotation −p, which also aligns the repeated backgrounds.
