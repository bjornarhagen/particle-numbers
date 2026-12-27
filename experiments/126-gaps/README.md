# 126 · Six marks can hide their order for almost two thirds of a lap

**On 27 slots, the hardest six-mark pair needs 18 consecutive slots to distinguish. Excluding reflected copies brings this down to 13.** Both thresholds hold even if we also know every pair distance. Seven slots were enough for the [original pair](../102-windows/). The threshold depends on the arrangement.

Take the hardest pair. Read the marks clockwise from slot zero.

| Ring | Marked slots | Distances between successive marks |
|---|---|---|
| X | 0, 4, 8, 13, 18, 22 | 4, 4, 5, 5, 4, 5 |
| Y | 0, 4, 8, 13, 17, 22 | 4, 4, 5, 4, 5, 5 |

X and Y are reflections up to rotation. Count every oriented window, allowing it to wrap around. Through 17 slots the counts of every word agree. At 18 slots there is one window in each ring with both endpoints marked. Its marked positions are 0, 4, **9**, 13, 17 in X and 0, 4, **8**, 13, 17 in Y. That one-slot shift of the middle mark is enough for a directional cubic memory to distinguish them.

## The width for any ring length

For n ≥ 12, keep six marks. Let h be the last width at which two different rotation classes have the same counts. The worst case is

    max h = floor(2n/3) − 2 + [n ≡ 3 modulo 6].

The bracket is one when the condition holds and zero otherwise. **Add one to get the first width that identifies every ring.** Requiring matching counts at all ordered pair distances gives the same maximum. Every maximizing pair consists of reflections.

The [plan](PLAN.md) gives the argument. A window with marked endpoints records exactly the distances from mark to mark inside it. Its length is one more than their sum. The first difference therefore comes from the cheapest consecutive list of distances whose number of occurrences changes. At half a lap, the counts of single distances and ordered adjacent distances are already determined. This leaves just [eleven possible patterns of reordering](classes.csv) up to the symmetries specified in the plan. The reduction to eleven is a finite computational part of the proof.

Only rows 10 and 11 can stay tied strictly past half a lap. Row 10 alternates one repeated distance with three different distances. Row 11 uses two distances three times each. In row 11 the two orders agree even on every list of three successive distances. Four distances are needed. If the smaller distance is a and the larger b, the cheapest changed list costs 3a+b. This explains the extra slot for n ≡ 3 modulo 6. The two distances can differ by just one when their sum n/3 is odd.

### Results of the planned checks

We counted **98,975 rotation classes** across all nineteen lengths from 12 to 30. At width floor(n/2) there were 227 tied pairs in total. All were mirrors. The two constructions recovered each of the 84 pairs that lasted strictly beyond half a lap, with no extras. On 27 slots, [122](../122-visibility/README.md#all-six-mark-rings-of-length-27) and this calculation agree on all 29 pairs being mirrors at width 13 and on the single remaining tie at 17.

Here are selected maximum values of **h**, before adding one. The final column imposes both restrictions.

| Slots | All pairs | Exclude mirrors | Exclude mirrors and match pair distances |
|---:|---:|---:|---:|
| 12 | 6 | 5 | 5 |
| 13 | 6 | 5 | 2 |
| 16 | 8 | 7 | 6 |
| 21 | 13 | 9 | 9 |
| 26 | 15 | 12 | 6 |
| 27 | 17 | 12 | 12 |
| 28 | 16 | 13 | 7 |
| 29 | 17 | 13 | 7 |
| 30 | 18 | 14 | 14 |

The direct tests of 43 constructions included nine larger ring lengths. At 137 slots, gaps (1,43,1,45,1,46) and their reversal first separate at 90 slots, as the same general formula predicts. We did not enumerate all inputs at those larger sizes.

## A further result for pairs other than reflections

This extension was derived after the plan was fixed. Two independent reviews checked the argument. The last two columns of [the full enumeration](sizes.csv) for the nonmirror comparisons, `nonmirror` and `lag_nonmirror`, also agree with it for every n from 12 to 30.

Put t = floor(n/2). **A nonmirror pair can stay tied through t−1 for every n ≥ 12. If the pair must also agree at all pair distances, this is possible exactly when 3 divides n.** For the other lengths this gives an upper bound of t−2 with matched pair distances. The table shows that the actual value can be much smaller.

### Constructions

The [plan](PLAN.md#why-the-first-nine-rows-cannot-last-past-half-a-lap) gives examples with matched pair distances for multiples of three. For all other lengths use the following substitutions in the [symbolic rows](classes.csv). Letters a, b and c stand for symbols 0, 1 and 2, respectively.

| Length | Row | a | b | c |
|---|---:|---:|---:|---:|
| 6q ± 2 | 1 | q | q ± 1 | unused |
| 6q + 1 | 2 | q | q − 1 | q + 2 |
| 6q − 1 | 2 | q | q − 2 | q + 1 |

In row 1 the smallest changed cost is min(3a,a+2b). In row 2 it is min(3a,a+b+c,2a+b,2a+c). These equal t−1 in each case. Even the four smallest distances together cost more. The lower limit on n gives q ≥ 3 in the last row of this table, so every distance is positive.

### Why the adjacent counts must still agree

Take k=t−1 and suppose a pair agrees through k. Call a distance between consecutive marks a gap. At most one gap can be ≥ k because 2k+4 > n. All smaller gaps are visible and a missing one follows from the sum. Both lists thus have the same six gap values with multiplicities.

Suppose some ordered adjacent counts differ. Regard them as a matrix of counts of transitions from one gap value to the next. Each row and column total is fixed by the single counts. A changed entry must have its two values summing to at least k.

1. Choose the smallest value p occurring in any changed entry. Reverse both lists if necessary so p occurs as a row. Take an excess p→r in X and an excess p→s in Y. Then r≠s. To balance column s, X has an excess q→s for some q>p. All four sums of one of p,q with one of r,s are at least k, since q+r > p+r.
2. If p,q,r,s occupy four distinct positions, their sum is at most n−2 ≤ 2k+1. All four cross sums would then lie in {k,k+1}, by pairing each with its complement. This is impossible since the largest minus the smallest is (q−p)+|r−s| ≥ 2.
3. The two excess transitions in X cannot share a start or share an end. An overlap p=s already requires two occurrences of p, because Y contains p→p. The only way to lack four distinct positions is therefore r=q=b with b occurring just once. X contains p→b→s. Since b and s differ and both p+b and p+s are at least k, the remaining three positions sum to at most n−(2k−p+1) ≤ p+2. None exceeds p.
4. In Y the successor of b has changed. It must be at least p, cannot be b and cannot be s. Only p remains possible, which also excludes s=p. Thus s>p and s occurs just once. The changed predecessor of b in Y must be s. In X the changed successor of s must be p, since b already follows p. The two lists contain p,b,s,p and p,s,b,p. The other two gaps must both be 1 by the same budget. These are reflected copies.

Thus a nonmirror pair still tied at k has **the same ordered adjacent counts**. The eleven-row reduction applies one slot sooner in this case.

### Where divisibility by three enters

The ordered pair distances between marks come from sums of one through five consecutive gaps. The one- and two-gap sums already match. So do five and four by taking complements in n. The remaining three-gap sums must match as multisets.

In the nonmirror rows 1, 2, 4, 5 and 7, the changed triples in [classes.csv](classes.csv) have incompatible costs. For example, in row 2 the cost 3a would have to equal 2a+c or 2a+b. In row 7 cancel the shared cost 2a+b, after which 2a+d would have to equal 2a+c or a+b+d. Each option equates two distinct symbols. In rows 1, 4 and 5 use the costs 3a, a+2b and 2a+b respectively for the same contradiction.

In row 8, after equal costs cancel, the remaining pair 2a+b, 2c+b must match a+2b, a+2c. This forces a+b=2c, hence n=6c. In row 9 the remaining pair 2a+b, b+c+d must match a+2b, a+c+d. This forces a+b=c+d and n=3(a+b). The planned constructions attain the bound in both cases.

## A detectable difference can still become very small

The [directional cubic memory](../102-windows/README.md#what-a-history-of-cubic-readings-measures) detects the first available difference in rows 10 and 11 for **every positive geometric retention r except 1**. At r=1 the two mirror images agree on every reading. Averaging over both directions also makes them agree. Complementing every bit reverses the sign of the contrast because the lower moments agree. The [plan](PLAN.md#does-a-directional-memory-see-the-first-available-word) derives these statements. Integer comparisons at r=1/2 tested the signs and the folded and complement controls.

For the row 11 maximum at n=6q+3, the raw gap in the sum of cubes is 6r^(n−2)(1−r). This gives two different optima on 0<r<1.

* The **raw** maximum occurs at r=(n−2)/(n−1). At that choice the factor r^(n−2) tends to 1/e. This is the exponential limit of an optimized geometric weight.
* The **normalized** memory in [99](../99-memory-ring/) divides by the number of slots and the cube of the total weight. Its optimum satisfies 2 tanh(ns/3)=n tanh(s/2), where s=−log r. The [derivation](PLAN.md#retention-and-attenuation) gives −n log r → 3.102065… and a maximum gap asymptotic to 37.467641…/n⁵.

| Slots | Raw optimal r | Raw attenuation | Normalized optimal r | Maximum normalized gap |
|---:|---:|---:|---:|---:|
| 15 | 0.928571 | 0.381592 | 0.811886 | 4.970 × 10⁻⁵ |
| 27 | 0.961538 | 0.375117 | 0.891222 | 2.617 × 10⁻⁶ |
| 123 | 0.991803 | 0.369395 | 0.975092 | 1.331 × 10⁻⁹ |
| 963 | 0.998960 | 0.368071 | 0.996784 | 4.524 × 10⁻¹⁴ |

These figures concern a specified readout. A detectable difference in exact arithmetic can fall below a practical noise floor. They give no guarantee about the response of the wave simulation.

## Audit

Run `python run.py 126` from the project root. Check the saved evidence with `python -B experiments/126-gaps/check.py --details`. The [driver](gaps.py) generates gap lists and count classes. The [checker](check.py) independently generates binary rings and checks complete windows. It also searches all orders with the same transitions for each of the 203 equality patterns of six positions. The retention check maximizes the original finite sum directly.

In [sizes.csv](sizes.csv), `all` gives complete counts up to rotation. `last` is h, `ties` counts pairs tied there, `half` counts ties at floor(n/2), and `past` counts those still tied one slot later. Example rows list the actual gaps. `triple` gives interior position and signed count difference at the first differing width. `cube` gives the raw difference multiplied by 2^(3h) at r=1/2, and `folded` adds the corresponding reflected difference. In `tune` rows, `retention` and `gap` refer to the normalized optimum. Blank cells are unused.
