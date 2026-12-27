# 112 · A moving boundary draws part of Pascal's triangle

**The sign changes in rule 146 trace one edge of a Sierpiński pattern.** We exposed more of it by changing where two sequences of marks meet. Then we moved one repeated mark two places. The new binary readings copied the next row of the original pattern on all **7,875 directly comparable cells**.

This is a pattern across a family of experiments. One point corresponds to two input rings and a signed difference of populations. The two rings always differ at the measured time, even when the number decoded from that difference is zero.

## How to read one point

Choose a row r ≥ 1 and a column h from 0 through r−1. Each row uses rings of length 9p with p=2r+1. In the [construction](PLAN.md#change-where-the-two-patterns-meet), increasing h moves the boundary between a solid and an alternating region by two slots. At h=0 the binary case gives the original [108](../108-fronts/) family.

In each ring update all sites together for p steps. For two states the rule is 146. A vacant center takes the exclusive OR of the neighbors, and an occupied center takes their AND. Count the ones and take X minus Y.

* **+2** decodes to 1.
* **−2** decodes to 0.

At row 2, column 1 the rings have 45 slots. The difference after five steps was +2. Moving the specified mark changed it to −2 while preserving the number of marks. At row 3, column 1 the original rings have 63 slots and give −2 after seven steps. That is one instance of the row shift.

## Where the triangle comes from

The inputs have identical counts of all words shorter than 2p+1. At length 2p+1 exactly eight words have different counts. Each output at step p depends on just such a window. The difference of the two ring populations therefore reduces to eight evaluations. One group of four cancels because the left endpoint loses its effect on the first update.

The other four differ at the ends of the same interior. Between the advancing endpoints is a boundary between solid and alternating sites. In a frame moving with that boundary, every second site on one side stays zero. Each remaining site updates by taking the difference between two adjacent values in the previous row, modulo the number of states. In binary, subtraction and addition give the same result. This is Pascal's recurrence. The [proof](PLAN.md#recovering-a-residue) tracks the endpoint signs and identifies the precise coefficient.

For m states we deliberately extend the gate. A vacant center takes right minus left modulo m. At any other center the output is the product of the two neighbors modulo m. We compare the full histogram of output states. The position and sign of a difference of magnitude two determine the residue. With k=r+1+h the decoded value is

    C(2r,k) modulo m,   equivalently C(2r,r−1−h) modulo m.

Thus the points sample the strict left half of the even rows of Pascal's triangle, in reversed column order. For binary inputs only 1,093 of the 8,128 values were one. Through row 2ʲ−1 the exact count is (3ʲ−1)/2. At each doubling of the row range this count triples and adds one. This is the familiar self-similarity of Pascal's triangle modulo two.

## The perturbation test

For h ≥ 1 move a single mark two positions in each copy of block W in both rings. This shifts the moving boundary and adds one isolated input to the recurrence. The new residue is

    C(2r,k−1) + C(2r,k+1) modulo m.

Compare with the original entry one row later, C(2r+2,k+1). Applying Pascal's identity twice shows that the difference before reduction is 2C(2r,k). It always vanishes modulo two. It can survive at every other tested modulus.

| States | Original nonzero out of 8,128 | Changed after move out of 8,001 | Equal to next measured row out of 7,875 |
|---:|---:|---:|---:|
| 2 | 1,093 | 2,046 | 7,875 |
| 3 | 1,960 | 1,810 | 5,952 |
| 4 | 2,183 | 3,590 | 6,852 |
| 5 | 2,523 | 3,072 | 5,387 |

The moved comparison omits h=0, where there is no such move. Comparing with a measured next row also excludes r=127. All 126 moved binary readings at that final row agreed with the formula for row 128, outside the measurement range.

## Why four states break the digit rule

For two, three and five states, one can multiply the binomial coefficients of corresponding base-m digits to get the residue. That shortcut made **816 mistakes** on the 8,128 unperturbed four-state cases. For example r=6, h=3 gives C(12,2)=66, leaving 2 modulo four. The base-four digits of 12 and 2 are 30 and 02. Choosing two from zero in the units place incorrectly predicts zero.

The exact rule for **nonzero** entries modulo four counts binary carries. For C(n,u) to survive modulo four, adding u and n−u in binary must generate at most one carry. This predicted all 2,183 surviving cells. The [counting argument](PLAN.md#counting-the-nonzero-cells) also predicted 1,936 nonzero three-state cells through r=121 and 837 five-state cells through r=62, the last complete scales in their respective bases. These are consequences of binomial arithmetic. The experiment does not identify primes from the wave dynamics or supply evidence about biological growth.

## Verification

All 64,516 local comparisons and all 24 summaries agreed with their specified formulas. On 376 additional full-ring comparisons, the pair counts agreed at every lag, all earlier population histograms tied and the first difference occurred at p with exactly the predicted signed histogram. The driver shares the evolving interior among translated windows and tracks both possible endpoint values. The checker shrinks each complete word directly, constructs Pascal rows by addition, and rebuilds the periodic rings independently.

From the project root run

```sh
python run.py 112
python -B experiments/112-fractals/check.py --details
```

* [cells.csv](cells.csv) contains each population difference vector in state order starting at zero, its decoded residue, the binomial prediction, the digit-product control and the unperturbed next-row prediction.
* [totals.csv](totals.csv) contains results at complete scales and the full measured range. A blank scale means the endpoint was set by the measurement limit. The column `next_equal` includes comparisons to the theoretical next row even at the boundary. The last two columns use only measured pairs.
* [rings.csv](rings.csv) reports the full-ring checks. The column `before` is the largest absolute difference in any state count before first reach.
