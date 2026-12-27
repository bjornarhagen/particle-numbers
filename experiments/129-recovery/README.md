# 129 · How much of a ring must we see to know its shape?

**At 27 slots, eighteen always suffice. Seventeen can fail.** More generally, for a binary ring of n ≥ 6 slots the sharp width is **floor(2n/3)**. This holds even if all pair counts come free. The result for all lengths rests on the [written argument](PLAN.md). We make no claim of priority.

Imagine cutting a window of width k in a piece of paper. Slide it around the ring one slot at a time. Save each word you see, including repeats, then shuffle the list. Can a different ring give exactly that list? Rotating a ring is allowed. Turning it over can matter.

## A pair that needs the full width

Put three marks on a 27-slot ring. Compare positions **0, 8, 17** with their reflection **0, 10, 19**. The clockwise gaps are 8, 9, 10 in one direction and 10, 9, 8 in the other. No rotation changes one into the other. The pair counts match at every lag.

Every 17-slot window contains at most two marks. Pair counts therefore tell us how often we see each two-mark word. Subtraction from the one-mark totals gives the remaining counts. All 17-slot words match. An 18-slot window now sees all three marks. The middle mark is at offset 8 in one direction and 9 in the other. That single-slot shift reveals the orientation. A [three-gap construction](PLAN.md#lower-bound-with-three-marks) works at every length.

## Why a different pair cannot hide longer

1. The full-width readings determine how often **any three specified slots** are simultaneously occupied. Most triples fit in the window. The few that do not are almost equally spaced. Their counts follow by fixing a pair and summing over all possible positions of the third mark. [Details and the exceptional geometries](PLAN.md#what-hₖ-already-determines).
2. The rings would have at least one identical long word. Align it at the end of both rings. Their difference now fits in a short initial segment. Its Fourier transform is a polynomial of low degree evaluated at equally spaced points on the unit circle. Unless the difference vanishes, fewer than a third of the frequencies can be missing from both rings.
3. The triple counts relate the phases at different frequencies. The [main argument](PLAN.md#which-shifts-could-give-inconsistent-phase-ratios) uses [Kneser's addition theorem](https://arxiv.org/abs/1303.3539) to show that inconsistent phase shifts would have to be exactly the frequencies congruent to 2 modulo 4. Looking at four positions a quarter-turn apart then forces the remaining phase change to be an ordinary rotation.

The Fourier approach to triple counts follows [Jaming and Kolountzakis](https://nyjm.albany.edu/j/2003/9-12.pdf) and [Keleti and Kolountzakis](https://arxiv.org/abs/math/0603415). [Ota and Manada](https://www.jstage.jst.go.jp/article/transfun/E107.A/3/E107.A_2023TAP0015/_pdf/-char/en) give a criterion for uniqueness from particular substring data. [Luchinin, Puzynina and Rao](https://arxiv.org/abs/2412.03289) treat sets of scattered subwords, where readings can skip slots. Our question requires consecutive slots, occurrence counts and a guarantee for every input of a given length.

## Attempts to break the argument

* [Every binary ring at n = 6 through 18](widths.csv) gave 31,214 rotation classes in total. At the proposed width no two classes tied within a length. One slot earlier there were 37 tied pairs, all with equal lag counts. Each length had at least one. At 19, 23, 27, 31, 64, 97 and 137 we checked only the three-mark example.
* [Every candidate frequency support](frequency.csv) satisfying the symmetry and density conditions at n = 6 through 50 gave 469 cases. In 27 cases the tested ratio equalities alone left shifts unresolved, each time exactly 2 modulo 4. This includes abstract supports that need not arise from binary rings. The equality rules preserve multiplication by units because they start from symmetric conditions and each propagation step commutes with that permutation.
* Triple counts alone left 13 pairs tied across the exhaustive sizes. [Two controls](controls.csv) show the role of the hypotheses. Binary masks 315 and 441 at length twelve have identical triple counts but five missing frequencies. Two integer-valued signals at length eight have identical third-order correlations with only two missing frequencies. Both pairs are distinguished by their full-width readings.

## Extension after the plan

The same width works for **any alphabet with at least two symbols**. Here is a deduction from the proof, with no further enumeration. Number the symbols that occur, using the common one-letter counts, and encode symbol j by 3ʲ. Word counts determine products of any visible taps, including repeated taps. In the hidden-triple calculation use Σᵦ T(a,b) = (Σⱼ X(j)) C(a), with the two repeated-tap terms known from the pair readings. The argument through the exceptional shifts is unchanged.

In a column of four symbols the missing second harmonic requires the sum of the two even entries to equal the sum of the two odd entries. Base three gives a unique multiset of two powers of three for each such sum. Thus every nonconstant column is a rotation of (a,a,b,b) with a ≠ b. Its first harmonic is (a−b)(1−i) up to a fourth root of unity. The common phase factor preserves magnitude and hence must itself be a fourth root of unity. This finishes the same proof. Two symbols already give the lower bound. The weighted control above uses arbitrary integer values and preserves correlations through order three while changing the observed word counts.

## Reproduce

Run `python run.py 129` from the project root. Check the saved tables with `python -B experiments/129-recovery/check.py --details`. Bit j of a mask indicates position j, or a missing or unresolved frequency j in the frequency tables. All equality tests use exact arithmetic.

This is a guarantee for identifying the input ring. Predicting a wave's final winding from fewer readings is a separate question. See [121](../121-decks/) and [126](../126-gaps/) for tighter questions about matching fixed numbers of marks.
