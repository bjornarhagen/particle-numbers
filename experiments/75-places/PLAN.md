# 75 · What if the base depends on the place?

We have already seen the [61](../61-golden/) trajectories and the [66](../66-radix/) single-digit search. This is a retrospective comparison on those records. The following rules are fixed before comparing the new representations.

## Different rules for the places

1. Use a positive integer base bⱼ ≥ 2 at fractional position j. Its place value is 1/(b₁⋯bⱼ), and the digit ranges from zero to bⱼ − 1. For bⱼ = j + 1 the repeated digit 1 gives e − 2 in the limit. Save the first one through seven fractional places. Test every legal finite string at each length against the equally spaced fractions with the same denominator.
2. Compare with a **fixed real base**, φ = (1 + √5)/2. Use binary digits with no adjacent ones and place values φ⁻ʲ. The two digits 01 give exactly the golden angle in turns. Count valid strings, including leading and trailing zeros, at lengths 6, 10 and 14. Predict 21, 144 and 987 distinct angles. Compare with integer mixed bases (3,7), (2,3,4,6) and (3,7,47), respectively. These give equal numbers of representable values. Written lengths and digit alphabets differ.
3. For every circular list of angles compute the widest gap and the exact mean squared distance to the nearest angle for a uniformly chosen step by integrating over each gap. Compare to a direct numerical check at 65,536 uniformly spaced midpoints. Predict a strict advantage for equal spacing in this **one-step, uniform** test. It need not hold for individual physical angles or long sequences.

## Exact examples and synthetic controls

For the golden angle, 55/144 turns, e − 2 and √2 − 1, report nearest labels, one-step errors, circular error after 144 steps and root mean square circular error across steps 1 through 144. Use both equal-capacity lists at all three sizes. Keep exact identities separate from numerical near misses. In particular, test whether 0.01 in base φ can be finite yet never repeat exactly as a rotation. Compare with the two-digit finite angle 0.47 in base twelve from 66. For the factorial example include the reduced period of each truncated all-ones step and the actual miss of e − 2 at that lag. No scan over other constants.

## Test on cloud measurements

Use the primary peak detector of 61 (stride 2 and half-window 80) on cases 0 through 9. Estimate a constant fractional turn by the difference in unwrapped turns across 36 earlier intervals, divided by 36, dropping whole turns. Use only those earlier endpoints to choose each nearest representable step by circular distance. Break ties within 10⁻¹³ turns toward the smaller value. Never use later peaks to select a label, length or digit rule.

Predict all 144 subsequent directions from the shared anchor. Score the root mean square of their circular errors in degrees. Also test a noiseless sequence rotating at each training step, the unrounded training estimate and the independent Ω/σ prediction from 61. Include ordinary binary with 7 and 10 fractional places as context for nearby capacities. These have 128 and 1,024 values and do not enter the equal-capacity verdict.

Our primary challenge is whether the φ representation at 10 places has lower error than the uniform 144-value list in **at least eight of ten records**, including both grids for w = 0.983 and 0.985. Use a strict improvement above 10⁻⁸ degree. Report the other sizes regardless of outcome. These are repeated grids for five profiles, not independent random draws. A win on this sample would motivate new trajectories. A shorter label for a constant alone cannot predict a measured wave.
