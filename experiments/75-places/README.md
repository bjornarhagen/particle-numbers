# 75 · A base that changes with the place

**A repeated digit can describe an irrational number. A two-digit angle can rotate forever without returning exactly.** Both effects follow from the place values. On the measured clouds a short description was a poor guide to the next 144 directions.

## One repeated digit for e

Let the allowed digit count depend on the position j. Start with two choices, then three, then four, and keep going. At each step divide the previous place value by the new base. The first few positions look like this.

| Position | Allowed digits | Value of a 1 | Running sum of ones |
| ---: | --- | ---: | ---: |
| 1 | 0, 1 | 1/2 | 1/2 |
| 2 | 0 through 2 | 1/6 | 2/3 |
| 3 | 0 through 3 | 1/24 | 17/24 |
| 4 | 0 through 4 | 1/120 | 43/60 |
| 5 | 0 through 5 | 1/720 | 517/720 |
| 6 | 0 through 6 | 1/5,040 | 181/252 |

The infinite sum 1/2! + 1/3! + 1/4! + … equals **e − 2**. So the fractional part of e is 0.111… in this system. [Zijian Diao](https://people.ohio.edu/diao/papers/Irrationality.pdf#page=1) discusses such mixed bases and why repeating digits can represent irrational numbers.

Turn by the five-place prefix at each step and you return exactly after 720 steps. The true e − 2 rotation misses that return by 58.65°. Keeping a sixth digit improves the approximation yet **shortens** its period to 252 because the fraction reduces. A longer label need not mean a longer cycle.

For any integer bases b₁,…,bₙ, let N be their product. The finite labels give exactly 0, 1/N, …, (N−1)/N. Each new digit divides each existing interval into bⱼ equal parts. This is a way to rename a uniform grid. The rule can change which patterns are easy to describe even when it leaves the entire set of choices unchanged.

## A finite label with no period

For a different experiment, keep the base **fixed** at φ = (1 + √5)/2 and allow zeros and ones with no adjacent ones. The place values are φ⁻¹, φ⁻² and so on. Since φ² = φ + 1, adjacent ones could be exchanged for one in the previous place. The restriction avoids this duplicate description.

The golden angle in turns is exactly **0.01 in base φ**. Its value φ⁻² = 2 − φ = (3 − √5)/2 is irrational. No positive integer multiple is a whole turn. By contrast [66](../66-radix/) gives 137.5° as **0.47 in base twelve**. That has period 144. After 144 steps the golden angle misses by 1.118° even with a perfect two-digit representation.

How many distinct values do n positions buy? A legal prefix starts with 0 or 10. With one empty string and two one-place strings, the count follows the Fibonacci recurrence and equals Fₙ₊₂. To see that the finite values really differ, compare at the first differing digit. Even an infinite alternating tail starting one place later would only tie that digit. Every finite tail is strictly smaller.

Including the gap back to zero, the circle has Fₙ₊₁ gaps of size φ⁻ⁿ and Fₙ gaps of size φ⁻⁽ⁿ⁺¹⁾. At one place these lengths are φ⁻¹ and φ⁻². Extending a word ending in zero splits its long gap into a new long and short gap, since the new digit may be one. A word ending in one can only append zero, so its old short gap becomes a new long gap.

## Fair comparison on a circle

We matched the number of available values. Label lengths and digit alphabets differ. For example, ten binary places with no adjacent ones give 144 choices. The mixed bases 2, 3, 4, 6 also give 144. For a uniform target inside a circular gap of width g, either endpoint can be nearest. Integrating squared distance over the two halves gives g³/12. The total mean squared error is the sum over all gaps. Since the cube is strictly convex on positive inputs, equal gaps minimize that sum for a fixed number of values.

| Choices | Mixed bases | φ places | Uniform grid RMS | φ grid RMS | Cloud wins for φ | Noiseless wins for φ |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 21 | 3, 7 | 6 | 4.949° | 5.275° | 6/10 | 5/10 |
| 144 | 2, 3, 4, 6 | 10 | 0.722° | 0.769° | 3/10 | 5/10 |
| 987 | 3, 7, 47 | 14 | 0.105° | 0.112° | 4/10 | 4/10 |

The RMS columns measure **one-step rounding** of a uniformly chosen angle. The wins compare **144 predicted directions** per record. We revisited the ten trajectories of [61](../61-golden/) after seeing the earlier results. We estimated a constant step from the two endpoints of 36 earlier breathing intervals. Each rule chose its closest available step. Only then did we score every later direction from the shared anchor. The noiseless comparison replaces the later cloud directions with a steady rotation at the training step.

The [planned test](PLAN.md) required eight wins at 144 choices, including both grids for w = 0.983 and 0.985. The only wins were at 0.982 on the main grid and 0.984 on both grids. Even the better rounding can lose on the wave. At 0.985 on the main grid, φ fit the earlier step to 0.806°, against 0.860° for the uniform grid. The later direction errors were 10.99° and 7.47°, respectively. The independent frequency prediction gave 7.39°. The cloud's later mean changed.

These records repeat five profiles on two grids. They provide little support for selecting φ as a common physical rule. The exact two-digit identity is still useful whenever the desired angle is already known.

Run `python run.py 75` to regenerate the [angle sets and errors](codebooks.csv), [constant examples](examples.csv) and [cloud forecasts](predictions.csv). The [driver](places.py) also records ordinary binary grids of 128 and 1,024 values as unmatched comparisons. Mixed-base digits are space-separated. Steps are in turns, angular errors in degrees. The [checker](check.py) evaluates the golden-base labels by integer arithmetic in the basis 1, φ and rebuilds the forecasts from the saved measurements. Run `python verify.py` at the root.
