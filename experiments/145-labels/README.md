# 145 · A memory that loses the entire histogram

**Changing the power cannot fix [140's blind spot](../140-blind/).**
At the exceptional retention, both rings give exactly the same list of
register values at each width, counting repeats and discarding locations.
Even a complete sequence of such histograms loses the distinction.
Keeping two readings from the **same site** can recover it.

## Example with fifteen slots

Put marks at the positions below and set every other bit to zero. At each
site read the current bit plus β times the preceding bit, then β² times
the bit before that, continuing for a total of t bits. Call the result h(t).
Take the exact root of β²+β³=1 in (0,1), approximately .754878.

| Ring | Marked sites |
|---|---|
| X | 0, 3, 4, 8, 9, 11 |
| Y | 0, 1, 5, 8, 9, 11 |

At widths through six, even the lists of binary words agree up to order.
At seven the binary words differ. One extra word on X has marks at delays
0,1,5,6 and one extra word on Y at 0,2,3,6. Their interior sums agree
because β+β⁵=β²+β³. The same cancellation holds for each possible
assignment of the two end bits.

Try an earlier reading at width two. It sees the bit at delay one.
Keep that reading alongside the width-seven reading at the same site.
Square the latter, multiply by the former and sum over sites. X exceeds
Y by **2β⁷**. Pairing the sites at random instead gives equal sums in
expectation. The separate lists do not tell us which readings went together.

## Why this happens for the whole family

Let a<b<c be positive integers. Put m=b+c and d=m−a. Use these cyclic gaps
on 3m slots.

    X   c a d a b d
    Y   a d c a b d

Each triple has a [unique blind retention](../140-blind/PLAN.md#predictions-about-the-roots)
β in (0,1), determined by 1−β^(b−a)−β^b+β^d=0. Consider the infinite
register vᵢ=xᵢ+βvᵢ₋₁ where xᵢ is the bit at site i. At a mark it takes
only two values.

| Gap just crossed | Value after the mark |
|---|---|
| c or d | A = 1/(1−β^c) |
| a or b | B = 1/(1−β^b) = A β^(a−b) |

The equation for β makes these assignments consistent on both rings.
Between marks the register simply decays by a factor of β at each step.
Every site therefore carries an integer exponent j with vᵢ=Aβ^j.

For any lag and any ordered pair of mark types, the numbers of occurrences
agree on the two rings. Each exponent count can be obtained by adding and
subtracting shifted mark indicators. The [derivation](PLAN.md#prediction-1--every-single-time-histogram-agrees)
then gives equal counts of **ordered pairs of exponents** at every lag.
This explains all finite widths in one step. A register of width t is

    hᵢ(t) = vᵢ − β^t vᵢ₋ₜ.

Its histogram depends only on that pair of exponents. This holds over
arbitrarily many laps. The joint histogram of hᵢ(t) and hᵢ(s) can use
three exponents instead.

## Which earlier reading works?

Set s=a+m+1. This is the first width at which any binary word counts
differ. For 1≤t<s subtract Y's sum of hᵢ(s)² hᵢ(t) from X's.

| Earlier width t | Difference divided by 2β^(s−1) | Joint histogram |
|---|---:|---|
| 1 through a | 0 | Same |
| a+1 through b | β^a | Different |
| b+1 through a+b | β^a−β^b | Different |
| a+b+1 through m | −β^m | Different |
| m+1 through s−1 | 0 | Same |

The two changed interiors put marks at delays a,m and b,a+b. Stopping
before all four delays have passed can expose the imbalance. Summing over
the four assignments of the two end bits supplies the factor 2β^(s−1).
The [word calculation](PLAN.md#prediction-2--a-mixed-cubic-sees-the-difference-at-the-first-opportunity)
also proves equality of the complete joint histograms in the two zero
ranges. This classification fixes the later width at s and assumes a
common endpoint. It gives no lower bound on what a noisy detector can see.

## Checks

All 22 tested triples followed the formulas. They include a doubled
example and a 171-slot pair near the limiting retention. The
[1,492 one-time comparisons](histories.csv) agreed. In that table
`pairs` and `largest` count the distinct ordered exponent pairs
and their largest multiplicity. Different pairs could produce the
same register value. Of the [282 paired comparisons](delays.csv),
70 differences were positive, 138 negative and 74 zero. The `raw`
column gives the integer coefficient at each listed power of r before
using the root equation.

At retention 1/2, all 22 examples separated at width s even by the
ordinary sum of cubes. Two [controls](controls.csv) with equal counts
of every triple defeated **all** mixed cubics. At 1/2 their full
histograms differed at widths five and nine. A zero in
`first_cube_half` means no separation. See [134](../134-six/) for
the reason these cases behave differently.

Run `python run.py 145` to repeat the measurements. From the project
root use `python -B experiments/145-labels/check.py --details` for the
independent checks. These construct the register polynomials directly
from the bits, reduce modulo the root equation after a common scaling
and verify the mixed cubic coefficients using integer arithmetic.
Equality of remainders is sufficient for equality at the root. Strict
inequalities follow separately from the powers in the table.
