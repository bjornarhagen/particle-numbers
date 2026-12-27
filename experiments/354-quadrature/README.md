# 354 · How long a block can several clocks cover?

With **k rotating waves** and a known center X, one
brightness comparison can recognize all r-th powers on
a block of half-width proportional to **X^(1−1/(2k+2))**.
One wave gives exponent 3/4, two give 5/6, and four
give 9/10. For instance, two waves recognize squares
from **875,000 through 1,125,000** inclusive.

The [proof](PLAN.md) gives the sharp leading error for
following the root with an unwrapped phase. It allows
arbitrary signed times and radii that change with the
block. It leaves open whether some other use of wrapped
angles could classify longer blocks. The model assumes
ideal waves and exact settings.

## How to set the clocks

Let β=1/r, d=2k+2 and |n−X|≤δX. Follow the root n^β
in turns. Write y=n/X. The normalized phase is

    g(y) = C + L y − Σ U_i √(y²+a_i²).

The key is to fit the **curvature** of y^β. It is
an average of the curvatures available from individual
waves, with known moments. Matching the first 2k
moments with k nodes gives the `center` design. Its
first error term is A(y−1)^d. The `tilt` design changes
the moments slightly, spreading the error over the
block like a Chebyshev polynomial. Its maximum error
has leading term D δ^d, where D=A/2^(d−1).

To reproduce a setting, use the
[moment equations](PLAN.md#pick-k-radii-and-k-times)
for the chosen design and δ. Let t_i be the roots of
the resulting monic polynomial and w_i the weights
matching moments 0 through k−1. Let h₀,h₁ be the
prescribed constant and linear coefficients of the
normalized error at y=1. Both vanish for `center`.
For `tilt` use the constant and linear terms of
A δ^d Q((y−1)/δ) in powers of y−1. Set

    a_i = √(1/t_i−1),     U_i = β(1−β) w_i/[√t_i (1−t_i)],
    L = β+h₁+Σ U_i/√(1+a_i²),
    C = 1+h₀−L+Σ U_i √(1+a_i²).

1. Use the [353](../353-root/) branch at radii X a_i
   and times X^(β−2) U_i/(2a_i). Read the first arrow
   at L X^(β−1) laps and the others at zero.
2. Multiply the arrows together and multiply by a
   reference at X^β(C−Σ U_i a_i) turns. The product
   points at X^β g(y) turns.
3. Add a unit arrow pointing right. Accept if the
   squared length exceeds 2+2 cos(2πτ), where
   τ=β X^(β−1)/[2(1+δ+1/X)].

A nonpower has root at least 2τ from every integer.
Every window below keeps the phase error strictly
below τ for the entire real interval. This separates
the two labels at the integer counts. For large X the
tilted design works for every fixed half-width factor
λ<(β/(2D))^(1/d) multiplying X^(1−1/d).

## What the finite tests found

The [window table](windows.csv) gives 96 sufficient
windows. Here are the certified half-widths for squares.
We tested δ=1/8, 1/16, 1/32 and so on through 2⁻²⁴,
stopping at the first success.

| X | Waves | Center | Tilt |
| ---: | ---: | ---: | ---: |
| 10⁶ | 1 | 31,250 | 62,500 |
| 10⁶ | 2 | 125,000 | 125,000 |
| 10¹² | 1 | 1,953,125,000 | 1,953,125,000 |
| 10¹² | 2 | 15,625,000,000 | 31,250,000,000 |
| 10¹² | 3 | 62,500,000,000 | 62,500,000,000 |
| 10¹² | 4 | 62,500,000,000 | 62,500,000,000 |

These are lower bounds on what works. For instance,
the [one-wave identity](PLAN.md#a-square-example-before-testing)
also certifies half-width 50,000 for the first centered
case. That width lies between two menu entries.

**123 of 132 finite forecasts passed.** Every miss
was a tie at X=10²⁴ where we predicted a strict gain
from tilting. This happened for one wave at r=2 and
for three and four waves at all four exponents.
The leading improvement in half-width is a factor
2^(1−1/d), smaller than the factor of two between
successive menu entries. For example, the one-wave
square test at X=10²⁴ used about 83% of the error
budget at δ=2⁻¹⁹ for `center` and 10.34% for `tilt`.
Both failed to certify twice that width. Doubling
the width multiplies the leading fourth-order term
by 16. The finite bounds also include higher terms.

| Forecast | Passed |
| --- | ---: |
| Large signed weight on the near-zero cluster | 12/12 |
| Both error bounds within 1% of the leading term at δ=2⁻²⁴ | 32/32 |
| Tilt at least as wide as center | 48/48 |
| Tilt strictly wider at X=10²⁴ | 7/16 |
| Two waves strictly wider than one | 24/24 |

## How to check the numbers

Run from the project root. The first command
rebuilds the tables separately. The second
checks the saved originals.

```sh
python run.py 354
python -B experiments/354-quadrature/check.py --details
```

The driver writes both tables. The checker can also
run alone on the saved rows. It uses determinants,
polynomial division and a separate expansion of the
integrated curvature. All comparisons use exact
fractions, including a bound for the omitted series.

In [constants.csv](constants.csv), `monic` lists the
lower coefficients of the centered node polynomial
in increasing order. The peak weight on the first
list and the minimum moment discrepancy over all
three [cluster tests](PLAN.md#constants-and-attempts-at-cancellation)
show why large opposite weights merit care. Even when
they grow without bound, the [interpolation argument](PLAN.md#could-huge-signed-weights-evade-this-limit)
prevents them from beating the leading error. The
last four columns enclose the maximum error divided
by its leading term in millionths.

In `windows.csv`, j sets δ=2^(−j). The `previous`
column is `cap` when the largest trial passed, and
`error` when the preceding bound failed the strict
error test. The last two columns enclose the maximum
phase error divided by τ in billionths. Both tables
round lower bounds down and upper bounds up.
