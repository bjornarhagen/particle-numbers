# 257 · The cubic predicts three crossings where the wave has one

**The discrepancy occurs arbitrarily close to the transition.** Let
the second sine amplitude exceed its critical value by μ>0. Measure
the cosine amplitude relative to the leading prediction for where
two crossings merge. For every sufficiently small μ, there is a
whole interval just below that prediction where only one crossing
occurs anywhere on the ring, for all time.

Use x modulo 8π, θ=x/4 and the continuous wave

    u_tt+u_t/2=u_xx+(1−|u|²)u,
    u(0,x)=1,    u_t(0,x)=i[2 sin θ+b sin(2θ)+c cos θ].

The [critical launch](../246-critical/) has c=0 and
1.17229920116<b★<1.17229920118. Write μ=b−b★ and ρ=c/(C μ³ᐟ²).
The coefficient C is the exact scale of the cubic in 246. The
[bounds](bounds.csv) give

    24.0721635 < C < 24.0721637,
    |ρ| at the merger = 1+κ μ+O(μ²),
    −28.834340 < κ < −28.834327.

| Cosine magnitude relative to C μ³ᐟ² | Cubic count | Continuous wave | Winding of the wave |
|---|---:|---:|---|
| 1−30μ | 3 | 3 | 0 → −1 → −2 → −1 |
| From 1−28μ up to but excluding 1 | 3 | 1 | 0 → −1 |

The strict bounds put the merger, called the fold, between 1−30μ
and 1−28μ for sufficiently small positive μ. The [all-time result
in 248](../248-global/) ensures that no other events intervene.
The scale in this table must be the true C. A fixed rounding error
in C can exceed the correction as μ shrinks.

## Why the merger happens sooner

At each nearby position, follow the wave to the time when its real
part vanishes. Record its imaginary part at that time. A fold is a
double zero of this height as a function of position. At a double
zero the height is stationary, so the first correction to the
position of the extremum contributes nothing to the first correction
to its height. This gives the [five contributions](PLAN.md#predictions)
to κ. Values below are rounded to the nearest .001.

| Change in the height formula | Contribution |
|---|---:|
| Second derivative of the central slope in b | −1.787 |
| Variation of the cubic coefficient in b | −13.607 |
| Fifth power of position | −18.216 |
| Variation of the cosine response in b | −7.461 |
| Position squared times the cosine amplitude | +12.237 |

Omitting the fifth power gives about −10.62. Omitting only the mixed
position and cosine term gives about −41.07. The two effects partly
cancel. These bounds confirm the sign and size estimated numerically
in [244](../244-cusp/).

## Why the leading time gap misses

At c=0 the two outer events occur together before the central one.
The positive position and the time gap satisfy

    position = X√μ (1+η μ+O(μ²)),
    time gap = G μ (1+γ μ+O(μ²)),

with 6.0580029<X<6.0580030 and 22.4263555<G<22.4263558. The
correction coefficients are

    −68.851242 < η < −68.851238,
    −146.558381 < γ < −146.558374.

Both leading predictions are too large for all sufficiently small
positive μ. The leading time change is quadratic in position.
Inserting the position correction there contributes 2η to γ.
The ratio 2η/γ is between .9395742 and .9395744. About **94% of
the first correction** to the gap comes from the shift in position.

The other three [misses in 241](../241-branch/README.md#four-forecasts-missed)
occurred at |ρ|=5/4. For ρ=5/4 the first changes from the cubic
in the [scaled variables](PLAN.md#calculate-on-the-moving-curve) are
the following coefficients times μ, with remainders of order μ².

| Quantity | Coefficient |
|---|---:|
| Position | (−100.739,−100.738) |
| Time before the central event of the c=0 launch | (−239.252,−239.251) |
| Signed determinant in units of v A μ | (510.499,510.500) |

Reflection reverses the position correction for negative ρ. These
asymptotic coefficients explain the directions and relative sizes
of the discrepancies. The proof supplies no explicit bound on μ
or the remainders. It leaves open the finite accuracy tests in 241
and the finite launches beside the fold in 244.

## How the derivatives were bounded

Use five polynomial fields for the wave, its first responses to b
and c, half its second b derivative and its mixed b,c derivative.
The narrow critical enclosure in 246 lets us center these fields
close to b★. To cover the remaining uncertainty, shift the whole
polynomial in b and bound the full equation error after the shift.
This includes the higher parameter powers created by the cubic.
The [error estimates](PLAN.md#control-errors-by-increasing-derivative-order)
then cover up to five spatial derivatives of the continuous wave.
The time of the event moves with b in every derivative of the
height formula.

The forecast intervals used the previous 244 numerical coefficients.
There was no new pilot wave. Every interval and control passed.
Run `python run.py 257` to regenerate. The result requires full checks
of 246 and 248 and
`python -B experiments/257-correction/check.py --replay --details`.
Without `--replay` the check accepts the stored polynomial and axis
summaries.

In [steps](steps.csv) divide upper and lower by 2¹⁶⁰, each of the
five I columns by 256·2²⁴⁰·lcm(1,…,49), and the columns ending
in _128 by 2¹²⁸. Other derivative bounds are exact fractions.
In [bounds](bounds.csv) divide the integer endpoints by 2⁸⁰.
A blank pass flag denotes an intermediate value.
