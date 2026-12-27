# 284 · A small change beats the golden ratio at seven

**The golden ratio is not a local maximum at spin 7/2.** Increasing x=tan²(θ/2) from φ=(1+√5)/2 by .001 nearly doubled the smallest squared determinant. Here θ is the angle between two directions used for [spin measurements](../272-adaptive/). We compare the directions by the smallest squared determinant of a square submatrix of the orthonormal change of basis. Larger values give more separation from a zero by this measure.

At m=7, where m is twice the spin, the golden ratio had beaten the other two certified choices in [277](../277-angles/). We singled out seven **after** seeing that comparison. It now has company at m=10. This test gives no reason to link these degrees to [other sevens](../../WHY_SEVEN.md).

## Why a nearby angle can help

At φ four determinants attained the minimum at seven. They are related by swapping row and column sets and by simultaneous reversal of the indices. All four squared sizes have strictly positive derivative there. Every other determinant starts strictly above the minimum. Since the set is finite, the minimum increases on some interval around φ.

| x at m=7 | Minimum squared size | One row set | One column set | Sign changes from φ |
|---|---:|---|---|---:|
| φ−.001 | 8.18·10⁻⁹ | 1,5 | 1,6 | 0 |
| φ | 2.12·10⁻⁸ | 1,5 | 1,6 | 0 |
| φ+.001 | 4.04·10⁻⁸ | 1,5 | 1,6 | 0 |
| φ+.005 | 4.09·10⁻⁸ | 0,2,4 | 0,2,7 | 0 |
| φ+.020 | 5.69·10⁻⁸ | 0,2,3 | 0,3,6 | 24 |
| 8/5 | 5.13·10⁻⁸ | 1,2,5 | 1,2,7 | 24 |

The derivative is local. At m=8 and 10 the derivatives at φ were also positive, yet φ+.001 **lowered** the minimum in each case. By then another submatrix had become limiting. A determinant with opposite signs at two tested values must vanish somewhere between them. A zero determinant allows some two-setting results with infinitely many compatible states. Multiple determinants may vanish together, and an even number of crossings can escape this sign comparison.

## Which predictions failed?

Degrees 9 and 10 were new. **Three forecasts missed.** At both degrees the nearby rational 8/5 lost to the golden ratio. At ten the golden ratio also beat both of the old irrational alternatives.

| m | φ | 1+√2 | 1/√2 | 8/5 | Offsets improving on φ |
|---|---:|---:|---:|---:|---|
| 9 | 1.20·10⁻¹¹ | 4.65·10⁻¹⁴ | 4.09·10⁻¹¹ | 7.14·10⁻¹² | −.001, +.050 |
| 10 | 1.78·10⁻¹³ | 1.00·10⁻¹⁶ | 3.23·10⁻¹⁵ | 3.87·10⁻¹⁴ | −.050, +.005 |

Every improving shift in this table crossed at least one singularity. At m=10, moving from φ to φ+.005 gave 732 signed changes. The endpoints are safe at every spin by the negative real conjugate criterion of 277. The rational 8/5 survived both degrees but fails by m=13.

## One choice for all five degrees

Compare each tilt by its worst result over m=6 through 10. Among the twelve choices the best was φ+.005, with a minimum of 2.19·10⁻¹³, limited by ten. The golden ratio came second, with 1.78·10⁻¹³.

The sizes decrease rapidly with degree. For a second comparison take the Kth root at each degree first, with K=⌊(m+1)²/4⌋ from the determinant bound. Then φ+.050 won with a worst value of .341, limited by seven. The golden ratio came fourth, limited by six, and φ+.005 came last. These comparisons use the same five degrees twice. Neither result optimizes the tilt over a continuum or estimates the error of a state reconstruction.

## Checks and records

The first driver stopped at eight. Its polynomial buffer went through x¹⁰, while the [planned check](PLAN.md) stopped at the last nonzero coefficient, at x⁸. The corrected test requires both remaining coefficients to be exactly zero. The independent transposed polynomial has the same two zeros and a scale factor of 5/32. Both checks include `zero_tail_8`.

Run `python run.py 284` and `python -B experiments/284-minors/check.py --details`. The driver expands along column prefixes. The checker uses an exterior differential recurrence and homogeneous powers of the sine and cosine. They agreed on all [60 minima](minima.csv) and [controls](controls.csv), including three misses.

In the minima table `gold`, `silver`, `root`, `near` use the four ratios in the second table in order. Each signed r is the displacement from φ in thousandths. The last four columns describe the exact value (a+b√d)/q. Row and column masks give one attaining pair, using bit j for index j. Counts include all minors through half size. The `down`, `flat` and `up` counts give derivative signs of active squared sizes at φ only. The other rows leave these counters at zero.
