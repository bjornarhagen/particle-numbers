# Six samples can beat twelve for a fixed interpolation rule

Experimental · [Power series](VIEW_RATE.md) · [Calibration](view_samples.py) · [Worst signs](view_noise.py)

**With six samples the exponential reading at c=0.1 can be recovered within 0.00000031. With twelve, the same approach can report more than 400000 on silence.** Both statements use error at most 10⁻¹⁵ per normalized sample. The second is a constructed worst case. A reader free to choose where and how to sample could always keep the original six measurements.

Use ε=3/4 and the same [central level interval](CARRIER_ERROR.md). The target is the integral of exp(c(d−2)) over the signed separation distribution of two pulses, each of integral absolute value at most one. All measurements refer to the part linear in each input amplitude divided by λ. No finite-amplitude extraction, misalignment or rounding of weights is included.

## How to choose a finite calibration

For each odd m from 3 through 21 take m+1 equally spaced samples across the central fifth. Apply the [translated Taylor formula](VIEW_RATE.md) to their interpolating polynomial. The exact row is computed using rational arithmetic. Two errors compete. The higher terms of the field and of the target function cause bias. Independent sample errors can contribute η times the sum of absolute row entries.

The check applies the actual row to each of the next twelve moment shapes before bounding their magnitudes. It bounds all later shapes together by the geometric tail and the row norm. This is tighter than bounding the error of the entire interpolating polynomial. Select the row with the smallest certified sum at the stated noise level.

| Weight c | Samples selected at η=10⁻¹⁵ | Upper bound on absolute error |
|---:|---:|---:|
| 0 | 1 at the center | 10⁻¹⁵ |
| 0.01 | 6 | 2.19 × 10⁻¹⁰ |
| 0.1 | 6 | 3.08 × 10⁻⁷ |
| 1 | 6 | 0.0103 |

The first row uses the exact ordinary observation. Selection for other rows is only among the ten tested interpolations. At c=0.1 with η=10⁻²⁵ the selection moves to eight samples.

## A counterexample to increasing degree by default

At c=0.1 the twelve-sample row has absolute sum greater than 4.24 × 10²⁰. Set the true signal to zero. Give each sample an error of magnitude 10⁻¹⁵ with the same sign as its weight. This makes the reading exceed 424000. The test never needs to simulate a small signal in floating point. Direct signed sums give the false result exactly. The same construction at six points contributes less than 2.02 × 10⁻⁷.

Thus knowing more coefficients of the formal series does not by itself justify a higher degree at a fixed precision. The finite rule and its worst-case errors must be compared together.
