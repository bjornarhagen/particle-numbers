# Four labelled lines survive a change of calibration

Experimental · [Ideal ratios](OPTICAL_RATIOS.md) · [Verifier](optical_calibration.py) · [Control](optical_calibration_check.py)

A common scale cancels in a ratio. Adding an unknown zero point breaks that test. What if a detector could report either frequency or wavelength, with an unknown offset and gain? **Four correctly labelled lines still fix the positive exponent in the ideal power family**, even under an arbitrary invertible fractional-linear change of units. Three do not.

Suppose the four labels a < b < c < d are known. The ideal energy varies as n^(−p), with p > 0. For this argument treat each reading as

    xₙ = (A n^(−p) + B)/(C n^(−p) + D)

with AD−BC nonzero and finite values at the chosen labels. This includes an unknown lower transition level, a common shift or scale, taking a reciprocal, and compositions of those operations. It is a mathematical calibration model.

## Remove the calibration

Use one convention for the cross ratio.

    R = (x_c−x_a)(x_d−x_b) / ((x_b−x_a)(x_d−x_c)).

Substitute the formula. In every difference the numerator gains a common determinant and the denominator gains one factor from each point. Those factors cancel. This is standard [fractional-linear geometry](https://www.math.toronto.edu/campesat/ens/20F/16.pdf). With a,b,c,d = 3,4,5,6 and p = 2 the answer is **320/77**, for wavelengths as well as frequencies.

## Why the exponent is unique

Set uᵢ = log i. Writing the differences of exponentials using hyperbolic sines gives

    R(p) = sinh(p(u_c−u_a)/2) sinh(p(u_d−u_b)/2)
           / [sinh(p(u_b−u_a)/2) sinh(p(u_d−u_c)/2)].

Each numerator interval is longer than its corresponding denominator interval. The log derivative of sinh(pt) is t coth(pt), strictly increasing in positive t because sinh(2pt) > 2pt. Both ratios increase strictly with p. Thus if the observations belong to this family they identify a unique positive p. Even exact data may fall outside the family. Without the sign restriction, p and −p differ by a reciprocal and remain indistinguishable.

## Controls

Fit a p = 3 law through the first three p = 2 frequencies by changing calibration. The fit is exact. It misses the fourth by 23/20772 in the chosen dimensionless frequency units. Allow an arbitrary cubic polynomial calibration and all four can match by interpolation. Squaring an already shifted reading can also spoil the cross ratio.

The independent check constructs both fits. The verifier tests 60 ideal cases and reports no estimate outside its search range. This result removes a calibration assumption at the cost of sensitivity to small gaps between measured lines. It does not supply the labels, fix their overall integer scale or guarantee good estimates from sampled spectra.
