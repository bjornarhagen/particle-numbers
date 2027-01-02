# Why 1,000 is optional and eight is a different question

Experimental certificate · [Eight-name construction](RING_POSITIVE_EIGHT.md) · [Verifier](ring_positive_range.py) · [Control](ring_positive_range_check.py)

The construction uses N = 1000 for convenience. **Every integer N ≥ 492 works**, including a range of changes to the hidden probability. At 491 a required probability becomes negative. This cutoff concerns the formulas for this family only. The [lower bound on the number of names](RING_POSITIVE_SEVEN.md) comes from a separate argument about all admissible tables.

Keep the conversion and products in the linked construction and let 0 ≤ w ≤ 1/N. For real N > 3 in the domain of the formulas, strict positivity holds exactly above the unique root greater than 3 of

    N³ − 491N² − 30N + 10 = 0.

This root lies between 491.06 and 491.07. At the threshold X₁² and X₂² no longer produce Z. In both products the Z probability is

    1/2 − 491/(2N) − 15/N² + 5/N³.

It is increasing for N > 3 and does not depend on w. This gives the obstruction. Above the cutoff the hidden shift between the endpoints on X₁ for Y₅Y₆ is 1/(2N). Its size can be arbitrarily small.

## Why finitely many calculations suffice

Here are details of the rational certificate. Put K = 30N³−98N²−280N+300 and M = 16NK. K is positive and increasing for N ≥ 491. The function named in the verifier gives the named inputs explicitly. Each coordinate has denominator dividing M with numerator of degree at most four after clearing M. Applying the linear conversion recovers the named basis. For example, on Y and Z we prescribe p = ±1/(2N), e = x = c = 0, m = 1. The rational functions for l,q,u solve those equations.

For w = 0 and 1/N the product coordinates have common denominator M²N²(N−3) and numerator degree at most eleven. Decoding adds a common factor N²(N−1) to the denominator and at most one extra degree of growth at infinity. Thus every named product probability multiplied by

    D = M²N⁴(N−3)(N−1)

is a polynomial of degree at most fifteen. The same bound covers the input conversion identities after clearing denominators. At sixteen points N = 491,…,506 the verifier checks the named basis and equal X donor rows and columns. Therefore these identities hold throughout the range. Equality between the two endpoints' individual donors also follows directly since only X weights of Y pairs change.

For each of 28 unordered nonunit pairs with repetition, eight outputs and two endpoints, reconstruct the polynomial from its sixteen values by Newton interpolation. The verifier converts each to ordinary powers of N−491 over exact fractions. **All 448 have nonnegative coefficients of positive degree.** Exactly four constant terms fail strict positivity. These are the two listed squares at each endpoint and their polynomials coincide with D times the displayed formula. This proves strict positivity above the root. Intermediate w follow by linear interpolation.

The control evaluates every polynomial at five unused points, including a half-integer. Agreement there checks the implementation. The degree bound, sign certificate and basis identities carry the proof. Nothing here singles out 492 or 1000 as a constant of nature.
