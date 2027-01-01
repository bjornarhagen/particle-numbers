# Why does the golden ratio appear?

Experimental · [Position ratios](RATIO.md) · [Optimal rotation](shear.py) · [Rational bounds](gram.py) · [Changing units](UNITS.md)

**With equally scaled axes, adding 1 in a single norm-preserving linear step can retain at most 1/φ of the reference amplitude.** Here φ=(1+√5)/2. This number comes from the maximum stretching of a shear. The constant changes when the units change.

## The assumptions

Read x/d from two real coordinates, d nonzero. The operation is orthogonal on the full vector. The next active pair depends linearly on the old pair alone. Extra directions start at zero or are isolated from the active pair. Require x/d to become x/d+b for every allowed input ratio, here all real numbers.

Write the two outputs as Ax+Bd and Cx+Dd. Cross-multiplication for every x/d requires C=0, A=D and B=bD. Thus up to a nonzero factor k the active operation is

    (x,d) ↦ k(x+bd,d).

No coordinate projection of an orthogonal transformation can increase Euclidean length. The largest singular value of the shear is (√(4+b²)+|b|)/2. This follows by solving for the larger eigenvalue of its transpose times itself, with trace 2+b² and determinant one. Hence

    |k| ≤ 2/(√(4+b²)+|b|).

The appearance of the golden ratio for b=1 is standard linear algebra. See the [University of Michigan notes on singular values](https://socr.umich.edu/DSPA3/DSPA3_notes/DSPA3_03_LinearAlgebra_MatrixComputing_Regression.html).

## Attainment and limits

Take the largest positive k. When b≠0, set t=√(1−k²). Use as the first two columns of a rotation

    (k, 0, t),     (kb, k, −b k²/t).

Their dot product is zero and both lengths are one because 1−k²=|b|k. Their cross product completes a proper rotation. One extra direction suffices and is necessary at this gain because the two-dimensional operation alone is not orthogonal. For b=0 use the identity.

A rational check for b=1 brackets the optimum between 0.618033 and 0.618034. Angles, precision, and no later return from the discarded direction are assumptions. Different metrics, reuse of earlier state, a restricted set of input ratios or a different coding scheme change the question. In particular [rescaling the numerator](UNITS.md) changes this limit while leaving the arithmetic operation unchanged.
