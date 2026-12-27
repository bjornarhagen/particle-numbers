# 284 · Did seven win by accident?

[Study 277](../277-angles/) compared the smallest squared determinant of a spin transition submatrix at different tilts. The golden ratio won against two other quadratic choices just once through m=8, at **m=7**. It even lost there to 8/5. This index was selected **after** scoring. It denotes twice the spin. We have no reason to connect it with any of the other [sevens](../../WHY_SEVEN.md).

Test whether this single win survives nearby tilts and two new degrees. Test also whether optimizing a minor size can suggest moves past a singular angle. The criterion concerns exact spin measurements, on pure states, with the same two axes for the entire state space. We do not score a reconstruction algorithm, the size of a typical candidate list or the success of winding predictions.

## What we compare

Use the orthonormal transition matrix U and the real meridian of 277, with

    m=2s,       n=m+1,       x=tan²(θ/2),       φ=(1+√5)/2.

Here θ is the physical angle. The letter φ denotes a ratio, not an azimuth. Let

    D_m(x) = minimum |det U[I,J]|²   over 1≤k=|I|=|J|≤floor(n/2).

Complementary minors have equal magnitudes by the inverse minor formula and unitarity. Also transposition and simultaneous reversal of both index sets preserve magnitudes at every angle. Indeed transposition changes t=tan(θ/2) to −t, affecting an entry ij by (−1)^{i+j}. Reversing both sets corresponds to exchanging the two spinors, again replacing t by −t, with the row and column reordering signs canceling. One may evaluate each orbit once, but report counts for **all** minors through half size.

Take m=6,7,8,9,10. Use the four old choices

    φ,   1+√2,   1/√2,   8/5

and eight new ones

    φ+r/1000,    r=−50,−20,−5,−1,1,5,20,50.

All eight have a negative real conjugate since (1−√5)/2<−.6, so [277](../277-angles/PLAN.md#nonzero-at-every-degree) guarantees finite lists at every spin. The known rational obstruction for 8/5 starts at m=13. It does not settle m=9,10.

## A check smaller than the grid

Put K=k(n−k). From the integer factorization of 277 each signed minor has the form

    C t^e P(x)/(1+x)^{K/2},

where C>0 is the square root of the product of binom(m,j) over columns divided by that over rows, e is 0 or 1 and P is an integer polynomial. The exponent e has the parity of the sum of all row and column indices. The remaining signed polynomial includes all additional zeros at x=0. At any x>0 with P(x)≠0 its squared size has logarithmic derivative

    e/x + 2 P′(x)/P(x) − K/(1+x).

Take all the active minors, meaning those attaining D_m(φ). If all derivatives are positive then D_m is strictly increasing on a neighborhood of φ. The finitely many inactive minors have a strictly positive gap and therefore stay inactive on a smaller neighborhood. The minimum of finitely many strictly increasing functions is strictly increasing. All negative works in reverse. Mixed strict signs give a strict local maximum, since at least one active size decreases on each side. Allow an unresolved verdict if any active derivative vanishes.

During inspection after 277, one active m=7 determinant on rows 1,5 and columns 1,6 gave

    e=1,    P(x)=−6+57x−147x²+147x³−57x⁴+6x⁵.

At φ this is 63φ−102 and its derivative is 330−219φ. The logarithmic derivative is positive. This suggested looking for a local increase. We did not test the other minimizers, shifted tilts or either held-out degree.

Also check the signs of **signed** determinants between φ and each proposed x. Count masks with strictly opposite signs, recording multiplicities from symmetry. A positive count certifies some tilt between them where two distributions may leave infinitely many states. An even number of crossings or a tangency can be invisible to this test. No claim of root-free intervals follows from count zero.

For comparison a small interval is guaranteed to avoid singularities by the generator bound of 277. In the physical angle θ the operator norm of the derivative of the exterior rotation of order k is K/2. This follows because the spinor generator in the half-angle variable has eigenvalues ±i and the largest absolute sum of k distinct lifted eigenvalues i(m−2j) is K. Each minor derivative is bounded by the same number. Thus the open radius

    2√D_m(φ)/floor(n²/4)

is safe in θ by integration, and each prescribed shifted tilt with nonzero sign-change count must lie outside it. Equivalently in x, on [1,2] use |dθ/dx|=1/(√x(1+x))≤1/2. For intervals contained in that range the open x radius 4√D_m(φ)/floor(n²/4) suffices.

## Forecasts and rejection

The old rankings through 8 and the displayed derivative are prior information. The following are new tests. Keep the degree-seven inspection separate from predictions on 9 and 10.

1. At m=7 predict that every active derivative at φ is positive. Separately predict that r=+1 already improves D₇, and r=−1 lowers it. Among the eight new tilts predict at least one beats even 8/5 at seven.
2. At each of 9 and 10 predict that 8/5 gives no zero minor and φ loses to at least one of the other two certified **old** choices. Also test if 8/5 beats φ at each. Among the eight new tilts predict at least one improves D_m(φ) at each held-out degree. For each of those two degrees predict at least one improving shift with a positive sign-change count.
3. If one common tilt must serve the five degrees, rank the twelve options by min_m D_m(x). As a second comparison, account for the varying exponents by ranking min_m D_m(x)^{1/floor(n²/4)} too. Compare by integer powers. Predict in both rankings that at least one of the eight shifted tilts gives a strict improvement on φ. These summaries reuse all five degrees and are not independent confirmations.
4. As controls verify the masks and exact minima for φ at 6,7,8 against the three expressions derived from 277, using the row-column pairs 034 × 136, 15 × 16, 1356 × 0456 respectively. Here each digit is one zero-based index. Also check the old ranking for each of those degrees. At every tested point require consistency with the negative-conjugate result where applicable, the edge upper bound 2^{−floor(n²/4)} on D_m and the derivative radius test for shifts above.

For m=6 and 8 the P coefficients in increasing powers for those masks, obtained after 277 by expanding those determinants alone, are

    m=6   e=1   (0,−15,120,−120,40,−5)
    m=8   e=0   (0,−32,352,−1888,5568,−7392,5152,−1792,224).

Use no staged inputs and two independent standard-library calculations. One can expand by column prefixes and the other use the exterior differential recurrence of 277. Use integer or exact quadratic arithmetic and rigorous sign comparisons. Save the minima, one pair of attaining masks and sign counts in `minima.csv`, tests and aggregate decisions in `controls.csv`. Report all misses. A wrong normalization, omitted masks, incorrect comparison or derivative argument withdraws the affected statements. This grid tests twelve choices. Claims about all nearby angles require the derivative argument, and exact list finiteness alone has no finite-shot interpretation.
