# 612 · Can the launch record use fewer sites?

Follow [607](../607-pattern/). Keep
its length 96 ring, analytic complex
carrier v,p of bandwidth B, and
real receiver at rest with
S=G². Observe ordinary time
derivatives of U=C² through order
seven in a single launch. Try to
remove the need for isolated
sidebands, using

    M = I_xxt+4(D_t−f I_t)−8J_x.

## Predictions

* Use K=B+1 in the original
  G=3+zᴷ+z⁻ᴷ, where z=exp(2πix/96).
  Predict 8B+5 sites suffice, down
  from 20B+5. Recover X from R and
  J from corrected L by descending
  convolution from the top Fourier
  coefficient. Negative indices can
  use the opposite end.
* With S=3+zᴴ+z⁻ᴴ, H=2B+1, predict
  8B+3 sites. Only the compact
  observables need interpolation.
  Intermediate derivatives may be
  rational in z.
* Challenge noise sensitivity of the
  recurrence. Predict exponential
  amplification is possible even
  with bounded v and noise only on
  U₇. Try v=zᴮ+z⁻ᴮ, p=0 and
  ΔU₇=−S sin(4B·2πx/96)/5 in the
  second design. Test the algebraic
  gain for B=1,…,10.
* At H=2B choose v=zᴮ−z⁻ᴮ/8,
  p=±iv, so f at launch is constant.
  Predict genuine ambiguity through
  order eight even on the full ring
  and first distinction at order nine.
  With the original G and K=B the
  same carrier cancels the top f
  coefficient but leaves a lower
  harmonic. Predict separation by
  order seven even though the
  proposed leading division fails.
  Keep failed predictions and avoid
  claims about general optimality.

## Verification

Use standard Python and the
Laurent primitives of 607. Work
with exact Laurent fractions for
the full receiver and the compact
recovery. In the inversion expose
only cyclic Fourier sums equivalent
to samples. Evaluate formal
λ=1,…,8 in place of 2πi/96, using
the same carrier inputs and
conjugates as 607. Compare every
recovered coefficient with direct
products. Use an independent checker
for exact target products, overlap
controls and the gain recurrence.

In tests.csv record 192 rows in
the order

    B c lambda design sites X Y J2 extra

where B=1,2,3 and c=0,…,3, λ=1,…,8
then design 0 (original G) or 1
(cosine S). The last four columns
are 607's checksums of squared
Laurent coefficients.

In controls.csv record 60 rows
ordered by B=1,2,3, then λ=1,…,10
and design 0,1 at the challenged
frequencies K=B or H=2B.

    B lambda design first mode num den

Use the special v above. Take
formal p=±v with opposite multiplier
on the conjugate. This substitutes
1 for the factor i in the velocities
only. Derive the physical result
separately. Report the first differing
order up to nine, the highest
Laurent index of S times the difference
at that order and its coefficient as
a reduced fraction (positive launch
minus negative). An unresolved or
non-Laurent case gets zero mode and
coefficient, with explanation.
