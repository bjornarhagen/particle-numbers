# 300 · What can a fixed camera see across the whole ring?

Use the pure unit wave fₙ(x)=e(nx), where e(x)=exp(2πix),
x is position in turns and n≥1 is hidden. Keep the instrument
fixed as n grows. Supply a calibrated phase origin where needed.
Give every output an arbitrary additive error of magnitude ≤ε,
with ε>0 fixed. Take finitely many real or complex outputs.
A guaranteed label must be right for every allowed report.

## What counts as a camera here?

At positions x₁,…,xₖ multiply fixed powers of the arrows and
their conjugates. Integrate against any fixed finite complex
measure on those positions. This includes weights depending on
position, reference patterns, discrete points and exact relations
between positions. Every term has the form

    ∫ e(n Σⱼ aⱼxⱼ) dλ(x) = ∫ e(nt) dμ(t) = M(n),

where aⱼ are signed integers and μ gives the resulting weights
of t=Σⱼ aⱼxⱼ modulo one. Finite sums are still of this form.
Allow continuous processing of finitely many such scalars before
the error is applied, then arbitrary decoding. This includes
brightnesses, overlapping beams and fixed gains.

The same conclusions hold under **uniform approximation in n**
by these instruments. For example a fixed continuous function of
finitely many unit arrows at each point can be approximated by
trigonometric polynomials in their angles, uniformly on the torus.
Use the product of the nonnegative convolution kernels in
[296](../296-look/PLAN.md#choosing-new-points-after-seeing-earlier-arrows)
and uniform continuity. Integrating costs at most the uniform
error times the total variation of the fixed weight.

Classify the **resulting** weights μ. A smooth spatial average
can still produce a single point weight. Indeed

    ∫ conj(fₙ(x)) fₙ(x+1/2) dx = (−1)ⁿ.

Here t=1/2 at every position. This is a guaranteed parity test
with any absolute error below one, as in [294](../294-opposite/).
If we average each complex field over the full ring first, both
means vanish. Which operation comes first matters.

## Predictions for all positive counts

1. If each μ consists of point masses and an integrable density,
   every guaranteed label repeats with a fixed period from some
   count onward. With no point masses it is eventually constant.
2. For arbitrary finite measures each guaranteed label agrees
   with some periodic label except on a set of zero natural
   density **and** zero relative density among primes. In other
   words, among 1,…,N the fraction of exceptions tends to zero.
   Restricting both numerator and denominator to primes gives
   the same limit. Thus no such fixed observer recognizes all
   primes. Sparse exceptions really are possible.

### Small contributions

Approximate the outputs within ε/4 uniformly if necessary.
All the integrated values live in fixed bounded disks.
By uniform continuity choose δ>0 so that component changes
below 6δ change each processed output by less than ε.
Split each μ into finitely many point masses, remaining points
of total absolute weight <δ, and a measure ν with no atoms
(no point masses). Call n good when every ν has |Mν(n)|<δ.

For integrable densities all sufficiently large n are good,
by approximation in integral norm with step functions and direct
integration on each interval. For any finite atomless ν,

    meanₙ |Mν(n)|² = ∫∫ meanₙ e(n(t−u)) dν(t) dconj(ν)(u).

Over 1,…,N the inner mean tends to zero off the diagonal by
geometric summation. Over the primes through N it tends to
zero for irrational t−u by [Vinogradov's theorem](https://arxiv.org/abs/1702.07365),
also [stated in section 5 here](https://doi.org/10.1017/S0004972722000880).
Rational differences form countably many shifted diagonals,
each null for the product of the atomless variation measures.
Dominated convergence therefore gives zero in both limits.
The proportion failing a single δ test is bounded by the
mean square divided by δ². Use the finite union of those failures.

### A periodic label on the good counts

Let A(n) be the vector of retained point contributions.
There are positive shifts h of positive lower density with
|A(n+h)−A(n)|<δ/2 in every component, simultaneously for all n.
Indeed, list the phases e(ht) at the finitely many point positions.
Partition the product of circles into finitely many boxes so
small that phases in the same box differ by at most a tolerance
making the weighted changes <δ/2. In each visited box keep its
first visit. Subtract that index from every later visit there.
The resulting positive differences work by multiplication of
phases. At most one index per box gives the same difference.
With no retained points every positive shift works.

For each n choose a good k=n+h using such a shift. Good counts
have density one, so this is possible. Assign n the label at k.
Two good counts with retained vectors differing by <2δ have
the same label. Indeed their inputs to processing differ by
<6δ including tails and atomless contributions. Their true
outputs are within ε+2(ε/4)<2ε, so a common midpoint report
is possible. Thus the assigned label is independent of the
choice and agrees with the original label at every good n.
It also repeats across any one fixed shift above by the triangle
inequality. In the absence of points take period one.

If the label were primality, some good prime p would exist.
For period h, the assigned label would also say prime on every
p(1+jh) for j≥1. These are composites on a positive-density
progression, contradicting agreement on good counts.

This argument extends to any fixed finite depth of deterministic
adaptive measurements with positive errors on **each** report.
At each node round outputs to a finite grid within half the
allowance. Each node has bounded range and this gives a finite
tree. Collect all its instruments in one fixed list. Given that
list with errors of at most half the smallest allowance, replay
the rounded decisions. Every report remains permitted. A
guaranteed strategy must still work. Exact intermediate decisions
with no error, unbounded resolution and changing preparations
require separate arguments.

## Can the exceptions really continue forever?

Use a classical [Riesz product](https://aif.centre-mersenne.org/articles/10.5802/aif.557/).
Form the smooth weight

    Wⱼ(x) = ∏_{r=0}^{j−1} (1 + cos(2π·3ʳ x)).

This repeats one factor at three times the previous frequency.
Expanding gives all sums of 3ʳ with digits −1,0,1. These sums
are unique by successive reduction modulo three. They fill the
integers from −D to D, D=(3ʲ−1)/2, by counting. A sum with k
nonzero digits has coefficient 2⁻ᵏ. In particular Wⱼ is nonnegative
of integral one. Every fixed coefficient stabilizes as j grows.
Hence integration against Wⱼ converges on all continuous functions
by uniform trigonometric approximation, giving a probability
measure by the representation theorem for positive functionals.

This limit has no atoms. Its sum of squared coefficients through
±D is (1+2/4)ʲ, whose mean is 2⁻ʲ. The same double integral
as above for the symmetric average has limit the mass of the
diagonal, so there are no point masses. It is singular. The
functions cos(2π·3ʳ x) have mean 1/2 under this measure and zero
under uniform length. They have pairwise zero covariance under
both laws by the expansion. Their first j terms average to their
respective means almost surely along j=k². Indeed the variance
is at most 1/j, so probabilities of missing any fixed tolerance
are summable along the squares. Use a countable sequence of
tolerances decreasing to zero. The two laws thus concentrate on
disjoint sets.

For n≥1 the coefficient is 1/2 at powers of three, including
one, and at most 1/4 otherwise. Its real part or magnitude,
with threshold 3/8, recognizes that sparse set with any error
strictly below 1/8. At equality three and four can share a
report. Arbitrarily large gaps preclude eventual periodicity.
This infinite pattern supplies the scaling rule at every size.

## Exact tests before scoring

Use the smooth averaging weight

    F_q(x) = |Σ_{r=0}^{q−1} e(rx)|²/q.

There are q−|n| ordered pairs of indices at difference n when
|n|<q and none otherwise. Averaging with this weight multiplies
frequency n by b_q(n)=max(1−|n|/q,0).

1. In `pixels.csv` take q=4,8,16,32,64 and n=1,…,2q.
   Compare opposite arrows and then average, or average the
   arrows around each of the two sites before comparing.
   With additive error up to 1/16 use the sign of the real
   comparison. Record guaranteed counts for both orders and
   the first count in the second order allowing zero. Expect
   2q guarantees in the first and 3q/4−1 in the second, since
   the second multiplies the signal by b_q(n)². At 3q/4 and
   the next count require zero consistent with both parities.
2. In `sparse.csv` take j=1,…,9, testing n=1,…,3ʲ. For Wⱼ
   record D, the sum of squares through ±D, powers detected,
   first missed power, false lights and largest nonpower
   reading. Predict j detections, first miss 3ʲ, no false
   lights, maximum 1/4 from j=2. Compare the ideal infinite
   product via Wⱼ₊₁ on the same range. Predict j+1 detections
   with no false lights. Require equal finite and infinite
   readings through D and a tie at error 1/8 for the ideal
   readings at three and four.
3. Blur the finite mask Wⱼ by F_q at q=4·3^(j−1). The last
   retained power should fall exactly to 3/8.
   Use a strict greater-than decision. Predict j−1 detections
   and no false lights. Separately shift Wⱼ by 1/(2·3^(j−1))
   turns. At the last retained power predict the real part
   changes from +1/2 to −1/2. Its magnitude should stay 1/2.
   Any fixed positive placement allowance admits this failure
   of a signed test at sufficiently large powers. Taking the
   magnitude repairs a common shift. It cannot undo this blur.

Use standard Python in `aperture.py` and an independent `check.py`.
Expand finite products by convolution and verify with signed
digits. Compare enumeration of ordered pairs with the triangular
formula above. Use exact arithmetic. Reject each contradicted
prediction separately and keep all rows. These choices follow
the algebra. No numerical pilot. Compare the preparation,
precision and decisions with repeated division by three. Compare
the fixed instrument with the growing preparations or ranges
of [292](../292-chords/) and [297](../297-square/).
