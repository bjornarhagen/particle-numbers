# 292 · Could one photograph show a prime?

**Prediction.** In a prepared interference pattern, one overbright spot in a prescribed set means composite. A single unmodified winding gives identical brightness for every integer. A correctly timed movie of the wave equation of [27](../27-revivals/) should agree with the photograph. The camera needs increasingly accurate placement or timing. We have done the algebra below and no numerical pilot.

## Two experiments with the same trace

Supply an integer n ≥ 2. Write e(x) = exp(2πix). Take the n integers k in [−n/2,n/2). Prepare a static ring with complex amplitude

    S(x) = (1/√n) Σₖ e(−k²x),     0 ≤ x < 1.

The construction uses consecutive labels and squares. Equal frequencies add coherently. Keep this gain. Block x = 0, where the brightness is n. Expose n−1 sensors centered at x = a/n for a = 1,…,n−1. Latch one light if **any** exposure of |S|² exceeds 3/2. A reading exactly at threshold stays off. This last operation is a logical OR.

Alternatively use the free quadratic evolution of 27, with a different initial pulse,

    ψ(y,t) = (1/√n) Σₖ e(ky − k²t).

Here the spatial mean of |ψ|² is one. At launch the n sites y = j/n show just one bright spot. The origin trace ψ(0,t) equals S(t). One sensor can supply the same decision in n−1 exposures over almost a cycle. A single image of that evolving ring at time 1/n would miss the later exposures.

## Exact response

At x = a/n let Gᵣ = Σₖ e((rk−ak²)/n)/√n. These are classical quadratic Gauss sums. See [de la Hoz and Vega, Appendix A](https://arxiv.org/pdf/1304.5521#page=28) for the reduced sums and [27](../27-revivals/) for the revival. Here is the short argument we need.

Group pairs in |Gᵣ|² by their difference d modulo n. Summing over the second index gives zero unless 2ad = 0 modulo n. Thus

    |Gᵣ|² = Σ_{d mod n, n divides 2ad} e((rd−ad²)/n).

Write D for the number of surviving differences. This bounds every |Gᵣ| by √D. When n is odd, n divides ad for every survivor, so |G₀|² = D. At an odd prime only d = 0 survives at every tick. At an odd composite, write n = bc with b,c > 1. The tick a = b admits 0,c,2c and hence gives at least 3. At multiples of four, tick one has d = 0,n/2 with positive signs. At even n > 2 twice an odd number, tick two gives the same two positive terms. At two the only tick has opposite signs and gives zero. Thus every composite has a spot with |G₀|² = D ≥ 2. The 3/2 threshold includes two without special processing.

## How small must the aperture be?

Let x = a/n + u/n². On [−1/2,1/2] extend z² periodically. Its Fourier coefficients are 1/12 at zero and (−1)ʳ/(2π²r²) elsewhere by integration by parts. They are absolutely summable. Evaluating the series at 1/2 gives a sum of absolute values 1/6 off the mean. Drop the common phase e(−u/12). The remaining multiplier at z = k/n is

    e(−u(z²−1/12)) = 1 + H(z).

The Fourier coefficients of H have absolute sum at most E = exp(π|u|/3)−1. Expand the exponential in powers and bound each convolution by the product of the absolute sums. Each Fourier term multiplies a Gᵣ in the field. The amplitude change after removing the common phase is therefore at most E√D.

For |u| ≤ 1/12 we have E < .092. Every odd prime has brightness ≤ (1+E)² < 1.20 and two has brightness ≤ 2E². Every composite retains a spot ≥ 2(1−E)² > 1.64. Thus the decision survives **any normalized nonnegative average of intensities** inside each such window and an additional absolute error of 1/8 on each average. The shutter can differ from tick to tick. Keep preparation and the gain fixed.

## A displacement that should fool the camera

At every odd prime choose a = 1 if n ≡ 3 modulo 4 and a = n−1 otherwise. Completing the square gives Gᵣ/G₀ = e(br²/n) where b = (n+1)/4 or (n−1)/4 respectively, since 4ab ≡ 1 modulo n. Write cᵣ for the Fourier coefficients of F(z) = e(−uz²) on the same interval. Then

    S(a/n + u/n²)/G₀ = Σᵣ cᵣ e(br²/n).

As n grows along the primes the multiplier tends to 1 at even r and i at odd r. Absolute summability justifies the limit. Summing the even and odd terms using F(0) and F(1/2) gives

    [1 + e(−u/4)]/2 + i [1 − e(−u/4)]/2.

At u = −1 the limit is 1+i, of brightness 2. This common offset will fool the threshold at every sufficiently large prime. The order 1/n² of the guaranteed tolerance is therefore sharp for this instrument. The constant in the sufficient bound may be conservative.

## Tests and rejection

Use every integer 2 through 101. Use an ordinary sieve for reference labels only. The wave simulation sums complex modes with no access to labels. Keep binary decisions in `strip.csv` and aggregate margins, control scores and missed labels in `shutters.csv`. The small display in the report will include 2, 4, 7, 9, 11, 13 and 15. No fitted threshold.

1. Require no errors for the ideal setting and common offsets u = ±1/12. Require every prime peak below 1.20 and every composite peak above 1.64 there. Check a uniform rectangular exposure of half-width 1/(12n²) separately for 2 through 31 with the same bounds. An error or missed bound challenges the derivation or implementation.
2. Try u = −1/4, −1/2 and −1. Record all misses. At −1 predict a false light on every prime ≥ 17 and an endpoint brightness within .25 of 2 on every prime ≥ 67. These finite cutoffs are guesses. Also try a centered rectangular exposure of half-width 1/n² for 2 through 31. Predict fewer false lights on primes than at common offset −1 over that same range.
3. At only the first tick, predict every odd composite will be missed. With just one pure n-turn wave of amplitude one, predict all composites missed. With just min(n,5) centered modes at gain 1/√min(n,5), predict every prime ≥ 31 falsely lights up. At those n the first tick puts all five arrows in an arc of width at most 8π/31.
4. Leave the shutter open for the whole cycle and compare the mean with the same threshold. Pairs of modes with equal k² survive. Predict means 2−1/n at odd n and 2−2/n at even n, and hence a false light on every odd prime. Test the mean independently on an equally spaced grid with more samples than the largest frequency difference.

Use standard Python. Check the saved decisions and summary values independently by evolving each mode between ticks. For the rectangular exposures compare integrating each mode pair analytically with composite Simpson quadrature over 256 panels. In u units the fourth derivative of the intensity is bounded by n(π/2)⁴, so for n ≤ 31 and half-width ≤ 1 the mean quadrature error is below 5 × 10⁻⁹. Allow 2 × 10⁻⁸ on those values and 10⁻⁸ elsewhere. Flag any decision whose side is numerically ambiguous, checking exact ties separately. Retain all misses.

Count the modes, highest frequencies, required gain, sensor count, placement, number of observations and work to combine them. Compare with direct classroom arithmetic. No human observer or physical apparatus is being tested.
