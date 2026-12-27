# 230 · Mode 20 and the phase of the returning wave

**A near-zero of the free wave does not explain mode 20.** The actual small slope comes from two changes that work together. At higher frequencies we can also prove that the sequence of limiting costs never settles to a single value. The proof works whether or not the event time divided by π is rational.

## What happens at 20?

In [226](../226-restricted/) one cosine can help correct the slope at the moving zero of the ring wave. The efficiency depends on the ratio of its conversion response I to its slope response B. Frequency 20 had an unusually small positive B, which made this ratio large. We picked this frequency because of that observation.

Let T be the original crossing time and q=20/4=5. The free phase has sin(qT) near **−.703**, far from zero. Compare the response to a small vertical velocity change i cos(5x) with three linear calculations. Each comparison keeps the same event geometry. We vary the equation for the small change.

| Tangent equation | Slope response B, rounded out |
|---|---:|
| Free transport after removing damping | −.18819 to −.18818 |
| Damping retained, no reaction | −.19415 to −.19414 |
| Damping and linear reaction | −.26388 to −.26386 |
| Actual tangent including the derivative of the cubic force | .00297 to .00433 |

The last step changes the slope at the original site by **+.04104 to +.04145**. It also changes the shift of the event, which contributes **+.22580 to +.22675** relative to the linear reference. Either adjustment alone leaves the slope negative. Together they give the small positive answer. Both adjustments come from the same change in the tangent equation. This decomposition does not separate them into independent physical causes.

## Does a high-frequency calculation help at 20?

The [expansion](PLAN.md#a-two-term-expansion) predicts the first term in B from a sine of the return phase. A cosine of that phase enters at the next order. At 20 this reduces the absolute slope error from over .1389 to under .0220. **Both predictions still have the wrong sign.** The second predicts −.01764 to −.01663. Its cancellation would occur at q tan(qT) between −4.334 and −4.297. The actual phase gives about −4.938. The two terms partially cancel but do not explain the full effect.

Across [frequencies 1 through 64](phases.csv) the first term gets 47 signs right and the two terms together get 57. The latter misses 1, 2, 3, 4, 6, 12 and 20. It even spoils a correct first sign at 2. All signs in these comparisons are resolved by intervals against the independent calculations in 226. Neither asymptotic approximation supplies a general accuracy bound at finite frequency.

## Why one limiting cost cannot fit all frequencies

Use the limits in a specific order. First fix the chosen frequency n. As in [226](../226-restricted/PLAN.md), give the remaining frequencies a small positive RMS allowance τ, much smaller than the total allowance. The cost Lₙ is the limiting least **peak velocity change times τ** needed to reach winding below −2 as both allowances tend to zero. It applies for Bₙ≠0. Now let n increase.

Write q=n/4. The slope and conversion responses both have leading terms proportional to sin(qT)/q. If n|sin(qT)| tends to infinity, the ratio approaches the ratio of the coefficients. But near a zero of this sine the next terms can be equally important.

| Phase condition on a sequence of indices | What follows for Lₙ |
|---|---|
| n\|sin(qT)\| tends to infinity | A single limit between .33047 and .33196 |
| 0 ≤ q tan(qT) ≤ 1 | Every limit point lies between .48202 and 1.08865 |

In both cases Bₙ is eventually nonzero. Both sequences exist. For the second, if T/(4π) is rational take multiples of its denominator. Otherwise use the denominators of continued fraction approximations from below. There is a gap of more than .15007 between the two cost enclosures. This proves nonconvergence even if we discard all indices with Bₙ=0.

The first behavior still holds on a set including at least **312,046 in every consecutive 312,047 indices**. This counts membership in an asymptotic sequence. It does not specify how large n must be to approximate an individual cost. The proof checks how closely any smaller index difference can align two phases using the certified uncertainty of T. The first possible alignment at 312,047 comes from that uncertainty. Widening the time range by a factor of 10,000 reduces this index to 4,306. Neither calculation detects an exact period.

## Evidence and limits

The [coefficient bounds](bounds.csv) combine [221's responses](../221-adjoint/) with [212's integrals](../212-equality/). The extra integral F lies between −6.6340 and 3.5753. Grouping four steps at a time reduces the absolute error bound for its second part from about 5.225 to 4.837. The sign of F itself is unnecessary for the separation. All [planned comparisons](controls.csv) pass, including the predicted failures of the finite-frequency sign models. The argument leaves open the full range near negative values of q tan(qT) for this specific launch.

The first independent check disagreed at the grouped bound. The [driver](resonance.py) used separate copies of the uncertain last time width in two integrals as planned. The [checker](check.py) had canceled their shared uncertainty first. For width w that changes an upper endpoint by exactly 17(w⁺−w⁻)/128 before taking square roots. The corrected checker requires the original calculation and separately verifies inclusion of its tighter result. The saved tables were unchanged.

After checking 212, 221 and 226, use `python run.py 230` to rebuild and `python -B experiments/230-resonance/check.py --details` to check the evidence. See the [plan](PLAN.md) for the analytical arguments and thresholds. The finite comparisons use rigorous intervals. The asymptotic statements use the proof as well as those intervals.
