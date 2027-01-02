# Do the extra particles make the hard case harder?

Experimental intervention · [Difficult pair](EXPOSURE_RESOLUTION.md) · [Why add stock?](WELL_MIXED_VIEW.md) · [Verifier](change_stock.py) · [Control](stock_replay.py)

**Yes for these two inputs. Without added stock a concrete decision rule needs at most 12,479,045 independent samples per decision at the tested clock rate two. With one added balanced pair, any rule needs more than 207 million for the same guarantee.** Both numbers refer to calculations. No millions of trials were run.

Keep 6A+2B versus I+5A+2B, λ=2, μ=1, unit light rate, one stopped weight per preparation, no recorded exposure time and error at most 1% under either input. Vary only the added p copies of B+C. For each p choose the smallest sufficient bound on the [same twelve clock settings](EXPOSURE_RESOLUTION.md).

| p | Initial weight | Selected q | Necessary trials | Sufficient trials |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 10 | 2 | 1,299,878 | 12,479,045 |
| 1 | 14 | 2 | 207,461,762 | 1,991,667,482 |
| 2 | 18 | 5 | 327,267,877 | 3,141,826,173 |

For the two known alternatives choose the one giving the greater likelihood of the recorded weights. On a mistaken decision the true likelihood is at most the geometric mean of the two likelihoods. Summing bounds each error probability by Aⁿ for n independent observations, with A the affinity of the two one-sample distributions. Since Aⁿ≤exp(−n(1−A)) and log(100)<4.61, rounding 4.61/(1−A) upward suffices. This uses the full histogram and need not work on the sample mean alone.

The program brackets every square root with rational endpoints of width 10⁻¹⁸. The [lower bound](EXPOSURE_RESOLUTION.md) uses the lower endpoint and the sufficient bound uses the upper. The extra precision slightly strengthens the earlier lower bound. The control independently reconstructs 18 stopped distributions. Even comparing the best sufficient count without stock with the weakest necessary bound with one pair on this grid gives a factor over sixteen.

The raw inputs already contain two heavy particles. Adding one balanced pair puts them at H=z=4, cancelling the third derivative contrast. A second pair restores that contrast but does even worse by this criterion. The order of first separation does not by itself measure practical distinguishability.

This pair was selected from the earlier search for difficult inputs. It is a targeted counterexample to always adding stock, without a guarantee of improved performance on new packets. A reader meant to work on every input still has to handle the cases with no heavy particles.
