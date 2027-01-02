# A changing error can exactly imitate a different particle

Experimental · [Fixed errors and notation](RING_CUBIC.md) · [Verifier](ring_mixture.py) · [Control](ring_mixture_check.py)

Give every trial a hidden placement quality e in [0,r]. Conditional on e the three placement errors remain independent with the same probability e. A new e can be drawn on every launch. The label is fixed throughout the experiment. Neither the error distribution nor an individual trial's e is supplied to the observer.

At clock rate **one**, a fixed 30% error probability for I gives exactly the same terminal weight probabilities as A with this mixture.

| Error probability on an A trial | Fraction of trials, rounded |
| ---: | ---: |
| 0 | 0.1832724590 |
| 0.30 | 0.0881194463 |
| 0.50 | 0.7286080948 |

Both yield about 0.68538136, 0.27552760 and 0.03909105 for weights 4, 3 and 2 respectively. The verifier constructs the mixture in rational arithmetic. First mix the A endpoints to match the unchanged probability Z. That mixture overshoots the two-loss probability T for I at e=0.30. Mixing back toward A at e=0.30 leaves Z unchanged and matches T exactly. The remaining probability follows by subtraction. With independent trials even infinitely many samples from this one setting cannot decide which explanation holds.

This comparison allows **different unknown error distributions under the two possible explanations**. If the same distribution is independently fixed and known to both, the two labels differ. A shared set of calibrated controls changes the question.

## Slow the stopping clock

Let c make the endpoint A values of T+cZ equal, so c=(Tᴀ(r)−Tᴀ(0))/(Z(0)−Z(r)). Average the score 1 at weight two, 0 at three and c at four. For each label, bound the corresponding cubic over the entire error interval by subdividing it into eight equal parts and bounding each by its Bernstein coefficients.

| Clock rate q | Maximum error r | c, rounded | Guaranteed separation greater than |
| ---: | ---: | ---: | ---: |
| 1/2 | 1/4 | 0.233526 | 0.001327 |
| 1 | 1/4 | 0.130936 | 0.000708 |
| 1/2 | 1/2 | 0.254519 | 0.000421 |

In each row even the smallest possible expected score for I exceeds the largest for A. Linear averaging preserves the same gap under **arbitrary mixtures** within the interval. Thus at q=1/2 the ambiguity disappears, even if each explanation chooses its own distribution. The proof uses unrounded c. Discarding the time and keeping just the terminal weight is still sufficient in the exact ensemble limit.

This is a property of the coupled apparatus and reaction law. It does not establish that slower measurements are always better or that the resulting finite-sample test is cheap.
