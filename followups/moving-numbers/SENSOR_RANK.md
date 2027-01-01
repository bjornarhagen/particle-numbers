# Why four point sensors can suffice and three fall short

Experimental · [Wave coefficients](MOMENTS.md) · [Rank calculation](sensor_rank.py) · [Determinants](rank_check.py) · [Four-point construction](FOUR.md)

The original three-coefficient reader uses five points. **Four are sufficient with a different carrier.** The lower bound here is for fixed point sensors of final negative velocity. It concerns an exact leading-order calibration before rounding. It leaves open nonlinear readers, measurements of other fields, arbitrary weighted integrals, higher orders and small finite lookup problems.

## The requirement

Keep the same [two sender maps](TRIPLES.md). Allow any fixed smooth enough carrier. For each output use fixed linear combinations of the samples with weights of the form A/ε⁴+B/ε², allowing an additional bounded weight. Require convergence to the three unrounded product coefficients for every word as ε tends to zero. All arguments below already apply at capacity one.

Take the five shapes in [the expansion](MOMENTS.md) as column vectors of their samples. For the reading to remain finite, each A must annihilate f. The term from B can then contribute only a multiple of D₀ in the limit. In the fourth-order term the direction f is gone. The remaining coefficients multiply F, J, f F² and F³.

The five scalar functions D₀/16 and the four coefficients just listed are independent on the allowed launches. The exact determinant uses the input pairs (t²,1), (t,t), (t,1), (t+t²,1), (1,1) in polynomial notation. The three desired answers form an invertible linear combination of D₀, D₁ and D₂. Thus the two extra readings need two independent directions after killing f, F and J. Any component left on F or J introduces an independent unwanted term.

If f,F,J span at least two dimensions on the sensors, their annihilator needs at least two more. If they span at most one, f or F vanishes there, or f is proportional to F. In every such case f F² and F³ fail to provide two independent columns. This proves the lower bound. When the first three shapes are independent the same reasoning requires five points.

To use four, arrange for J to lie in the span of f and F at the sensor positions while keeping the last two shapes independent modulo that span. The [flat pulses](FOUR.md) realize this with spacings inversely proportional to the number of pulses that have passed.
