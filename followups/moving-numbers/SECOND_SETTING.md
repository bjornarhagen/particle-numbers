# A second setting reveals hidden clock variation

Experimental · [Single-setting ambiguity](CLOCK_MIMIC.md) · [Verifier](second_setting.py) · [Control](conditional_tail.py)

**One extra exposure setting breaks the exact ambiguity in this model. Its statistical power can still be poor.**

Repeat the pure heavy pair experiment with clock rates Q and 2Q on independent trials. The base rate Q is drawn afresh from the same positive distribution. The reaction rate r must remain fixed. At multiplier s measure

    D(s) = Pr(weight 3) / [s Pr(weight 2)]
         = E[Q u(sQ)] / E[u(sQ)],   u(q)=3r/[(q+1)(q+r)(q+3)].

The denominator must be positive. For a fixed Q both readings equal Q. For s₂>s₁ the ratio u(s₂Q)/u(s₁Q) is a product of three strictly decreasing factors (a+s₁Q)/(a+s₂Q), one for each a=1,r,3. Under the first weighted distribution the extra factor has strictly negative covariance with Q unless Q is constant. This follows by averaging the product of the differences over two independent copies. Consequently D(2)<D(1) for every nonconstant Q.

At r=1 with Q equally likely to be one or three, the two readings are 9/7 and 32/27. A fixed-clock explanation of the first histogram alone fails at the second setting. Miscalibration of the multiplier or a change in the preparation distribution can also cause disagreement. The test identifies variation only within the model.

## A finite test with the nuisance clock removed

Collect n observations of weight 2 or 3 in each arm, counting discarded weight-4 trials as a cost. Among those n let Kⱼ count weight 3. These are independent binomial counts with odds sⱼD(sⱼ). Under a constant clock their odds ratio is exactly two. Conditional on K₁+K₂=k the probability of K₂=x is proportional to

    choose(n,x) choose(n,k−x) 2ˣ.

Use the largest lower tail with probability at most 5%. This is the [one-sided Fisher exact test with a specified odds ratio](https://stat.ethz.ch/R-manual/R-patched/library/stats/html/fisher.test.html). The lower tail detects the smaller relative odds predicted by clock variation.

| Base clock Q at r=1 | Reject with 400 observed drops per arm | Expected total preparations |
| --- | ---: | ---: |
| Fixed one | 4.32% | 3,067 |
| Equal mixture of 1 and 3 | 12.14% | 4,831 |
| Equal mixture of 1/4 and 4 | 40.51% | 2,300 |

These are exact binomial calculations rounded for display. The row for a fixed clock gives false alarms. The other rows give detection probabilities. A negative result at this budget offers little reassurance against moderate variation. The programs also check 3,150 strict decreases and 36 direct small null tables. There is no uniform finite sample guarantee against arbitrarily small variations.
