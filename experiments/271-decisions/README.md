# 271 · Better current estimates can give worse winding decisions

At **96 shots**, four directions gave the correct zero winding about **61.3%** of the time on one test state. Seven directions reached **82.7%** on that same state. For a nearby state with two turns the ranking reversed. Four identified the signed turn about **25.5%** of the time and seven only **10.8%**. Neither score on that second state is good.

These probabilities come from exact counts under the [268 measurement model](../268-precision/). Both instruments use the same total number of independent observations and the same decision rule. Compare the estimated absolute pole coefficient |A| with the estimated length of the other two current coefficients, √(B²+C²). If the pole wins, report two turns with the sign of A. If the length wins, report zero. We score an exact tie as a failure. The confidence rule of 268 can abstain when the margin is small.

## Why the ranking reverses

The [268 covariance result](../268-precision/) gives the four-axis estimate of (B,C) smaller variance in every direction. Both instruments estimate A the same way. When all three true coefficients are tiny, more fluctuation in B and C tends to increase their **estimated length**. That makes the seven-axis instrument more likely to report zero. For a zero-winding state this bias can push a noisy estimate toward the correct answer. It can also hide an actual turn.

For D=x²−y², E=2xy and R=x²+y²−2z² take the two states D+iεE and D+iεR, normalized separately. The first has W=+2 on the equator and the second W=0 for every ε>0. As ε approaches zero both converge to the same real state D with nodes on that circle. Almost identical data then call for different decisions. A high success rate on the zero-winding state alone can reflect a preference for that answer.

## Exact success probabilities

Each cell gives the percentage of correct signed decisions for **four / seven** axes, rounded to one decimal place.

| True W | ε | 12 shots | 24 shots | 48 shots | 96 shots |
|---|---:|---:|---:|---:|---:|
| +2 | 1/64 | 22.4 / 10.1 | 23.1 / 9.8 | 24.0 / 9.9 | 25.5 / 10.8 |
| 0 | 1/64 | 58.7 / 77.7 | 59.5 / 79.8 | 60.5 / 81.5 | 61.3 / 82.7 |
| +2 | 1/4 | 60.7 / 34.2 | 75.6 / 44.7 | 90.3 / 64.7 | 98.4 / 85.9 |
| 0 | 1/4 | 75.7 / 84.1 | 85.3 / 88.7 | 94.3 / 93.0 | 99.0 / 97.1 |

Ties have positive probability. At ε=1/64 and 12 shots they occurred about .8% of the time for four axes and 4.3% for seven on either state. Even if every tie were credited to whichever instrument lost each comparison at ε=1/64, all eight rankings would survive. Each [probability record](bounds.csv) separates −2, 0, +2 and ties.

The zero-winding state at ε=1/4 illustrates the limit of the bias explanation. Seven does better at 12 and 24 shots. **Four does better at 48 and 96.** These are separate tested budgets. The calculations do not locate a unique crossover or establish a universal ordering.

## What survives as the sample count grows?

Let ε=t/√N with fixed 0<t≤1/64 and N grow through multiples of 12. The margins stay positive and shrink at the scale of sampling noise. In the limit, four axes have over five percentage points more success on +2, while seven have over twelve points more on zero. The [proof](PLAN.md#an-analytic-limit-with-nonzero-margins) uses the joint normal limit of the three coefficient estimates. At the common limiting state their scaled pole variance is 28.125. The scaled tilt variances are 12.5 and 21.875 for four versus 70.3125 and 60.9375 for seven. The finite table uses fixed ε and requires no normal approximation.

All [controls](controls.csv) passed. Run `python run.py 271` and `python -B experiments/271-decisions/check.py --details`. The two calculations rotate or project the angular functions independently, combine exact score laws and compare the squared decision margins as integers. These results concern this specific decision rule. They leave open the best use of the full data.
