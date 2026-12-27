# 85 · A prime preference created by filtering directions

**The cloud did not reliably return more often after a prime number of breaths. Counting only the first close return in each direction made primes look better.** The effect of that filter almost disappeared when we used three clouds as coordinates.

The [records in 77](../77-returns/) included several prime waiting times. We had seen those records before this test. We [chose the comparisons](PLAN.md) and then ran eight new profiles on each of two grids.

## A direction can repeat before the field comes close

The center of each cloud spins as it expands and contracts. At the first central magnitude peak after time 20,000, start counting turns and breaths. At each later peak plot a point with two integer coordinates.

* The horizontal position n is the number of breaths.
* The vertical position m is the nearest whole number of turns since the start.

A **close return** means the actual rotation is within 1/8 turn of m. A **ray** is the line from the origin through the point, extending forward. Different numbers of breaths can land on the same ray.

| Breaths | Measured turns, w = 0.98225 | Rounded point | Miss in turns | Close? |
| ---: | ---: | --- | ---: | --- |
| 4 | 231.19943 | (4, 231) | 0.19943 | No |
| 8 | 462.02073 | (8, 462) | 0.02073 | Yes |

Both points have the same slope. At eight breaths we had already observed this ray. Yet this was its **first close return**. The shorter point existed on the integer grid, the cloud visited it, and the field missed the requested direction there.

We checked every earlier lag from each starting peak. Across all 144 lags and 16 starting peaks in the new main-grid runs, there were 4,668 close observations. Of these, 2,964 were the shortest integer point on a ray. Another 58 were first close returns even though the ray had a shorter integer point. The fine grid gave 4,485 close observations, 2,808 shortest points and another 72 first close returns. The readings share trajectories.

## Prime versus nearby composite lags

Our main comparison uses all 18 pairs of a prime and a composite separated by six between 31 and 144. That keeps each pair in the same residue class modulo six. Each pair carries equal weight, so some lags occur more than once. The table shows how often the direction returned before and after keeping only the first close visit on each ray.

| Grid | Raw prime | Raw composite | Raw gap | First prime | First composite | First gap |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Main | 28.13% | 24.26% | +3.86 | 28.13% | 23.13% | +4.99 |
| Fine | 23.00% | 23.31% | −0.30 | 23.00% | 18.75% | +4.25 |

Gaps are **percentage points** computed before rounding. We also calculated a rigid step from each profile’s two independent frequencies, Ω/σ, as in [61](../61-golden/). The raw gaps exceeded those clock predictions by just 0.39 points on each grid. Neither grid met the required five-point excess. Changing the peak detector kept the main raw gap positive and the fine one negative.

The earlier profiles of 61 gave raw gaps of +0.07 and −7.01 points. After filtering they gave +3.68 and +4.38. The new runs confirmed the direction of the filtering effect. Its exact size depends on the profiles.

## Why a filter can favor primes

Suppose each cloud advances a perfectly constant number of turns per breath, with its fractional part chosen independently and uniformly from zero to one. At lag n, rounding to the nearest integer gives each residue modulo n the same chance. To see this, break the circle into n equal arcs centered on the n possible fractions. Within every arc the rounding error in turns spans the same interval from −1/2 to 1/2.

The raw probability of coming within 1/8 turn is therefore 1/4 for **every** lag. To test two or three clouds, form (n, m₁, m₂) or (n, m₁, m₂, m₃) and require each coordinate to come close. With d independent clouds the raw probability becomes (1/4)ᵈ.

There are nᵈ possible residue tuples. Some directions lie on earlier grids. At a prime n, only the all-zero tuple does. At n = 6 with one cloud, the fractions 0/6, 2/6, 3/6 and 4/6 already occur at smaller denominators. Only 1/6 and 5/6 are new. At n = 7, six of seven are new.

For a rigid step, if there is a smaller point at lag k on a close ray, every error at that point is k/n times the later error. The earlier point must have been visited closely. We can therefore multiply the raw probability by the fraction of directions that are new, computed by counting the integer grid exactly. The measured example at four and eight breaths shows why real trajectories need a separate check.

| Cloud coordinates | Uniform raw chance | Uniform prime gap after filtering | Gain from filter, new main | Gain from filter, new fine |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 25% | 5.096 | 1.128 | 4.557 |
| 2 | 6.25% | 0.209 | 0.000 | 0.508 |
| 3 | 1.5625% | 0.009 | 0.000 | 0.037 |

The last three columns are percentage points. With three clouds a direction can repeat only if **all three** coordinate ratios repeat at the same earlier lag. This is rare even for composite lags. Before imposing the closeness test, the geometric advantage in new directions falls from 20.38 points in one coordinate to 0.57 in three. On the new fields the advantage in first observed directions fell from 19.88 to 0.08 on the main grid, and from 16.32 to 0.30 on the fine grid.

We predicted a filtering gain of at least one point with one cloud, dropping below half that gain with three. Both grids passed. The extra coordinates use **separate trajectories at the same number of breaths**. They say nothing about extra physical dimensions or simultaneous events in interacting clouds.

## How easy is it to find a bigger gap?

* Shifting the starting peak moved the one-cloud raw contrast from −0.69 to +9.03 points on the main grid and −4.17 to +6.25 on the fine grid.
* Matching immediate neighbors gave raw gaps of +1.65 and −1.71 points. Separation 30 gave +8.59 and +3.57 with just seven pairs. Halving the tolerance gave 0.00 and −0.65 points at separation six.
* We shuffled lag labels 4,096 times within 30-lag blocks and residue classes modulo six. The single-comparison absolute raw gap was matched or exceeded 1,239 times for the main grid and 3,946 times for the fine grid. Allowing a search over all planned comparisons, **every shuffle** gave a gap at least as large as either primary result. Even the largest absolute gap in the full search was matched or exceeded 2,299 times. These controls test how much the labeling matters under that shuffle rule.

## Reproduce

Run `python run.py 85` for [16 new launches](trials.csv) and [peak measurements](peaks.csv). The [driver](rays.py) reuses the equations, solver and detectors of 61 and the independent linear calculation in [37](../37-spectrum/). All selected windows passed the resolution checks.

In [lags.csv](lags.csv), `primitive` counts shortest integer points and `observed` counts first observed rays regardless of distance. Among the `raw` close observations, `integer` counts shortest integer points, `first` counts first observed rays and `close` counts first close visits. The [contrasts](contrasts.csv) use origin −1 for the pooled result and 0 to 15 for individual starts. The [controls](controls.csv) begin with the observed statistics at draw zero. Run `python experiments/85-rays/check.py --details` to verify the grid counts, earlier visits, detector comparisons and every shuffle independently.
