# 66 · Can another base predict a cloud's next turn?

**All ten rotations fit a single fractional digit within 1° once we could choose any base from 2 to 36. None passed all four predicted returns.** In base ten alone, no rotation fit within 1°. The wider search offers so many short descriptions that it covers 91.14% of a circle.

There is a useful difference between writing a rotation another way and feeding a rounded step back into a calculation. For example, base twelve gives the exact angle 137.5° a particularly short label. It also makes a rounded golden angle look periodic.

## How to manufacture a perfect return

An exact 137.5° step is 55/144 of a turn. Write it in base twelve and it becomes **0.47₁₂** because 4/12 + 7/144 = 55/144. The same step in base six is 0.2143₆. Either way the first exact return is at 144 steps. In decimal, its expansion continues forever.

The golden angle is (3−√5)/2 turns, about 137.507764°. It has no finite expansion in any integer base. Yet when we round it to two, three or four fractional digits in base twelve, we get **0.47₁₂, 0.470₁₂ and 0.4700₁₂**. All three equal 55/144 exactly. The change of −0.007764° per step erases a real difference after 144 steps.

| Step used in the calculation | First exact return | Miss after 144 steps |
| --- | ---: | ---: |
| Golden angle, exact | Never | 1.118023° |
| Golden angle rounded to 0.47₁₂ | 144 | 0° |
| Golden angle rounded to 0.47005₁₂ | 248,832 | 1.041667° |
| Golden angle rounded to 0.382₁₀ | 500 | 2.88° |
| Golden angle rounded to 0.381966₁₀ | 500,000 | 1.117440° |

Rounding a display leaves the motion untouched. Replacing the step with that displayed number changes the motion. An equal number of digits in different bases also provides different precision. Two places in base twelve provide 144 bins, compared with 100 in decimal.

A reduced fraction p/q terminates in d places or fewer in base b exactly when q divides bᵈ. Since 144 = 2⁴ × 3², a finite label for 55/144 needs a base divisible by six. Among the tested bases, 12, 24 and 36 require two fractional digits, while 6, 18 and 30 require four. The return period is still 144 because p and q have no common divisor. Our [controls](controls.csv) show each exact expression and the effect of replacing it with one through six rounded digits.

## Was one digit useful on measured waves?

We revisited the ten main trajectories from [61](../61-golden/). The [plan](PLAN.md) is retrospective. We used 36 breathing intervals to choose a digit and reserved the next 144 for scoring. We had seen 61’s results before choosing this test. The trajectories include two grids per profile.

The training step is the unwrapped number of turns during those 36 intervals divided by 36, dropping the whole turns. For each base b choose the closest k/b on the circle. Then take the closest across bases, preferring a smaller base on ties. For example 0.1₃ and 0.4₁₂ represent the same third-turn. Each predicts a return after three steps. The table uses ordinary decimal integers for the reduced fraction p/q. A through Z label digits 10 through 35.

| w | Grid | Chosen label | p/q | Fit error | Miss at lag q | Miss at lag 4q |
| ---: | --- | --- | ---: | ---: | ---: | ---: |
| 0.982 | Main | 0.2 base 3 | 2/3 | 0.629° | 26.08° | 11.17° |
| 0.983 | Main | 0.1 base 3 | 1/3 | 0.281° | 29.76° | 9.35° |
| 0.984 | Main | 0.3 base 19 | 3/19 | 0.106° | 8.50° | 22.44° |
| 0.985 | Main | 0.N base 34 | 23/34 | 0.169° | 53.67° | 143.78° |
| 0.986 | Main | 0.Q base 31 | 26/31 | 0.194° | 20.15° | 63.79° |
| 0.982 | Fine | 0.G base 23 | 16/23 | 0.042° | 24.10° | 51.58° |
| 0.983 | Fine | 0.D base 36 | 13/36 | 0.188° | 6.72° | 9.59° |
| 0.984 | Fine | 0.5 base 27 | 5/27 | 0.288° | 6.22° | 51.58° |
| 0.985 | Fine | 0.N base 33 | 23/33 | 0.165° | 39.83° | 135.64° |
| 0.986 | Fine | 0.B base 13 | 11/13 | 0.132° | 6.53° | 18.99° |

We tested the actual directions at q, 2q, 3q and 4q intervals after the shared starting peak. Only one of the 40 readings was within 2°. It was 1.42° at lag 38 for w=0.984 on the main grid. Both planned predictions failed. No trajectory passed all four readings, and only four had a smaller root mean square phase error over all 144 lags than the unrounded training step. Only one beat the independent frequency-ratio forecast Ω/σ from 61.

The step varies between peaks, and even a small mean error accumulates. For w=0.985 on the main grid, 23/34 agreed with the earlier mean to 0.169° but missed the measured direction by 143.78° after 136 cycles. With the extra 36 training intervals we reached back as early as time 12,564. In both w=0.986 runs this predates the 20,000 cutoff used to start late windows in 61. Transient motion can affect the training mean. Nothing here changes 61’s measurement of actual peak directions. Its two ideal angle controls kept their different 144-step returns.

## How many ways can a digit fit?

Each label 0.k in base b supplies one of b possible fractions from zero through (b−1)/b. The 665 labels in this search give only 396 distinct steps. Put all the steps around a circle. Across each gap of width g, the two neighboring labels cover a total of min(g,2a) within angular tolerance a. Sum over the gaps including the one crossing zero.

| Tolerance | Decimal only | At least one base from 2 to 36 |
| ---: | ---: | ---: |
| 0.1° | 0.56% | 22.00% |
| 1° | 5.56% | 91.14% |
| 2° | 11.11% | 96.03% |

These are exact arc lengths rounded to percentages. They describe a uniformly chosen step. The cloud trajectories need not follow that distribution, and the two grids repeat the same profiles. The comparison shows why a short label by itself gives weak evidence about the physical motion.

Run `python run.py 66` for the [driver](radix.py), [350 forecasts](forecasts.csv), [circle coverage](coverage.csv) and controls. We use the primary detector’s unwrapped turns from 61. Columns `step` and `model` are in turns. The return and root mean square errors are degrees. The [checker](check.py) reconstructs the steps from consecutive increments, merges intervals independently, parses the base-specific labels and verifies the periods. Run `python verify.py` at the root.
