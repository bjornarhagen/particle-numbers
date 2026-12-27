# 185 · No pair on the disputed launch

**Row 114 has no gain or loss on bond 2,938 in the tested window. Row 111 has both.** These exact discrete results resolve a disagreement and a warning from the binary64 experiments of [165](../165-fold/).

The two disputed pulse strengths lie outside the tiny interval proved in [176](../176-edge/). That study found a critical gain q★ at which the two events meet at time 1,848. It predicted which side of the transition each probe would resemble. Here we check ten rational gains **individually**, from launch through every cell in the chosen rectangle.

| Rows in [165](../165-fold/sweep.csv) | Bond 2,938 | Bond 2,939 |
| --- | --- | --- |
| 107–109, 112–114, 122 | No event | One gain |
| 110, 111, 121 | One gain, then one loss | One gain |

No other zero occurs between ticks 1,780 and 1,940 on bonds 2,890 through 3,009 at any tested gain. On each probe the net local contribution is +1. A final winding also depends on the rest of the ring and later times.

## How close were the two changes?

On row 111 the gain occurs about 10⁻⁸ tick before the shared edge and the loss about 1.5×10⁻⁸ tick after it. The pair occupies consecutive integer steps. Measuring the duration by their labels overstates it by **more than 39 million times**.

| Row | Enclosed duration in ticks | Enclosed duration divided by q−q★ | Factor for one tick, lower bound |
| ---: | ---: | ---: | ---: |
| 110 | [2.07896, 2.07898] × 10⁻⁶ | [4410.307, 4410.324] | 481,000 |
| 111 | [2.5251, 2.5259] × 10⁻⁸ | [4409.93, 4411.21] | 39,590,000 |
| 121 | [6.56156, 6.56157] × 10⁻⁵ | [4410.3080, 4410.3086] | 15,240 |

All three ratios meet the planned bounds (4,400, 4,420). These finite quotients need not equal the limiting slope of about 4410.314. The [time brackets](probes.csv) use exact rational endpoints and include the uncertainty in q★ when bounding the quotient.

## Why the counts are conclusive here

The determinant of the two endpoint vectors at tick 1,848 is strictly negative on row 114, about −3.749×10⁻¹² at q=16712823527/17179869184. On row 111 it is strictly positive, about 4.090×10⁻¹³ at q=2089102941/2147483648. With the [sign and monotonicity tests](PLAN.md#test-timing-as-well-as-sign), these signs exclude both roots or require both. We bracket each root to at most 2⁻³⁸ tick. The [remaining cell tests](cells.csv) exclude the origin elsewhere.

The [256-bit error calculation](trace.csv) bounds the field error by 2⁻⁷² at each probe. The planned 128-bit comparison fails that error budget. The independent replay verified all ten trajectories. These are pointwise checks of the recurrence and bilinear interpolation. They leave open the behavior between the probes outside the interval of 176.

Generate with `python run.py 185`. Run `python -B experiments/185-disputed/check.py --details` for the stored checks and add `--replay` to independently reconstruct all ten histories and cell exclusions. The predictions and quotient bounds separately require the full 176 replay.
