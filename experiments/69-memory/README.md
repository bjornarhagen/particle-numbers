# 69 · Three ways to add four pushes

**We read the intended sum in all 80 weak trials. With stronger pushes, 24 of 64 trials gave the correct nearest class and only 12 of 64 also came within 0.20 of the target.** We changed what the cloud added by changing the time between pushes. The readout needed a clock to recover signs.

Try two histories with the same number of pushes in each direction. Read the signs from left to right.

| Pushes | One period apart | Half a period apart | Quarter of a period apart |
| --- | ---: | ---: | ---: |
| `--++` | 0 | 0 | 2 + 2i |
| `-++-` | 0 | 0 | −2 + 2i |
| `-+-+` | 0 | 4 | 0 |

These are the ideal outputs. The real and imaginary parts measure two components of one oscillation, a quarter turn apart. On the main grid the first two quarter-period readings were 2.001 + 2.000i and −2.000 + 2.002i. A simple count of plus and minus signs cannot predict both.

## One calibration for all histories on each grid

We used the spherical cloud at w = 0.988 from [67](../67-drive/). Each push rotates the complex field by ±εr²/(100+r²) on both stored time layers. The sign describes the direction of the push. Each rotation preserves the charge at every grid point.

We measured Q12, the charge inside radius 12. We used the breathing frequency σ from [37](../37-spectrum/) and one positive push of size 0.0001 for calibration. Over times 4,000 ≤ t < 10,000 after that push we fitted a constant plus Re(C exp(iσt)). The complex coefficient C sets the size and phase of the response.

For each four-push trial we started a new clock at the **last** push. We fitted the coefficient B over 10,000 ≤ t < 16,000 and read Z = B / (C ε/0.0001). The decoder knew the spacing, push strength and grid. It saw none of the four signs. Every possible sequence of four signs was held out of calibration.

In a linear response, each earlier push has had more time to turn. With spacing D the prediction is

```text
Z ≈ s₀ u³ + s₁ u² + s₂ u + s₃,   u = exp(iσD).
```

One period gives u = 1 and the usual sum. Half a period gives u = −1 and the alternating sum. A quarter gives u = i and two differences, (s₃ − s₁) + i(s₂ − s₀). We used spacings 786.4, 393.2 and 196.6 from the main grid. We kept the same physical spacings on the finer grid. Its free period is slightly shorter. We saved the prediction with each grid's actual σ separately from the ideal integer target.

## Did the readings land close enough?

The [plan](PLAN.md) required the nearest class to be correct and the distance from its ideal value to be below 0.20 in units of one scaled push. The full and half cycles give five classes. The quarter cycle gives nine. Several histories share each sum, so reading a class can leave the sequence of signs ambiguous. We counted each grid separately.

| Push size | Spacing | Grids | Nearest class correct | Within 0.20 | Largest distance |
| ---: | --- | ---: | ---: | ---: | ---: |
| 0.0001 | Full | 2 | 32/32 | 32/32 | 0.0222 |
| 0.0001 | Half | 1 | 16/16 | 16/16 | 0.0046 |
| 0.0001 | Quarter | 2 | 32/32 | 32/32 | 0.0049 |
| 0.03 | Full | 2 | 14/32 | 8/32 | 4.0421 |
| 0.03 | Quarter | 2 | 10/32 | 4/32 | 3.7617 |

The central field magnitude gave the same total successes at both strengths. We also predicted the entire late oscillation using the calibrated sinusoid and the actual timing. The largest Q12 waveform error was 0.0157 or less for weak pushes and 5.73 for strong pushes. The error is √2 times the root mean square of the mean-subtracted residual, divided by |C| ε/0.0001.

**Lose the phase and the signs become ambiguous.** Using only |Z|, all 80 weak targets were among the nearest choices. Only 26 had a unique answer, all zero. Opposite nonzero classes have equal target sizes. A half-turn error in the phase reference reversed all 54 nonzero weak readings. This control tests our decoder. Other features of a nonlinear waveform might still carry information about the signs.

## Strong pushes left a record of order

We compared pairs of histories with the same ideal answer. First subtract each history's prediction using its actual timing. Then measure the distance between the residuals. Every weak distance was below 0.006. With strong pushes, **19 of 27 pairs** at the full period and **8 of 10 pairs** at the quarter period exceeded 0.25 on both grids. For example, `---+` and `+---` both sum to −2. Their full-period residuals differed by 3.37 and 3.31 on the two grids.

The difference also shows up without fitting a frequency. In the late window, the strong full-period sequence `--++` gave a root mean square variation of 0.1846 in Q12, compared with 0.00624 for `-++-`. The ratio was 29.6 on the main grid and 28.0 on the fine grid. Both sequences sum to zero. After subtracting the small sinusoid predicted from imperfect timing, the ratios were 29.6 and 28.4.

### A small reading can hide a large oscillation

After scoring, we inspected `++++` at the full period. We estimated the period by linearly interpolating upward crossings of the late window's mean and averaging the time between crossings. The strong trials gave only six complete intervals each.

| Grid | Push | Measured period | Q12 variation, RMS | Fitted size | Size from RMS |
| --- | --- | ---: | ---: | ---: | ---: |
| Main | Weak | 786.4 | 0.00414 | 4.00 | 4.03 |
| Fine | Weak | 786.0 | 0.00414 | 4.00 | 4.03 |
| Main | Strong | 910.4 | 1.267 | 0.129 | 4.11 |
| Fine | Strong | 909.2 | 1.271 | 0.091 | 4.12 |

Fitted size is |Z| at the original frequency. Size from RMS uses √2 times the raw variation divided by |C| ε/0.0001. The strong oscillation slipped out of phase with the clock. That explains why a small fitted value alone cannot establish cancellation. We have no test here of how long these differences last, whether we can reconstruct every history, or how much of the period change comes from changes in the cloud itself.

## What it means to represent a number

A story about AI and integers prompted this test. [Quanta Magazine](https://www.quantamagazine.org/the-ai-avalanche-continues-to-sweep-over-math-20261211/) attributes the phrase “like finally being able to meet the integers for the first time” to Levent Alpöge at Anthropic, discussing work with a colleague and Claude. [OpenAI’s public math repository](https://github.com/openai/math) separately describes research with an internal model. [Kantamneni and Tegmark](https://arxiv.org/abs/2502.00873) report a helical representation of numbers in three language models. Our test uses a representation we designed in a simulated wave. It makes no inference about how a model works internally.

Changing the numeral base in [66](../66-radix/) left the underlying quantity unchanged. Here we changed the motion by timing the pushes. The weak cloud approximately combined them as a linear oscillator would. The integer labels, pulse signs and clock came from us.

## Reproduce

Run `python run.py 69` at the project root. The [driver](memory.py) uses the radial solver and damping layer from 67 with outer radius 320. We halved the grid step from 0.25 to 0.125 and the time step from 0.1 to 0.05. Maximum charge imbalance including absorption stayed below 10⁻¹¹ and the largest charge change during a push stayed below 10⁻¹³.

The [launches](words.csv) use `m` for minus and `p` for plus. Each ID links the [time series](history.csv) to the [readings](readout.csv) for the two observables. The two single-push references have no test readings. The [checker](check.py) reconstructs the fits independently from the saved samples, verifies the decoding and repeats the period and history checks. Run `python verify.py` at the root.
