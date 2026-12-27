# 79 · A line, a plane and a fourth corner

**Changing the spacing between four weak pushes changed the geometry of the response.** One period apart gave an almost straight line of signals. A quarter period apart gave a plane. Three measured histories predicted a fourth to within 0.16% of a typical edge length on every tested face.

We used the [four-push measurements of 69](../69-memory/). That experiment fitted a sinusoid with two coordinates. Here we gave the signals **600 coordinates**, one per sample after removing each signal's mean. Nothing in the measurement limited the responses to a plane.

## Can we add two changes?

Start with four negative pushes, written `----`. Compare it with two new launches, `--+-` and `---+`. Each changes one of the last two signs. Add their measured changes to the starting waveform to predict a fourth launch, `--++`.

```text
prediction(−−++) = signal(−−+−) + signal(−−−+) − signal(−−−−)
```

The signals are points. A difference between points is a vector. The prediction asks whether the same change of one push produces the same vector when another push changes too. The four measured points form a parallelogram if it does.

For the quarter-period example on the main grid, the two vectors had root mean square lengths 0.002038 and 0.002070 in enclosed charge. Their cosine was −0.00487, close to a right angle. The predicted fourth corner missed by **0.0745%** of the mean of those two lengths.

## How many directions mattered?

We repeated the test on all 24 faces of the four-sign cube. Each face changes two signs and fixes the others. For dimension we subtracted the mean waveform of all 16 points and looked for the fewest orthogonal directions that contained 99% of the squared variation. The primary signal was the charge inside radius 12 measured from 10,000 to 15,990 after the final push.

| Strength | Spacing in periods | Grid | First direction | First two | Dimensions for 99% | Worst fourth-corner error |
| ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 0.0001 | 1 | Main | 99.998% | 99.999% | 1 | 0.153% |
| 0.0001 | 1 | Fine | 99.997% | 99.999% | 1 | 0.153% |
| 0.0001 | 1/2 | Main | 99.998% | 99.999% | 1 | 0.155% |
| 0.0001 | 1/4 | Main | 50.842% | 99.998% | 2 | 0.137% |
| 0.0001 | 1/4 | Fine | 50.877% | 99.998% | 2 | 0.136% |
| 0.03 | 1 | Main | 49.7% | 88.2% | 3 | 279% |
| 0.03 | 1 | Fine | 49.7% | 87.8% | 3 | 283% |
| 0.03 | 1/4 | Main | 61.1% | 94.9% | 4 | 330% |
| 0.03 | 1/4 | Fine | 60.2% | 95.0% | 4 | 328% |

The simple explanation is one weak oscillation. Shifting a sinusoid by a full period keeps its direction. Half a period reverses it. A quarter period supplies a second direction. Over a finite window those two directions need not have exactly equal lengths or be exactly perpendicular.

We [required](PLAN.md) every fourth corner to land within 5%, each cosine to be within 0.10 of the timing prediction and the expected dimension to account for 99% of the variation. All weak groups passed, including the earlier window and the independent measurement at the center. Across those choices, the largest cosine error was 0.0188 or less. Every strong group failed. The extra directions in a finite set of recordings need not represent additional physical modes.

## What depends on the clock?

Rolling all signals by the same 11 sample positions preserved all results. This follows from the chosen distance. Rolling each signal by a different multiple of 11 broke the timing comparison. Every weak group now required seven or eight dimensions, and the worst relative error in each group was between 244% and 325%. These circular shifts splice the ends of the recordings together. They are a check on alignment, not a physical time evolution.

We supplied Euclidean distance, a common clock and the rule for comparing histories. The agreement of a separate fourth launch with the vector sum was a test of the field dynamics. These overlapping tests reuse the same sixteen points and previously seen data.

## Reproduce

Run `python run.py 79` for the [face measurements](faces.csv) and [dimensions](spaces.csv). The [driver](vectors.py) uses singular values of the centered waveforms. Each face identifies the four launches by ID in [69](../69-memory/words.csv). Sign positions start at zero. The [checker](check.py) recovers dimensions, angles and fourth-corner errors independently from all pairwise distances, then checks synthetic signals, a deliberate interaction and a zero-length edge.
