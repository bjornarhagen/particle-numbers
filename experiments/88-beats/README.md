# 88 · Can two clouds return together on a chosen turn?

**The first beat predicted when the next seven would occur in all 28 long paired runs. It failed to predict the exact turn count in all 28.** One beat takes roughly a hundred turns, so a fairly good time prediction can still miss several turns. We found no consistent advantage for the four primes we supplied.

[85](../85-rays/) compared separate simulations. Here two clouds shared one box, started with no imposed translation, and interacted through the [same equations as 65](../65-coupling/). Each has a fast rotating internal direction and can breathe much more slowly. We followed the fast rotation.

## What a return means

Start the left profile at rate 0.984 and set the right rate to 0.984(1 − 1/n). In an ideal pair of rigid rotations the right cloud completes n − 1 turns while the left completes n. This puts the target into the launch. No later correction enters the equations.

We measured both centers at the **same time**. Let L and R count turns since launch, each in its own direction, and let B = L − R. A beat occurs when B passes a positive integer from below. The first beat has time T₁ and left count K₁, usually fractional. At the exact time of the nth left turn, the right direction misses its start by the distance from B to the nearest integer.

We also measured D, the size of the difference from the initial complex field divided by its initial size. Both sizes use volume-weighted sums of squares under a square root, over two fixed balls of radius 12. This test includes phase and motion. We did not rotate or move the fields to find a better match. A small D leaves velocities, the real field and everything outside the balls unchecked.

## The first beat

The [plan](PLAN.md) set three separate tests for each group of eight. Predict the nearest whole left turn from the two launch rates corrected for the time step. Check whether the requested n minimizes |B − 1| among whole turns from 0.75n to 1.25n. Then check D < 0.10 at turn n. Each test needed six successes.

| Center separation | Spacing h | Correct nearest turn | Best turn was n | D < 0.10 | Range of D |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 48 | 1/2 | 8/8 | 8/8 | 8/8 | 0.012–0.019 |
| 48 | 1/3 | 3/8 | 3/8 | 8/8 | 0.022–0.039 |
| 40 | 1/2 | 0/8 | 0/8 | 0/8 | 0.136–0.234 |
| 40 | 1/3 | 0/8 | 0/8 | 0/8 | 0.152–0.260 |

At separation 48 and h = 1/3 only 91, 95 and 97 kept their requested index. For 97 the measured K₁ changed from 96.917 to 96.518 to 96.372 on successive grids. For 91 the values were 90.882, 90.579 and 90.471. **Both rounded results changed on the last refinement.** The continuous counts met the planned resolution test, which allows a difference of 0.25 turn. That tolerance cannot protect an integer decision near a half turn.

The untuned right rates 0.974 and 0.975 give reference indices 98 and 109 by rounding. Both were best on both main grids at separation 48, with D between 0.012 and 0.020. At 40 the best turns became 95 and 105 on the coarse grid, 95 and 104 on the finer one. All four missed the field threshold.

## A prime or its neighbor?

Define e = n |B − 1| at the requested turn. This estimates an absolute timing error in left turns. The gaps below are e at the composite minus e at the prime. A positive gap favors the prime. The adjusted column subtracts the same gap measured by combining two **isolated** launches at matching times.

| Prime, composite | Raw at 48 | Adjusted at 48 | Raw at 40 |
| --- | ---: | ---: | ---: |
| 97, 91 | +0.036, −0.064 | +0.208, +0.011 | −0.532, −0.632 |
| 101, 95 | +0.041, −0.059 | +0.223, +0.028 | −0.564, −0.645 |
| 109, 115 | +0.151, +0.163 | +0.093, +0.121 | +0.943, +0.953 |
| 113, 119 | +0.187, +0.203 | +0.159, +0.188 | +1.007, +1.019 |

Entries give h = 1/2 then 1/3. All adjusted gaps favored primes but **none reached the required 0.25**. With h = 1/4 the adjusted gap for 97 versus 91 reversed to −0.060. At separation 40 the smaller number won every time. These four pairs have equal mean indices across the two columns, yet their positions within the range differ. A smooth dependence on the rate can favor one column. This is a narrow test of deliberately selected indices.

## Do later beats stay on schedule?

We extended 91, 97, 109 and 115 through time 6,720 on the two main grids. Each grid had eight ordinary pairs, four quarter-turn offsets and two reversed right rotations. At every beat j from 2 through 8, the allowed time error was 0.10 T₁ and the allowed left count error was 0.25 turn. The table requires all seven comparisons in a run to pass.

| Forecast | Time passes | Count passes |
| --- | ---: | ---: |
| Repeat the first measured beat j times | 28/28 | 0/28 |
| Repeat the grid-corrected nominal beat j times | 19/28 | 0/28 |
| Use the jth beat of the corresponding isolated launches | 20/28 | 12/28 |

Repeating the first beat gave maximum errors per run of 0.022–0.069 T₁ and 1.95–7.86 turns. Only 18 of 196 individual count forecasts passed. The eight isolated comparisons also passed the repeated-first-beat time test and failed the count test. Even a single cloud's numerical rotation can change over time.

For example, at h = 1/3 and separation 48 the first beat for 97 arrived at 615.97. Beat eight arrived at 4,900.30, about 27.5 time units early relative to eight repeats. The left count was 767.885 instead of 772.145. At the requested turn 776, the right direction missed its start by 0.085 turn and D had grown from 0.025 to 0.389.

| At turn 8n, both grids combined | Angular miss in turns | D |
| --- | ---: | ---: |
| Separation 48, same starting direction | 0.040–0.129 | 0.185–0.577 |
| Separation 40, same starting direction | 0.264–0.481 | 1.091–1.466 |
| Separation 48, offsets ±π/2 | 0.010–0.023 | 0.099–0.142 |
| Separation 48, right rotation reversed | 0.010–0.022 | 0.050–0.105 |
| Matched isolated launches | 0.004–0.037 | 0.021–0.173 |

The offsets and reversals used 97 and 91. At h = 1/3 and separation 48 the first counts for 97 were 96.518 at zero offset, 97.280 and 97.276 at +π/2 and −π/2, and 97.287 with reversed rotation. The isolated result was 97.284. For opposite rotations B still compares the **magnitudes** of the advances. Their actual relative angle advances at about the sum of the rates.

**An exploratory correction.** After seeing the drift in the isolated controls, we kept their full later history and added j times the first measured difference between paired and isolated counts. This gave

```text
Kⱼ predicted = Kⱼ isolated + j (K₁ paired − K₁ isolated).
```

All 20 long pairs at 48 then passed the count threshold. All eight at 40 still failed. The isolated controls were at the launch points for 48 in both comparisons. This correction uses future isolated observations and needs a fresh test. Absorption, changing charge, profile adjustment and motion can all change the drift. Neither a common beat nor its approximate repeat establishes phase locking.

## Measurement checks and replay

All 85 launches passed the concentration and phase tests for their full duration. We recorded one upward crossing for each of the 344 requested beat readings, including the isolated comparisons and repeated measurements on the finest grid. The largest charge or discrete energy accounting error was below 10⁻¹¹.

For the eight paired and two isolated comparisons shared by three grids, the largest changes from h = 1/3 to 1/4 were 0.154 turn in K₁ and 0.0090 in D. Measuring every 0.1 time unit instead of every 1.2 at h = 1/4 changed K₁ by at most 0.00085 and D by at most 0.00363. Both tests passed. We interpolated unwrapped angles and powers. For the complex overlaps we removed the fast rotation exp(±it), interpolated, then put it back. The absolute measurement error can be appreciable compared with the smallest D.

Run `python run.py 88` to regenerate the tables with [beats.py](beats.py). Run `python experiments/88-beats/check.py --details` to score each case. The [checker](check.py) tests artificial rotations, reconstructs the recorded crossing and return interpolations, compares 8,940 phase readings with saved complex values, and checks the ledgers and forecasts.

* [trials.csv](trials.csv) gives settings, limits and isolated identifiers. Here `distance` is **half** the center separation, `offset` counts quarter turns, and codes 0 and −1 select the untuned rates.
* [history.csv](history.csv) records the two halves and center readings every 24 time units. The charge in the left half plus absorption plus signed transfer should stay constant. The right ledger subtracts transfer. Half-step energy plus damping work minus the discrete integration defect should also stay constant.
* [returns.csv](returns.csv) gives every whole left turn with common-time phase brackets, signed transfer and field overlap. Its `distance` is D.
* [beats.csv](beats.csv) gives beat brackets and the signed `requested_miss` = B − j at turn jn. Take the distance of that miss from the nearest integer for the angular error.
