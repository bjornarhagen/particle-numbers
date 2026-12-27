# 98 · The wave can mix two harmonics into one reading

**The predicted cubic response passed on all 11 ring sizes.** On 17 slots a single measurement identified 5,952 of 7,710 patterns with our ideal lookup table. Combining four launches identified all 7,710 on both grids. The advantage vanished with a fixed budget of 48 detector bits. Splitting those bits equally among the four readings gave **zero** correct labels with the same decoder.

This tests a particular measurement on a prepared wave. We supply a global filter that preserves two harmonics and selects a direction. Nonlinear evolution converts their relative phase into a spatial mean. The initial pattern is binary. The measured response is continuous.

## What generates the signal?

Use all 16,576 nonconstant binary rings of size 7 through 17 up to rotation. Count mirror images separately when they differ by more than a rotation. On a ring of length 2π, write F₁ and F₂ for the first two mask Fourier coefficients, normalized by the number of slots. For harmonic j the finite sampling of each slot contributes a known factor Pⱼ. We apply the directional multiplier 1/(1+ij), keeping only j = 1, 2 and their conjugates. This is a deliberate choice of launch velocity. It requires access to the entire mask.

The field starts real and uniform with an imaginary initial velocity scaled by ε. In the [72 wave equation](../72-slips/) the imaginary response first oscillates with zero mean. Two copies of harmonic 1 and the conjugate of harmonic 2 can combine to make frequency zero. There are two paths. The cubic term in the imaginary field contributes directly. A quadratic change in the real field also feeds back into the imaginary field. At the specified observation time the two effects partially cancel.

    B = F₁² conjugate(F₂)
    T = (2 Re B + Im B)/10
    M = spatial mean of Im(u) ≈ ε³ G P₁² P₂ T
    R = M / (ε³ G P₁² P₂).

We calculated the gain G from the discrete equations before running the masks. At time 2 the continuum calculation gives −.773929 with both paths and −1.255748 with only the direct term. The full discrete gains differed from the continuum by at most .001605 on 16 cells per slot and .000401 on 32. The [plan](PLAN.md) derives the calibration and the [checker](check.py) independently recomputes it by mode convolution and time integration.

### Exact separation and practical recovery

For a known prime size in this study, T distinguishes all nonconstant masks up to rotation by the argument of [97](../97-bispectrum/). The directional projection uses different weights here. The [finite-grid proof](PLAN.md#exact-prediction-for-the-finite-grid) shows the gain is nonzero at each fixed step after the first. In exact arithmetic, M at that step is a polynomial in ε. Two distinct rotation classes have different cubic coefficients, so their polynomials can agree at only finitely many strengths. There are finitely many pairs.

Thus all but finitely many strengths separate the exact outputs on a fixed prime grid and tick. This supplies no minimum spacing for a given strength. Our decoder estimates T from the measured field and looks for the nearest **ideal** T value. Bias in that estimate can give the wrong answer even when two raw measurements differ.

## Mechanism checks

The table gives the largest absolute difference between R and T across all masks and both grids.

| Observation time | ε = .5 | ε = .25 | ε = .125 | ε = .0625 |
| ---: | ---: | ---: | ---: | ---: |
| .25 | 2.80 × 10⁻⁸ | 7.00 × 10⁻⁹ | 1.76 × 10⁻⁹ | 4.69 × 10⁻¹⁰ |
| 1 | 5.42 × 10⁻⁶ | 1.36 × 10⁻⁶ | 3.39 × 10⁻⁷ | 8.49 × 10⁻⁸ |
| 2 | 3.73 × 10⁻⁵ | 9.43 × 10⁻⁶ | 2.36 × 10⁻⁶ | 5.91 × 10⁻⁷ |

At time 2 the .125 error stayed below 10⁻⁵ for each size and grid. Each of the two planned halvings reduced the worst error to at most .254 of its previous value, below the .35 limit. Using only the direct term increased the .125 error at least 370-fold. Using the short-time approximation −3t⁵/10 increased it at least 885-fold.

At 16 cells per slot and ε = .25, 7,423 pairs were distinct under reflection. The directional preparation separated 7,285 of them at time .25 and 7,287 at times 1 and 2 using an absolute threshold of 10⁻¹² in M. At time 2 it separated all 3,600 distinct mirror pairs on 17 slots.

| Control | Largest residual in M over the three times | Result at 10⁻¹² |
| --- | ---: | --- |
| Reflected masks with raw velocities | 2.53 × 10⁻¹⁹ | Tie |
| Reflected masks with equal powers and an even filter | 7.30 × 10⁻¹⁶ | Tie |
| Reversed filter vs forward filter on the reflection | 6.84 × 10⁻¹⁶ | Match |
| Linear evolution, absolute mean | 6.62 × 10⁻¹⁶ | Zero within tolerance |
| Specified composite pairs, all strengths and grids | 1.79 × 10⁻¹⁵ | Tie |

For the composite examples on 9 and 15 slots, the polygon marks cancel in the first two harmonics. Choosing canonical representatives can translate the prepared wave. The measured mean is translation invariant. In the even composite examples the absent second harmonic gives sign reversal under half a turn. The largest absolute mean there was 1.33 × 10⁻¹⁵.

## Identification with unrestricted detector precision

Use time 2 and the stored floating-point means. The table counts correct unique nearest labels. Each entry agrees across both grids. For two launches extrapolate R linearly in ε² to zero using .125 and .0625. For three add .25 and use a quadratic. For four add .5 and use a cubic.

| Slots | Patterns | Smallest ideal gap | One at .125 | One at .0625 | Two | Three | Four |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 7 | 18 | 1.98 × 10⁻⁵ | 18 | 18 | 18 | 18 | 18 |
| 11 | 186 | 8.69 × 10⁻⁸ | 182 | 186 | 186 | 186 | 186 |
| 13 | 630 | 1.72 × 10⁻⁹ | 622 | 628 | 630 | 630 | 630 |
| 17 | 7,710 | 1.97 × 10⁻¹¹ | 5,952 | 7,172 | 7,710 | 7,710 | 7,710 |

The stricter test requires the worst absolute error to be smaller than half the smallest ideal gap. The main single launch passed only at 7. Two launches passed through 13. Three and four passed at every tested prime. At 17 the four-launch errors were at most 1.63 × 10⁻¹² and 4.56 × 10⁻¹² on the two grids, below the half-gap of 9.84 × 10⁻¹². Two launches got the labels right there even with a worst error of 4.55 × 10⁻¹⁰.

Two additional challenges matter for calibration.

* At .125 plain summation gave the same label scores as compensated summation. Using the continuum gain with the **sampled** P factors gave 5,202 and 6,636 correct on 17 slots. A change in calibration can help on one grid and hurt on another.
* At 16 cells per slot and .25 we admitted .001 times the filtered third harmonic, retaining the two-mode decoder. The correct counts changed from 18 to 18, 178 to 178, 582 to 554 and 3,444 to 2,968 at sizes 7, 11, 13 and 17. The leak acts on the mask-dependent third coefficient.

## The cost of reading a small signal

We quantized each raw M on [−1/1024,1/1024) before dividing by ε³ or extrapolating. No reading in the detector tests was out of range. At 17 slots, four launches needed at least 40 bits **per reading** among tested depths for all labels to be correct. Adding the worst observed unquantized bias to the rounding bound in the plan cleared half the minimum gap at 40 bits on the coarser grid and 44 on the finer. At 7, 11 and 13 slots the corresponding four-launch bounds passed at 20, 28 and 36 bits per reading on both grids. These margins use measured numerical bias in this finite study.

At equal **total** detector bits the comparison on 17 slots changes. Each cell lists the correct labels out of 7,710 on 16 and 32 cells per slot.

| Total bits | One launch at .125 | Two launches | Four launches |
| ---: | ---: | ---: | ---: |
| 32 | 5,950 / 5,952 | 6 / 6 | 2 / 2 |
| 48 | 5,952 / 5,952 | 1,732 / 1,764 | 0 / 0 |

At 12 bits per reading the smallest launch on 17 slots occupies just two bins. Dividing by ε³ and using signed extrapolation weights amplifies this rounding. As a check after scoring, the four quantized readings together still produced 544 and 552 distinct vectors on the two grids. The 48-bit single readings occupied 7,710 distinct bins on each grid. The zero score describes the fixed extrapolation and lookup. A separate table of measured outputs could retain more information.

Initial kinetic energy scales as ε² for the same input and grid. Relative to one .125 launch, two, three and four launches use 1.25, 5.25 and 21.25 times the energy. Equal detector budgets leave energy, repeated preparation and the lookup table outside the comparison. No external detector noise was added.

## Reproduce the checks

Run `python run.py 98` for the [calibrations](gains.csv), [field measurements](fields.csv) and [scores](scores.csv), or `python -B experiments/98-mean/check.py --details` to verify them. There were 215,488 launches with three observation times each and 764 decoder and detector settings. The maximum half-step energy accounting error was below 8.21 × 10⁻¹⁴ and peak absolute charge below 4.06 × 10⁻¹⁴. The tests concern a chosen mean sensor and calibrated launch family. They give no rule for predicting the final integer winding.
