# 110 · One neighboring group changes the winding

**Moving the same groups of pulses closer together turned a tie into a one-turn difference.** Seven-slot counts stayed fixed. A calculation on two neighboring groups reproduced the entire signed history of the wave that gained the turn, including seven changes of winding.

The harder [planned test](PLAN.md#decisions) changed strength or damping after preparing the predictions. The adjacent-group rule got **43 of 96** spacing effects right. Always predicting zero got 42. Only 50 comparisons agreed across grids. Of eight stable nonzero effects the rule predicted five. This missed both the minimum of twelve nonzero cases and the required five-point gain. We can explain a change in this family much more reliably when we know the launch parameters.

## A four-mark witness

Use setting 1. The pulse is even, the slot width is 4, strength is 1.2 and damping is .06. Choose the tap positions 0, 3 and 6 within each group. An isolated group of this type has reflection symmetry up to translation, so it cannot wind. Both patterns use eight groups on a 160-slot ring. They have the same number of marks and the same count at every pair of offsets. The [plan](PLAN.md#build-two-pairs) gives their construction.

| Group spacing | X at time 320 | Y at time 320 | Difference |
| --- | ---: | ---: | ---: |
| Always 20 | 0 | 0 | 0 |
| Alternating 13 and 27 | 0 | +1 | −1 |

These are [runs 1072–1087](trials.csv). Every grid gave these results. They also held at strength 1.22 alone and at damping .064 alone, settings 17 and 33.

Look at [mask 70](masks.csv), the alternating Y pattern. Two of its groups have marks at **40, 46, 53 and 56**. Move that set to start at zero and it becomes 0, 6, 13, 16. The reference experiment with just those four marks on 112 slots is a translation of mask 56. At all three settings its winding matched the target at every middle-grid tick through time 120. All seven other adjacent contributions on this target stayed at zero. On the original setting the changes were

| Time | 20.15 | 20.60 | 20.85 | 21.60 | 22.45 | 22.50 | 22.65 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Winding after change | 1 | 0 | 1 | 0 | 1 | 2 | 1 |

The first change at 20.15 is well after the 9.6 time units of guaranteed single-group behavior. The last change at 22.65 is inside the 52.8 units of guaranteed two-group behavior. The attribution concerns the net signed count. There can be further positive and negative events that cancel.

## How the spacing test works

Use four cells of 40 slots each. In every cell shift the second group seven slots to the left, from offset 20 to 13. This changes the two successive gaps from 20,20 to 13,27. The density, energy, mean velocity and pulse shape stay fixed. The groups remain far enough apart that no seven-slot word sees two groups. The seven-word histogram of **each** pattern is unchanged. The counts of longer words can change. The X and Y launches at each spacing have matching Fourier powers. We do not require equal powers across spacings.

For each pattern the one-group prediction U adds the winding from eight separate groups. The adjacent prediction V adds all eight responses from pairs of neighbors and subtracts U to avoid counting an isolated contribution twice. A local response that sees two groups is counted just once. The [stencil calculation](PLAN.md#what-times-does-locality-guarantee) gives two exact times at the matching resolution and launch parameters.

| Width | Single, uniform | Single, alternating | Adjacent, both |
| ---: | ---: | ---: | ---: |
| 4 | 20.8 | 9.6 | 52.8 |
| 8 | 41.6 | 19.2 | 105.6 |

Every protected tick passed. All middle-grid target and reference events ended by 52.45 at width 4 and 59.5 at width 8. Thus **the adjacent interval covered every observed middle-grid event**. Replaying at the exact parameters gave every middle-grid endpoint, including those with grid disagreement. Simply holding the actual winding at the end of that interval worked just as well. Nine trajectories at other resolutions had events after 52.8 at width 4.

Each mask contains two copies of each of its four labels. U therefore always gives an even integer and has no way to predict a spacing effect. On the even pulse, the isolated Y groups all gave zero. With taps 0,2,6 the X prediction was nonzero at ten of the 24 even settings. At 0,4,6 it always had the reverse sign. The entire histories reversed. At 0,3,6 the isolated X prediction always vanished. These symmetries do not constrain the full neighboring groups the same way.

## Where the forecast failed

Let C be the X minus Y difference at alternating spacing minus that difference at uniform spacing. A stable comparison needs all four endpoint integers to agree across the four grids. These denominators include missed comparisons. The column for nonzero effects counts exact hits among stable nonzero cases.

| Test | Stable / total | Always zero | Hold at single limit | V from original parameters | Nonzero hits | Hold at adjacent limit |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Original settings | 28 / 48 | 22 | 18 | 28 | 6 / 6 | 28 |
| Strength +.02 | 19 / 48 | 15 | 13 | 18 | 3 / 4 | 19 |
| Damping +.004 | 31 / 48 | 27 | 20 | 25 | 2 / 4 | 31 |
| Changes together as a sample | 50 / 96 | 42 | 33 | 43 | 5 / 8 | 50 |

The six original nonzero effects also fell below twelve. Five were odd. All eight changed-setting effects were odd. Compared with zero, transfer corrected five and spoiled four. Compared with the actual single-group-limit readings, transfer corrected 13 of 17 changed values and spoiled three. Compared with the later adjacent limit it spoiled seven, with none left to correct. Five errors were too high and two too low. Reusing the actual original middle-grid endpoints also got 43 of 96. Requiring stable original endpoints cuts that to 41 because eight stable new comparisons had unstable original cases.

Setting 38 shows the sign error. For taps 0,2,6, width 4 and the septic pulse, the prediction at damping .06 was +1. The target at .064 gave −1 on all four grids. The original comparison was itself unstable. At the changed parameters the diagnostic replay with adjacent pairs got −1. This helps locate the error in parameter transfer.

| Changed-setting selection | Stable / total | Correct C | Stable nonzero hits |
| --- | ---: | ---: | ---: |
| Width 4 | 21 / 48 | 16 | 3 / 5 |
| Width 8 | 29 / 48 | 27 | 2 / 3 |
| Even pulse | 30 / 48 | 28 | 4 / 5 |
| Septic pulse | 20 / 48 | 15 | 1 / 3 |
| Middle tap 2 | 16 / 32 | 13 | 2 / 5 |
| Middle tap 3 | 19 / 32 | 17 | 3 / 3 |
| Middle tap 4 | 15 / 32 | 13 | 0 / 0 |

### The individual X,Y pairs

Each entry for a forecast gives both integers correct / signed difference correct. Pair stability here only requires agreement at the specified spacing. The last column gives the number of stable odd differences that V got right. U missed all odd differences.

| Conditions and spacing | Stable / total | U | V | U replayed at exact settings | V at exact settings | Odd hits by V |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Original, uniform | 34 / 48 | 30 / 30 | 34 / 34 | 30 / 30 | 34 / 34 | 3 / 3 |
| Original, alternating | 29 / 48 | 22 / 22 | 29 / 29 | 22 / 22 | 29 / 29 | 7 / 7 |
| Changed, uniform | 56 / 96 | 36 / 38 | 38 / 42 | 53 / 53 | 56 / 56 | 2 / 2 |
| Changed, alternating | 50 / 96 | 29 / 30 | 31 / 32 | 42 / 42 | 50 / 50 | 3 / 8 |

On stable changed pairs, V got 87 of 112 individual integers correct at uniform spacing and 76 of 100 at alternating spacing. For differences it corrected four of five changes from the first limit and spoiled thirteen at uniform spacing. At alternating spacing it corrected four of sixteen and spoiled six. The respective counts of errors too low / too high were 8 / 6 and 8 / 10. Each spacing had one reversal of sign.

At the exact parameters a one-group prediction first departed from a stable pair's difference as early as 33.05 with uniform spacing and 17.8 with alternating spacing. Using the original parameters for the changed targets, V first diverged as early as 11.4 for both spacings. Among stable changed pairs there was a mismatch at some tick through 120 on 36 uniform and 38 alternating differences. The first error was negative in 16 and 20 respectively. The replay at the actual new parameters removed these differences. Timing is more sensitive to the parameter changes than the endpoint scores suggest.

## Evidence and reproduction

All 3,024 reference and 2,304 target trajectories passed individual checks. Grid disagreement accounts for the stability exclusions. Both diagonals agreed on signed changes. Unsigned counts differed on 908 reference and 841 target trajectories. No ambiguous patch was recorded. The maximum energy accounting error was below 5.41 × 10⁻⁹, charge excess below 1.09 × 10⁻¹⁰, and relative launch power mismatch below 7.49 × 10⁻¹⁶. The smallest late target chord exceeded .930. One sample per slot passed the terminal half-plane test in every target and reconstructed the correct winding. Verification of that margin used the full field.

Run `python run.py 110` to reproduce and `python -B experiments/110-motifs/check.py --details` to audit the saved evidence, including the tick and direction of each first mismatch. [masks.csv](masks.csv) lists the reference IDs in every sum. [forecasts.csv](forecasts.csv) records both rules before the targets. [trials.csv](trials.csv) lists the original references, then targets, then diagnostic references. [changes.csv](changes.csv) packs the tick and positive and negative counts on both diagonals. [snapshot.csv](snapshot.csv) records terminal phases in units of 10⁻⁸ radians.
