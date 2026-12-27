# 361 · Count turns in two disks of one photograph

**One view down the axis gives the number of turns.**
Add up the light inside two circles, one twice the
radius of the other. A ratio near 4 means zero turns,
near 16 means one, near 64 means two, and so on.
Clockwise and counterclockwise give the same picture.

The catch is how little light gets through near the
axis. In our three-turn example, even a trillion
photons across the whole picture give less than a
**0.05% chance** of seeing one in the larger disk.

## How to take the reading

Look straight down the known axis. At each point in
the picture the camera adds up intensity through the
whole cloud. This needs no height information. In
[357](../357-bright/) the camera had to take a square
root at each height first.

We use smooth steady waves of [04](../04-core/)
rotating at one frequency. The brightness must be
the same all the way around each horizontal circle
and positive off the axis. The wave has finite mass
and gradient energy. The [full assumptions](PLAN.md#prediction-and-assumptions)
include a known bound K on the size of the coefficient
F in the spatial wave equation ΔV + F V = 0. This
bound must hold throughout space.

1. Pick a radius R small enough that K R² ≤ 1/4.
2. Measure the total light in the disks of radii
   R/2 and R, both centered on the axis. Include
   the inner disk in the larger total.
3. Divide the larger disk's reading by the smaller
   disk's reading. Round the base-four logarithm of
   the ratio to the nearest integer and subtract one.

The rule allows **10% relative error in either
direction on each total**. A common gain cancels.

With l turns, the brightness near the axis grows
like radius to the power 2l. Doubling the radius
gives a factor of about 4^l in brightness and four
in area. That explains the extra one in the logarithm.
The [proof](PLAN.md#compare-the-disk-totals) controls
the error after adding up all heights. Even with
the reading errors the ratio stays strictly between
half and twice the expected power of four.

## How much light reaches the camera?

We used the [exact profiles from 357](../357-bright/PLAN.md#exact-profiles-for-testing-both-methods)
with K = 3 and radii 1/8 and 1/4. They solve the
rotating field's equation with a prescribed background.
We did not require the background to solve its own
equation. All 16 turn counts passed the reading test.

For a separate test, suppose photons land independently
according to the image brightness. Use perfect positions
and count each photon in every disk it falls in.

| Turns | Fraction of all light in the inner disk | Photons across the image for at least 99% success |
| ---: | ---: | ---: |
| 0 | 1.53 × 10⁻⁵ | 1.31 × 10⁹ |
| 1 | 6.98 × 10⁻¹⁰ | 2.86 × 10¹³ |
| 2 | 3.55 × 10⁻¹⁴ | 5.63 × 10¹⁷ |
| 3 | 1.90 × 10⁻¹⁸ | 1.05 × 10²² |
| 15 | 2.59 × 10⁻⁶⁹ | 7.71 × 10⁷² |

The figures are rounded. The [exact budgets](signals.csv)
are sufficient and can be conservative. We chose
enough photons to expect at least 20,000 in the
inner disk. A [variance bound](PLAN.md#centered-apertures-and-a-photon-budget)
then limits the chance of either total missing the
10% allowance to at most 1% in all.

At a fixed exposure of a trillion photons, the
chance of even one hit in the **outer** disk is
at most the expected number there. That upper
bound was below 1% for every profile with three
or more turns.

## How close must the center be?

With these radii, K ≤ 3 and at most 15 turns,
the rule still works if the image moves by up
to 1/1024, including the 10% reading errors.
That is 1/128 of the inner radius. The same
guarantee covers blur if each bit of light moves
at most that far. This [bound](PLAN.md#additional-errors-in-the-image)
holds for every wave under the stated assumptions.

Now move both centers by a quarter of the inner
radius and use perfect readings. The smaller disk
picks up light from farther out, where the cloud
can be much brighter. The ratio drops. At four
turns it was still above 53% of the expected
power of four. At five it was below 43%, past
the halfway cutoff. The [displaced disks](offsets.csv)
gave the correct count from zero through four and
too few turns from five through fifteen.

## Reproduce

Run from the project root. The first command
rebuilds the tables separately. The second
checks the saved originals.

```sh
python run.py 361
python -B experiments/361-disks/check.py --details
```

The driver writes [signals.csv](signals.csv) and
[offsets.csv](offsets.csv). Both store ratios divided
by the expected power of four. The checker can run
alone on the saved files. It uses binomial sums for
centered disks and a separate angular expansion for
shifted disks. Both calculations used exact fractions.
Every field agreed in both 16-row tables. All
[forecasts](PLAN.md#exact-challenges-before-scoring) passed.
