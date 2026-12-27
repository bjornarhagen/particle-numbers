# 292 · Can a photograph show a prime?

**Yes, if we build the pattern and line up the camera.** Give the camera a lamp that lights when any measured spot exceeds brightness 1.5. With this pattern the lamp lights exactly for composite numbers from four up. It stays dark for every prime, including two. The [proof](PLAN.md#exact-response) covers all integers from two on.

Here is part of the [measured strip](strip.csv). Each symbol represents one decision after combining the spots. A filled circle means that the lamp lit.

    Input              2   4   7   9  11  13  15  17
    Prepared pattern   ○   ●   ○   ●   ○   ○   ●   ○
    First spot only    ○   ●   ○   ○   ○   ○   ○   ○
    Shifted camera     ○   ●   ●   ●   ●   ●   ●   ●
    Ordinary winding   ○   ○   ○   ○   ○   ○   ○   ○

## What goes into the picture?

For 13 take the integers −6 through 6. For each k draw a wave making k² clockwise turns. Add the arrows at each point with all their starting directions aligned, then divide their sum by √13. Brightness is the squared length of the result.

Block the start, where all the arrows agree. Look at the other 12 equally spaced points. All 12 have brightness one. Repeat with 15 waves, from −7 through 7, and 14 points. Now the first reading is still one, but some others exceed 1.5.

In general take the n integers in [−n/2,n/2). The pattern uses only n and a rule for squaring each label. At a measured point, many pairs of waves cancel. At an odd prime the cancellation leaves exactly the same brightness at every point the camera reads. At a composite some point keeps extra pairs that reinforce each other. These are [classical quadratic Gauss sums](https://arxiv.org/pdf/1304.5521#page=28).

## Can a moving wave do the same thing?

Start the free wave of [27](../27-revivals/) with equal amplitudes on the n consecutive modes k. Its spatial mean power is one. Each mode turns in time at rate k² cycles per period. The brightness at the origin traces the prepared picture over one period. Take n−1 exposures there at intervals of 1/n, skipping launch and the full return.

One image at the first tick can be deceptive. **Every odd length**, including nine and fifteen, has brightness one at all n evenly spaced sites at that instant. This follows from the same cancellation with an extra spatial phase. Looking at a single pure n-turn wave also gives brightness one everywhere, forever.

## What happens when the camera slips?

Measure displacement in units of 1/n² of the ring, or 1/n² of a period in the moving version. The shifted row above uses −1.

| Setting from 2 through 101 | False lights on 26 primes | Misses on 74 composites |
| --- | ---: | ---: |
| Aligned | 0 | 0 |
| Shift by −1/12 or +1/12 | 0 | 0 |
| Shift by −1/4 | 0 | 0 |
| Shift by −1/2 | 24 | 0 |
| Shift by −1 | 25 | 0 |
| First spot only | 0 | 49 |
| Keep at most five input modes | 23 | 0 |
| Average over the entire period | 25 | 1 |
| Ordinary winding | 0 | 74 |

The [aperture bound](PLAN.md#how-small-must-the-aperture-be) allows each exposure its own shape within ±1/(12n²), plus brightness error up to 1/8 per spot. It assumes exact waves and gain. The [displaced camera](PLAN.md#a-displacement-that-should-fool-the-camera) at −1/n² must eventually give a false light at every prime. One of the two end readings tends to two. For all eight primes from 67 through 101 its error from two was at most 0.213.

Blur and displacement can differ sharply. A centered uniform exposure of half-width 1/n² worked for all 30 inputs from 2 through 31. Moving a point detector to the early edge of that same window caused ten false lights. We have no general guarantee at that width. All predictions in the [plan](PLAN.md#tests-and-rejection) passed, including those for the failed controls.

## What does one glance cost?

* The static picture adds n arrows per point. The highest frequency is ⌊n/2⌋² cycles around the ring. Equal frequencies combine, so only ⌊n/2⌋+1 distinct waves are needed if their amplitudes are adjusted. The mean brightness of this picture is 2−1/n at odd n and 2−2/n at even n. Keep the stated gain.
* A single exposure uses n−1 accurately placed detectors. One detector in the moving version needs n−1 timed exposures over almost a full cycle. The origin must be aligned with the launch. Peak brightness can reach n. A detector that clips above the threshold can still give the binary decision.
* Either version combines n−1 comparisons. A viewer sees one bit only after this work. The direct simulation takes n(n−1) wave contributions for the ideal setting. Given n on paper, ordinary trial division needs at most ⌊√n⌋−1 remainder checks. The construction shows a visual signal with no demonstrated computational advantage. We tested the equations and detector, with no human subjects or hardware.

Run `python run.py 292` to repeat the experiment. In [strip.csv](strip.csv), 1 means lit in each observation column. `early12` means −1/12 in the units above. `box12` and `box1` give rectangular half-widths 1/12 and 1, with blanks outside the test range. [shutters.csv](shutters.csv) lists errors and the largest prime and smallest composite peak per setting. `edge_error` is the maximum deviation from two in the planned endpoint test. At n = 4 the full-cycle mean equals 1.5 exactly, which leaves the lamp off.

The [driver](chords.py) adds spatial waves and integrates pairs analytically. Run `python -B experiments/292-chords/check.py --details` to check the results independently by evolving the modes, sampling the full cycle and integrating each finite exposure by Simpson's rule.
