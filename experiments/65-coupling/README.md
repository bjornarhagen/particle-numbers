# 65 · Do two nearby clouds keep separate breathing clocks?

**Each cloud responded to a push on its neighbor. The near 3:2 pair showed no special advantage over a detuned pair.** The clouds stayed separate throughout the test, with a small current that changed direction. We could not determine whether their breathing phases locked.

In [63](../63-partials/) two **isolated** profiles at w = 0.984 and 0.978 had predicted breathing frequencies close to a musical fifth. We released both clouds together at rest, starting 48 units apart. The lower-frequency cloud starts on the left. For comparison we replaced the right cloud by one at w = 0.980, farther from a fifth. We also reversed the starting direction of the right field in a separate test, keeping both rotations positive.

## How much crossed the midplane?

We predicted that at least 1% of the smaller charge would cross before the two clouds lost their separate peaks. **That prediction failed.** Even at its largest excursion, the net charge transfer in the primary pair was only about 0.16%. Across all paired runs the peak power in each half stayed above 0.076, the midpoint layers stayed below 0.016% of the weaker peak and the centroids stayed more than 23.6 units from the midplane.

Positive values mean a net flow to the right since launch. For each of four push combinations we subtracted the corresponding two single-cloud transfers. The table gives the largest absolute value of the signed mean, its time and the energy transfer at that same time. The charge target was about 0.69.

| Right w | Starting angle | Grid | Peak net charge | Time | Net energy then | Final net charge |
| ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 0.978 | 0 | Main | +0.1079 | 3,588 | +0.1053 | +0.0071 |
| 0.978 | 0 | Wide | +0.1079 | 3,620 | +0.1053 | +0.0132 |
| 0.978 | 0 | Fine | +0.1110 | 2,548 | +0.1087 | +0.0042 |
| 0.978 | π | Main | −0.1099 | 2,720 | −0.1073 | −0.0688 |
| 0.980 | 0 | Main | +0.1879 | 3,696 | +0.1836 | +0.1198 |

The four individual readings at the main pair's maximum ranged from +0.1076 to +0.1083. The detuned control transferred more. Changing the starting angle reversed the sign. The net value can drop again as current reverses. It does not measure the total traffic in both directions or the energy in a particular breathing mode.

**A competing explanation from the rotation rates.** After seeing these results we checked a prediction for overlapping tails that keep rotating at their isolated rates. The interference term in the current is proportional to the sine of their phase difference. With initial angle zero or π the first extremum of the integrated current should occur at half a relative turn. This gives time 521 for the primary pair on the main grid. The first large extremum was at 500, or 528 with the direction reversed. The detuned comparison gave 782 predicted and 760 observed. This approximate agreement leaves carrier interference as a plausible contributor. The isolated subtraction removes each cloud’s own flux but leaves interference between them.

## Did the pushes stay local?

We measured the root mean square distance from each cloud's own centroid with |v|⁴ weights. On each side we pushed the phase inward or outward. Averaging the resulting widths with the sign of the left push isolates the response to that push. Weighting with the right sign or the product of both signs gives the neighboring or mixed response for the left cloud. Exchange the roles for the right cloud.

Compare these signals with the half-difference of the two corresponding single-cloud widths, with no fit or time shift. Each entry is a percentage of the isolated root mean square response over times 800 to 4,000, excluding the final sample. **Own error** measures the difference between the response to the cloud's own push and that isolated signal. **Neighbor** measures the response to the other push.

| Pair | Left own error | Left neighbor | Right own error | Right neighbor |
| --- | ---: | ---: | ---: | ---: |
| Near fifth, main | 23% | 24% | 92% | 56% |
| Near fifth, wide | 27% | 24% | 96% | 73% |
| Near fifth, fine | 24% | 23% | 91% | 54% |
| Near fifth, π | 10% | 24% | 39% | 59% |
| Detuned | 45% | 33% | 103% | 58% |

The mixed signal stayed below 0.15% in every case. The [independence test](PLAN.md) required all three measures to stay within 25% on both sides. The right side failed on all three primary grids. Charge inside a fixed radius-12 ball around the right launch point gave a similar neighboring response of 57–75%.

Those percentages compare **small changes**. The right cloud’s width was about 4.4. In the three primary boxes the neighboring push changed it by only 0.00022–0.00027 RMS. Even the isolated response varied with box size. The calculated decay length of the weak upper sideband at 0.978 is about 103 in [37](../37-spectrum/), beyond our walls. This limits the interpretation of both the paired and isolated clocks.

## Why a phase-locking verdict is out of reach

Let σₗ and σᵣ be the angular breathing frequencies. The phase 3θₗ − 2θᵣ would take 2π/|3σₗ − 2σᵣ| to drift one full turn without interaction. Using the main-grid rates of 37 gives **427,852 time units** for the near fifth and 1,411 for the detuned pair. We observed only 4,000. Even perfectly independent near-fifth clocks would drift by just 2.69° during the 3,200-unit analysis window.

The fit also failed its own accuracy check. In each 1,600-unit segment we allowed an offset, a trend, breathing at the predicted rate and interference at the difference of the two rotation rates. Each segment contains only about 3.7 slow breaths and 1.5 relative rotations for the primary pair. On the main grid the isolated right cloud alone had residuals of 60% and 66% of its RMS response, beyond the 30% limit. Neither side qualified on both segments in any setting, including the detuned pair. We leave phase pulling and locking unresolved.

## Reproduce

Run `python run.py 65` for [34 launches](starts.csv) and [34,034 readings](history.csv). The [driver](coupling.py) combines the profiles of [16](../16-profiles/) and initializes both time layers from the coupled acceleration. The cylindrical equations, imposed axial symmetry and damping profile come from [57](../57-rotations/). The plan lists dimensions and push amplitudes. Initial half charges agreed with isolated controls within 0.085%. The two clouds' tails overlap at launch.

The [flux calculation](flux.cpp) splits the central gradient bond equally between halves. In each step it sums the left-minus-right field jump dotted with the sum of the two endpoints’ changes from previous to next layer, weighted by cell volume divided by 4h². A separate one-step check verifies the split energy identity. Charge and energy accounting closed within 5.1 × 10⁻¹¹ in the saved tables. The largest relative drift of centered physical energy plus damping work was 4.45 × 10⁻⁶.

Run `python experiments/65-coupling/check.py --details` to [repeat the checks](check.py), including the timing comparison. The offset column is in half turns. A zero profile parameter marks an empty launch side. Width and centroid use the undamped region of each half. Fixed-ball charge uses the adjacent layers as in 57.
