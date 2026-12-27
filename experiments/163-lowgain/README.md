# 163 · How damping can forbid a turn

The static cost of a zero on the length 8π ring is above .939. With damping 1/2 and field initially 1, a stronger obstruction comes from the dynamics. **No initial velocity with energy at most 1.12 can produce a zero.** This statement applies to arbitrary smooth complex velocities in the continuum equation.

It also gives a low-gain obstruction for the finely divided binary launch of [160](../160-binary/). The full binary launch can have much higher energy than 1.12. The extra energy initially oscillates on very small scales. Its effect on the field stays small for long enough that damping can dissipate it.

## Where the improvement comes from

Starting from a uniform field, reaching zero requires displacement. Accumulating that displacement requires kinetic energy, and damping continually removes energy at a rate proportional to the kinetic contribution. A separate argument rules out keeping most of the energy in the spatial profile while delaying the displacement.

For w = U−1 the [weighted identity](PLAN.md#a-bound-from-dissipation-before-a-zero) uses

    Z = ⟨w,U_t⟩ + γ‖w‖²/2,
    E = ‖U_t‖² − Z′/2 + ∫ (1−|U|²)|w|²/4.

Integrating against a linear weight that falls from 1 to 0 in time T gives

    E(T) ≤ E(0) / (1 + γT/(2(1+T²/24))).

At T = .9, starting below or at 1.12 puts the energy below .921. As long as the energy remains above .921, too little can have been dissipated to move any point by .96. To get this pointwise conclusion one bounds the mean square displacement and the spatial derivative together, integrating the variation of |w|² along both arcs between a minimum and a maximum. Once the energy falls below .921, even reaching radius .01 costs too much by the [radial bound](../156-persist/PLAN.md#a-radial-barrier-on-the-shorter-ring). So the field stays away from zero throughout.

## From smooth data to binary pulses

Use N blocks on the ring, with N divisible by nine. Mark exactly 2N/9 blocks and allow no two marked blocks to touch. Every block consists of M slots with the same bit b. Each occupied slot uses the quintic pulse of 160. The actual initial velocity is

    i G (b × pulse − 1/9).

Here **G is the raw multiplier**. The root mean square velocity is G √(466/6237). The original normalization of 133 takes the root mean square to be 2.235. This distinction is especially important for the gain comparisons.

As a smooth comparison, first average the block indicators over each interval of two block widths, then smooth over one more block width on each side. Write R for the number of successive occupied-block gaps longer than two. The comparison energy at launch is at most

    π G² (5/81 − R/(12N)).

The first term comes from limiting the local occupied fraction to 1/2. The correction accounts for the linear ramps at the ends of runs in that moving average. The last smoothing step only reduces its mean square. For the most concentrated admissible arrangement, R = 1, the first average has just two ramps. The last smoothing can change values only within one block width of these ramps. It loses at most another 6/(4N) in mean square since the values are at most 1/2. Thus the leading term is sharp for this initial comparison as N increases.

To transfer the bound we compare the waves through time 32. The primitive of the initial velocity difference stays bounded by 240/N, regardless of M. The [characteristic estimate](PLAN.md#transfer-uniformly-to-the-pulse-launch) then keeps the two fields close on that whole interval. The fast part of their derivative difference has amplitude reduced by exp(−8) at time 32. Even allowing its worst possible contribution, the actual binary energy at that time is below .964² < .939. This excludes later zeros.

The calculation uses **N ≥ 2²²⁴** and 0 ≤ G ≤ 3 with the comparison energy bound below or at 1.12, using 22/7 for π. The block limit is extremely conservative. It gives a uniform theorem for every placement and every M under the stated conditions. It does not certify any of the small enumerated masks.

## Which gains are covered?

The table gives upper bounds on the comparison energy, rounded up. The uniform column ignores the run correction. The last column uses R = 2N/9, meaning every gap is at least three blocks.

| Raw G | All non-touching arrangements | All gaps ≥ 3 |
|---:|---:|---:|
| 2.2 | .93898 | .65729 |
| 2.201 | .93984 | .65789 |
| 2.235 | .96910 | .67837 |
| 2.4 | 1.11747 | .78223 |
| 2.41 | 1.12680 | .78876 |
| 2.8 | 1.52099 | 1.06470 |
| 2.9 | 1.63157 | 1.14210 |

The static estimate alone passes for 2.2 and misses at 2.201 in the uniform column. Dissipation extends the guarantee through 2.4. Dispersion of the marks extends it through 2.8. The higher rows test the **limits of the bound** and do not establish a transition. Using 2.2 or 2.235 as a root mean square instead exceeds both comparison budgets, even in the dispersed column.

The count by runs agreed with the [gap formula](PLAN.md#tests-and-possible-failures) for all 71,082 admissible labeled masks on 9, 18 and 27 blocks. In the three controls with all marks contiguous, the two-block moving average reached one and its energy exceeded 1.12 at G = 2.2. The no-touching assumption matters to the proof.

Use `python run.py 163` to regenerate the [rational checks](bounds.csv), [gain tests](gains.csv) and [mask counts](masks.csv). Run `python experiments/163-lowgain/check.py --details` for the independent arithmetic and gap enumeration.
