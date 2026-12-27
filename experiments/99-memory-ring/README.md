# 99 · A memory can lose a distinction as it grows

**On 16 slots, ten steps of a simple memory at retention 1/e recovered every distinction available from counting triples. A full lap lost four of them.** One reflected pair below separates at ten steps and ties at sixteen for every retention fraction between zero and one. This stronger result concerns that pair.

On **19 slots**, the same rule with retention 1/e distinguished all 27,594 nonconstant binary patterns up to rotation after twelve steps. With eleven steps, six pairs still tied. The twelve positions match the shortest arc that can work using triples, [as derived in 97](../97-bispectrum/). This is an exact result for those inputs. At finite precision the picture changes.

## The rule

Each slot i has a fixed input xᵢ, either zero or one, and a memory yᵢ that starts at zero. Update all slots at once. The neighbor of slot zero is the last slot. Choose a retention fraction r between zero and one.

    yᵢ(t+1) = xᵢ + r yᵢ₋₁(t)
    Uₜ = 1 + r + … + r^(t−1)
    zᵢ(t) = yᵢ(t) / Uₜ
    Pₜ(r) = Σᵢ yᵢ(t)³
    reading = mean(z³) = Pₜ(r) / (n Uₜ³)

The normalization gives a full row of ones a reading of one. After t steps each slot has heard from t consecutive positions, including itself. After n steps it has heard from the whole ring. Every complete lap after that gives exactly the same normalized values because repeating the inputs multiplies the numerator and denominator of z by the same geometric sum.

We supply the direction, retention, clock and final averaging. A rotation preserves the reading. A reflection can change it. This is a memory for a fixed input. The number of steps is known to the observer.

## A pair to check by hand

On 16 slots mark either **A = {0, 1, 4, 5, 6, 10}** or **B = {0, 4, 5, 6, 9, 10}**. Reflecting j to 10−j gives the other pattern. Count starts with marks at offsets 0, 1 and 6. A has two such starts and B has one.

To see what the memory does with those triples, expand Pₜ. Each ordered triple of delays a, b, c in 0,…,t−1 contributes the number of positions i with marks at i−a, i−b and i−c, multiplied by r^(a+b+c). Triples with the same sum of delays contribute to the same coefficient.

For these masks, subtracting the two sums gives, at ten steps,

    P₁₀,A − P₁₀,B = 6r¹¹ (1−r)(1−r²+r⁴).

All factors are positive for 0 < r < 1. At sixteen steps **every coefficient of the difference is zero**. Thus changing retention alone cannot recover the lost distinction. The [saved readings](examples.csv) at 1/e show the order switching several times.

| Steps | A minus B, normalized | Distinct readings on all 4,114 classes | Distinct local triple portraits |
| ---: | ---: | ---: | ---: |
| 6 | +0.00005501 | 3,604 | 3,619 |
| 7 | −0.00002755 | 3,976 | 3,988 |
| 8 | 0 | 4,074 | 4,078 |
| 9 | +0.000001368 | 4,106 | 4,106 |
| 10 | +0.0000008831 | 4,110 | 4,110 |
| 11 | −0.0000005124 | 4,110 | 4,110 |
| 12 | 0 | 4,106 | 4,110 |
| 13 | +0.00000002551 | 4,110 | 4,110 |
| 14 | −0.000000002524 | 4,110 | 4,110 |
| 15 | 0 | 4,106 | 4,110 |
| 16 | 0 | 4,106 | 4,110 |

The last column keeps every triple count separately within an arc of that many positions. It includes repeated offsets. The cubic average depends only on those counts, so matching the last column in the number of distinct outputs means recovering every distinction it makes. The four ties that persist even with all triple counts reflect a limit of the input statistics. A [different wave experiment](../96-triples/) shows how such ties can hide opposite final windings.

The tie on both steps 15 and 16 has a separate explanation. For patterns with matching pair counts, [an identity derived after the runs](../100-obstructions/README.md#why-the-last-two-ticks-agree) relates their two final unnormalized differences by a positive factor. In this example the factor is (1−r¹³)/(1−r¹⁶).

## Why use 1/e?

For any fixed length, comparing two readings amounts to evaluating the difference of two integer polynomials. Since [e is transcendental](https://web.math.utk.edu/~afreire/m400su06/transcendence%20of%20e.pdf), so is 1/e. An exact tie there requires every coefficient to match. The same argument works at any transcendental retention in the interval. An instrument with a rounded setting has no such guarantee.

The [full-lap proof](PLAN.md#why-this-might-work) connects these coefficients to the first two harmonics in [97](../97-bispectrum/). In brief, repeat the input indefinitely without normalization. Each Fourier component with frequency k gets a factor 1/(1−rωᵏ), where ω = exp(−2πi/n). The cubic mean retains triples whose frequencies add to zero modulo n. At the algebraic singularity r = 1/ω, terms with the first frequency twice reveal the product F(1)² conjugate(F(2)). On three slots it appears as F(1)³. This is a proof about the whole function. The device runs at a real retention and never computes a Fourier transform.

Consequently all prime sizes work exactly at 1/e. So do some composite sizes. On nine slots the two patterns that tied in 97 now give 0.197151 and 0.195971. On thirteen slots the [two launches from 89](../89-homometry/) give 0.128243 and 0.128078. See [100](../100-obstructions/) for the classification and a failure on 27 slots.

## Which choices matter?

We checked all **58,794** nonconstant classes on 3 through 19 slots, once each up to rotation. The [plan](PLAN.md#what-was-already-seen) records the exploratory checks through 18 and the shorter-memory example. The 19-slot tests, the two shifted golden settings and the detector comparisons were new.

* **Length and gain.** After one lap at 1/e, the raw cubic preserved all distinctions of the full triple counts at every tested size except 16. The first tie was at 12, where the triple counts themselves tie. All five rational gains 1/3, 1/2, 3/5, 5/8 and 2/3 gave exactly the same groupings as 1/e on this sample. A polynomial identity survives every substitution, so equal numbers of outputs suffice to check this. The mean square at 1/e captured exactly the pair counts. On 19 slots these gave only 13,660 distinct outputs.
* **Golden retention.** Set g = (√5−1)/2. On 17 slots the raw cube gave 7,709 readings for 7,710 classes. The tied masks in [examples.csv](examples.csv) have different adjacent pair counts. Reducing their two P₁₇ values using g² = 1−g gives the same exact number, 27,548,508,036 − 44,574,422,238g. At g−0.001 their normalized difference was +0.00004311. At g+0.001 it was −0.00004284. Neither shifted setting created a new tie anywhere in the raw sweep. A special choice can create ambiguity.
* **Changing the zero.** We also cubed 2z−1 or z−m, where m is the fraction of marked slots. At 1/e the three encodings gave the same partitions on every odd size, as the [argument using Fourier magnitudes](PLAN.md#why-this-might-work) predicts for nonconstant masks. At 1/2 on 13 slots, {0,1,2,3,4,5} and {0,1,2,3,6,7} both gave −0.07423922 after recoding as ±1. The raw readings were 0.311596 and 0.232992.

## Could we just store the word?

Yes. At half retention, a single slot after one lap holds the rotated binary word as an integer divided by 2ⁿ−1. The maximum over slots chooses a rotation. At 19 slots even 19 uniform output bits suffice for this direct encoding. It assumes exact memory. At g the same maximum has only 4,672 distinct values because one contribution can equal the next two combined.

The table counts **classes alone in their bin** among the 27,594 on 19 slots. We used uniform bins over [0,1] for the raw cube and maximum. The [97 comparison](../97-bispectrum/resolution.csv) uses its own range [−1/8,1/8]. These are output bits only. Precision inside the device, errors in r and measurement noise are additional costs.

| Reading after a lap | 16 bits | 24 bits | 32 bits |
| --- | ---: | ---: | ---: |
| Two harmonics from 97 | 656 | 23,564 | 27,570 |
| Maximum at 1/2 | 722 | 27,594 | 27,594 |
| Maximum at 1/e | 14 | 10,748 | 27,594 |
| Raw cube at 1/2 | 10,005 | 27,474 | 27,592 |
| Raw cube at 1/e | 10,140 | 27,466 | 27,594 |
| Raw cube at g | 9,318 | 27,438 | 27,594 |

All nine raw gains separated every class in exact arithmetic on 19 slots. None did at 16 bits. Seven did at 32 bits. The exceptions, 1/2 and g+0.001, each left one tied pair. Restricting to the 4,862 classes with nine marked slots resolved every class at 32 bits for all nine gains. The rankings depend on what is already known and how we assign the bins.

## Checks and data

Run `python run.py 99` to regenerate [classes.csv](classes.csv), [precision.csv](precision.csv) and [examples.csv](examples.csv). The `half` group has exactly floor(n/2) marks. `singletons` counts classes with no partner and `largest` gives the largest group sharing a reading. The examples show rounded values. The tie decisions use the exact expressions.

The driver accumulates integer coefficients and evaluates rational or quadratic gains exactly. Rational bounds on the powers of 1/e and the three quadratic settings certify the 32-bit bins, with exact checks near boundaries. Coarser bins combine those same intervals. A value on an internal boundary goes in the higher bin. Run `python -B experiments/99-memory-ring/check.py --details` to rebuild the classes, enumerate triples by largest delay and evaluate the filter independently by passing its state from slot to slot with integer or high-precision arithmetic.
