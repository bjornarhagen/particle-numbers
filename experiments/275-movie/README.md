# 275 · When can the entire movie hide a turn?

**On eight sites, two signals can give the same brightness at every site forever and the same power at every Fourier frequency. One starts with no net turn and the other with two.** Even the faintest site stays bounded away from zero for all time.

Assume the linear nearest-neighbor Schrödinger equation of the [plan](PLAN.md), with labelled sites, known hopping phase φ and exact measurements. Use the [274 convention](../274-shifts/) for winding. Join the sites at time zero by straight segments in the complex plane. A segment through zero makes winding undefined even when every site is bright. For example (1,−2,3,4) has all site and Fourier powers positive and two such segments.

## Odd or even length without a twist

| Ring | What the movie and Fourier powers determine |
|---|---|
| Odd length, or two sites | The whole signal up to common phase |
| Even length n≥4 | At most two possible signals. Some pairs have different winding magnitudes. |

At even length, conjugate every value and change the sign at odd sites. This leaves every brightness image unchanged. The Fourier powers are permuted by k↦n/2−k. If paired powers agree, the two signals give the same data. They may already be the same up to a common phase.

For an eight-site example, use Fourier amplitudes 1+i/2 at slots 0 and 2, 1−i/2 at slot 4 and 1/800 elsewhere. Normalize together if desired. Compare with the partner above. The construction repeats on every multiple of four and gives **zero versus n/4 turns**. The six-site construction needs a different argument. At lengths 6,10,14,18 and 22 our tests found one versus zero. The proof for all such lengths guarantees opposite parity.

## How many pictures?

In these units take n frames at times 0, 1/2, …, (n−1)/2. Once we know the Fourier powers, these frames contain every distinction the entire movie can show. The [proof](PLAN.md#recovering-products-from-frames) tracks the beat frequencies between pairs of modes with a fixed separation. Different beat frequencies give independent columns in these samples. At even length some beats coincide. There are fewer columns to distinguish, and at most n/2+1 frames suffice. Their sums leave exactly the possible ambiguity above.

Spacing matters. At three sites the entire signal repeats at 2π/3. An image at every such tick still leaves the two different turns of [274](../274-shifts/PLAN.md#three-and-four-sites) indistinguishable.

## What changes with a hopping phase?

Use c=n/2−nφ/π. At **noninteger c** every separation has distinct beat frequencies and we recover the whole ray. At integer c use its residue modulo n. The only possible partner conjugates the sites and adds a phase ramp 2πcj/n. At n≥3 different rays can always remain, but the winding distinctions depend on the ramp.

* For c≠0 modulo n some regular signals have different winding magnitudes.
* For c=0 only the sign can be hidden. This happens from four sites on. At three sites matching Fourier powers force zero signed area for a triangle and hence zero winding if the triangle is regular.

The [twisted examples](PLAN.md#other-resonant-twists) keep all Fourier powers positive. A phase choice avoiding countably many exceptions can keep the sites nonzero at all times. The finite checks on these examples use the unperturbed phase and certify initial regularity. For the untwisted examples the proof gives a uniform positive lower bound at the sites. None of these statements promises that the interpolating edges avoid zero at every later instant.

## What was checked

All [166 examples](cases.csv) and [201 geometries](controls.csv) through length 24 passed after two numerical fixes. In the table, `quarter` sets φ=π/(4n) and `free` uses zero twist for odd n. Integers give c. The frame count uses the largest group count over nonzero spatial separations. For n≤5 the exact search over Fourier entries 0,±1,±i found 4,084 data classes across the settings, including 587 ambiguous pairs.

The first driver stopped at n=12, c=1. Squaring a small positive amplitude before checking its sign gave an interval [−1,5] in units of 2⁻⁸⁴. The real amplitude itself was between 6,477,868,975,128 and 6,477,868,975,130 in the same units. We now test whether at least one component excludes zero. A separate diagnostic found that the checker rounded 1/45! too early in the sine expansion, producing inconclusive signs from n=5. Factoring the ratios of successive coefficients resolved this. Both fixes kept the original precision grids, examples and predictions. The first attempts at those interval tests were inconclusive.

Run `python run.py 275` and `python -B experiments/275-movie/check.py --details`. One calculation synthesizes the sites from Fourier data and counts ray crossings. The other starts from site formulas, transforms back and counts quadrant changes. The [comparison with dynamical sampling](PLAN.md#predictions) concerns exact known evolution. No estimate of the noise cost of separating nearby frequencies follows.
