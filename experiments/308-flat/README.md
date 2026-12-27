# 308 · What a movie of the cloud can hide

**One calibrated tube gives up its absolute turn count in the first three time derivatives of brightness.** This works even if the arrows turn unevenly in all three spatial directions. The observer needs the whole tube or a bound on what the camera misses. There are exact counterexamples for cameras with gaps and for a different geometry with two independent periodic directions.

## Where to look in the movie

Use one tube of [298](../298-carrier/), with known starting amplitude independent of angle. Each arrow initially rotates in time at 3/4 radian per time unit. A walk around any bright circle gives n complete turns. Allow any additional regular change in angle w that returns to its original real value on every closed walk.

1. Measure the second time derivative of total brightness at launch. With known calibration this gives n² plus the energy of the extra phase changes, in [normalized units](PLAN.md#recover-one-unknown-count).
2. Measure the third time derivative at each point. Integrate it against spatial patterns. Each integral measures a component of the extra phase gradient. The n turns drop out because the starting brightness is the same all around a circle.
3. In an orthonormal basis, add the squares of those components to find the extra energy. Subtract it in step 1 to obtain n². The two signs can still give identical movies.

For example, with only an outward variation p times log radius, a single spatial weight measuring p suffices. Three turns and p=4 give the same first reading, 25, as four turns and p=3. Error of 1/2 in the second reading allows 3.5 for both. The [sharp bound](PLAN.md#a-sharp-resolution-and-error-budget) covers arbitrary combinations of errors in both readings and omitted spatial detail. Small absolute errors near the dark edges can be strongly amplified if one tries to recover every component.

## Timing matters

For that radial family, launch the same cloud twice, reversing the initial rotation in time on the second release. Averaging the exposures isolates the even response and taking their difference isolates the odd response. Use the same camera schedule for both. For a uniform exposure from h/2 to 3h/2 we found the following [conditional guarantees](budgets.csv) for distinguishing three turns from four.

| Error in each normalized reading | Certified h among five tested |
| ---: | --- |
| 10⁻¹⁰ | 1/256, 1/512, 1/1024 |
| 10⁻⁹ | 1/256, 1/512 |
| 10⁻⁸ | None |

Longer exposures admit larger higher-order corrections. Shorter ones amplify noise in the third derivative as h⁻³. The table assumes exact calibration and the [specified bounds on higher derivatives](PLAN.md#two-timed-exposures-for-a-known-spatial-direction). We did not verify these bounds for a physical cloud. A missing certificate leaves the measurement inconclusive.

## Two ways to hide the count

* With 64 narrow angular cameras we can arrange for a three-turn wave and a four-turn wave to look identical on every camera through time 1/64. Together the cameras see about 35% of the circle, at every radius and height. The three-turn wave turns just like the four-turn wave on wider strips surrounding each camera. It makes up the difference in the gaps. No signal from there has time to arrive. Even the total launch energies match. Comparing phases **between** strips with a shared reference does reveal a difference. [Six camera layouts](controls.csv) illustrate the construction.
* If the cloud instead repeats in two flat directions, put three turns along one and four along the other. Exchange them. Both brightness movies agree **everywhere forever**. The evolution uses 3²+4² in both cases. Measuring the direction of the current still distinguishes them. This geometry allows a second winding, outside the one-tube assumptions.

Run `python run.py 308` or `python -B experiments/308-flat/check.py --details`. The [driver](flat.py) and [checker](check.py) agree on all 75 error budgets, six layouts and the flat geometry controls using exact fractions. The [proofs](PLAN.md) establish the movie statements. No new time simulation was used.
