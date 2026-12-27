# 59 · Could the return be a detector mistake?

**A second solver found the same return.** Across all nine tests near launch speed 0.75, an opposite pair came within radius 1, the whole measured region cleared of zeros, and another opposite pair appeared inside radius 1. The pair was at least 4 apart from time 10.25 through the end of every record. The positive turn, originally on the left, ended on the right.

The [plan](PLAN.md) challenged [55](../55-collisions/) with a different mesh, spatial operator and method of finding zeros. We also varied the time step by itself, offset the cores sideways and changed the two approach speeds unequally. Both attempts to make the opposite pair miss failed.

## Where could the second pair have come from?

We measured a lower bound on field magnitude throughout every space–time cell in a square of half-width 16. We also measured it on all four sides of an inner square of half-width 4. The second test matters because two opposite turns could enter together without changing the enclosing winding.

| Launch speeds | Offset | Lowest bound in the whole square from 6.3125 to 8.5 | Lowest bound on inner sides from close approach to return | Separation at 14 | At 24 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0.75, 0.75 | 0 | 0.03969 | 0.9804 | 8.53–8.55 | 19.28 |
| 0.75, 0.75 | 0.25 | 0.04127 | 0.9803 | 8.53–8.55 | 19.27 |
| 0.76, 0.74 | 0.25 | 0.04116 | 0.9810 | 8.53–8.55 | 19.28 |

Bounds and ranges summarize three grids, rounded. Only the main grid ran to 24. The second pair was first resolved at 8.5625 in all nine tests. In this interpolation the new zeros could not have come across the inner boundary during the gap. The test does not establish identities for the earlier and later zeros.

At speed 0.50 the opposite pair briefly returned at 9.75. Its maximum separation afterward was 2.47–2.49. The square was clear by time 14. The two larger offsets were intended to test a pass without a close approach. At speed 0.75 and offset 12 the square cleared by 10.125. With offset 18 the gap was still shrinking at time 14, when the shorter runs ended. The main run recorded close approach at 14.375 and a clear square at 14.875. [60](../60-misses/) tries higher speeds.

## A short-lived agreement for two positive turns

Every trial near speed 0.97 with two positive turns had **four positive and two negative zeros at every sample from time 9 to 9.25**. The net count was +2. The closest two of these six were more than 0.83 apart in that window. Requiring six at time 14 instead gives a different answer.

| Approach speeds | Offset | Main grid interval containing time 9 with six zeros | Count at 14 on all three grids | Main grid at 24 |
| --- | ---: | ---: | ---: | --- |
| 0.970, 0.970 | 0 | 8.375–10.0625 | 6 | 4 |
| 0.970, 0.970 | 0.25 | 8.9375–12.375 | 2 | 0 |
| 0.972, 0.968 | 0.25 | 9–12.25 | 2 | 0 |

This later comparison was exploratory. The first row has an intervening ten-zero reading on the main grid and a second stretch of six from 11.5 to 16.3125. The main-grid outer counts become unresolved around 16.3–16.4 as zeros leave the detector. The shorter-step and finer records end at 14. They contain three unresolved readings in total across these same-sign tests. We keep them in the tables.

The count gives no evidence that six objects traveled from a central collision. In the symmetric main run the incoming pair first reached radius 1 at 5.25. By time 9 two positive zeros were already about 11.47 from the center. A signal traveling at the model’s wave speed of 1 could cover only 3.75 units in that time. Both moving profiles already extended through the surrounding field at launch. A position where the components vanish can change rapidly, without transporting an object or a signal along that path.

## What changed in the calculation

* [Preparation](recheck.py). For a unit vortex write the amplitude as f(r)=r g(r). Integrate (r³g′)′ + r³(1−r²g²)g = 0 by a finite-volume discretization on radial cells of width 1/96, with zero inner flux and the asymptotic value for f at the last center near 576. Use cubic interpolation of g, extended evenly. Form the moving factors and product derivative as in 55.
* [Solver](confirm.cpp). Each grid point is shifted by (0.31h,0.17h) relative to integer multiples of h. Both detector squares follow that shift. The Laplacian weights axial neighbors by 4, diagonals by 1 and the center by −20, all divided by 6h². The centered time update starts with a second-order Taylor step. The [plan](PLAN.md) specifies the three meshes and the numerical cone excluding wall effects.
* [Zero witnesses](zeros.csv). For a bilinear cell with vector field a + sA + tB + stD, its Jacobian determinant is det(A+tD,B+sD). This is affine in s and t. A strict common sign at the four corners makes the image boundary a strictly convex quadrilateral with that orientation. If it encloses zero, the winding gives one signed zero since all roots have the same sign. We use Newton iteration only for its coordinates. We exclude cells when a component interval misses zero and subdivide uncertain orientations up to six levels. Determinants and directed edge tests use a margin of 10⁻¹² times cell width squared. Ambiguous cells and failed positions mark the frame unresolved. Each saved root includes the four complex corners for independent checking.
* [Frames](frames.csv). Each component of a multilinear interpolant lies between its corner extrema. The distance from zero to the resulting rectangle in component space bounds its magnitude from below. We apply this to spatial cells, to eight-corner time slabs ending at each reading and to the sides of the squares. The sum of local signs must agree with the outer phase sum. We require minimum edge bound above 0.01 and maximum phase step below 0.85π for the contour count. A frame with no detected roots but a whole-square bound ≤0.03 is marked `weak`. Only `clear` with a slab bound above 0.03 qualifies for the time exclusion.
* [Tests](tests.csv). `empty` and `stop` delimit the first qualifying interval of at least 0.25 after close approach. `back` requires a pair within radius 1 afterward. `start6` and `end6` mark the longest six-zero stretch. Counted stretches refer to the sampled times. Only the zero-exclusion bounds also cover the interpolation between steps.

Run `python run.py 59` with NumPy and a C++17 compiler. Run `python verify.py` to [check](check.py) all 23,998 saved roots, the 11,547 frames, and the decisions. The tables contain witnesses for detected roots and summaries of exclusion bounds. Recomputing those bounds from the full fields requires running the solver again. These numerical tests leave the exact continuum histories open.
