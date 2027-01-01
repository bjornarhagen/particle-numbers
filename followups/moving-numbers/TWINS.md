# Recovering the first two factors without a fitted table

**Experimental follow-up · 1 January 2027** · [Moving numbers](README.md) · [Sources](../../SOURCES.md#observing-a-clocked-network)

**At tick six, 20 initially resting sites recover both A and B with the published force limit of 20.** A second version uses 32 sites at ticks five and six. It recovers both factors with the force limit hidden among the integers 17 through 32. The reader knows the graph, signs, grid, clock and input range. It receives no input values, saved launch state or calibration table.

These are exhaustive finite results for the [moving numbers circuit](OBSERVERS.md). The reason the reader works starts with an exact identity that has no finite-box restriction apart from avoiding clipping during the first two arrivals. The late read adds a test for discarded measurements. Coverage of the remaining measurements is certified by enumeration.

## What to measure

Use zero-based sites in the first multiplier. A pair means the named site and the site four positions later. For example, 360 pairs with 364. Measure the position of the first minus the position of the second in integer grid units. Write this difference at tick n as dₙ.

| Limits H | Ticks | First site of each pair | Result |
|---|---|---|---|
| 20 | 6 | 360–363, 368–371, 428–429 | All 15,625 launches |
| 17…25, supplied | 5 and 6 | 360–363, 368–371, 428, 436 | All 140,625 launches |
| 17…40, supplied | 5 and 6 | 360–363, 368–371, 428–431, 436–439 | All 375,000 launches |
| 17…32, hidden | 5 and 6 | Same 16 pairs | Both factors and H on all 250,000 launches |

Each launch uses A, B and C independently in {−2,…,2}², D=(0,0), both references one and grid scale 24. The counts overlap. Each subset of ten pairs was selected after exploration. No minimum is asserted. This uses many more sites than the [three-site lookup](OBSERVERS.md).

## Why a pair remembers its pulse

Let f(t)=4t+t³. A link at extension 24t contributes f(t) grid units when |t|≤H. Beyond that, the impulse is ±M with M=f(H).

Each pair receives exactly the same 27 incoming links. Its two centers have 18 and 2 outgoing links. All their downstream neighbors remain at zero through tick two. Both centers have position 24q at tick two, where

    q = −u Aᵢ + v Bⱼ + uv.

The four groups in the full list correspond to (i,j)=(0,0),(1,1),(0,1),(1,0). Within each group, (u,v) runs through (−1,−1),(−1,1),(1,−1),(1,1). The known +1 reference supplies the uv term. In our box the largest launch is 4 in original units and |q|≤5.

At tick two every incoming impulse is identical for the two centers. Their earlier positions agree. The first has 16 extra links, each pulling it back by f(q). Subtract the updates to obtain

    d₃ = −16 f(q).

This identity holds whenever the launched inputs and q are within their first-arrival limits. Even if later motion never saturates, simply reading three pairs headed by 360, 361 and 436 at tick three gives q₁,q₂,q₃ by exact integer cubic inversion. Then A₀=(q₁+q₂)/2 and A₁=A₀+q₃−q₁.

## Removing later impulses

Let Eₜ be the difference of the total incident impulses at the two centers, evaluated at tick t. The second-order position update gives

    d₆ = 4d₃ + 3E₃ + 2E₄ + E₅
    3d₅ − 2d₆ = d₃ − E₄ − 2E₅.

Thus two adjacent readings remove E₃ exactly. If all links at the remaining times saturate, their impulses vanish modulo M. Either read gives the same kind of arithmetic problem.

| Reading | L | k |
|---|---|---:|
| Tick six alone | d₆ | 4 |
| Ticks five and six | 3d₅ − 2d₆ | 1 |

For each pair, try to solve L ≡ −16k f(q) mod M.

1. Put g=gcd(16k,M) and w=M/g. Discard the reading unless g divides L.
2. Multiply L/g by the inverse of −16k/g modulo w. Take its signed representative nearest zero.
3. Find an exact integer q in −5…5 whose f(q) equals that representative. The cubic is strictly increasing, so three bisection steps suffice for the magnitude. Discard the reading if no exact root exists.
4. Use the surviving linear equations −u Aᵢ + v Bⱼ = q−uv. Accept only a unique integer solution in the box.

For H≥17 we have w>290=2f(5). This follows directly for H≥27 from M/64>290. Check H=17…26 separately. The signed representative therefore recovers the entire cubic when the congruence holds. An unsaturated contribution could still mimic another pulse. The finite tests check explicitly for this failure, including pulses for which the linear equations would otherwise conceal an incorrect reading.

The solver in [twins.py](twins.py) writes each connected variable as ±t plus an offset. Following a second path can fix the starting variable t. Intersecting all four cell bounds can also fix it. At H=29 a sum or difference of magnitude four fixes its two cells at the bounds even when the equations alone have insufficient rank.

### Worked example

With H=20, M=8080 and one reading, g=16 and w=505. Multiply d₆/16 by 126 modulo 505 and center the result. For A=(2,−1), B=(2,1), C=(1,1) and D=(0,0), three pairs happen to suffice for A.

| Pair | d₆ | Signed cubic | q |
|---|---:|---:|---:|
| 360,364 | −16,480 | 5 | 1 |
| 361,365 | −18,656 | 39 | 3 |
| 436,440 | 17,184 | −16 | −2 |

The recovered A is ((1+3)/2, 2−2−1)=(2,−1). These three pairs alone do not guarantee coverage.

## Where the finite check matters

At H=20, among 250,000 pair readings, 204,800 saturated on every required link from tick three through five. The single-reading congruence held on 212,800. Some unsaturated contributions therefore cancel modulo M. For the two-reading version, 246,000 saturated on every required link from tick four through five. Exactly those 246,000 obeyed the congruence. For known H=17…40, none of the 6,000,000 two-reading tests accepted a wrong q. The identified equations always determined both factors.

When H is hidden, try each H from 17 through 32. Pick the unique candidate with the most valid cubic roots before solving. Its lead was at least four on every launch. An earlier prediction that consistency alone would identify H failed. A second H gave a unique bounded solution on 3,800 launches. The vote is an exploratory rule, tested on this whole finite set. The limits 26…32 first tested the preselected pair family and modular identity. The vote was chosen after seeing their scores.

Controls show the boundaries.

* With H=21, A=(−2,−2) and B=C=D=(0,0), all 16 tick-six-only readings fail the cubic test. The two-tick reader succeeds.
* At H=16 the signed modulus bound fails. The two-tick reader accepts 15,225 launches and rejects 400.
* At H=20, feeding ticks four and five into the formula for five and six leaves only 200 accepted launches. The reading time matters.

Exact measurement is a cost. For H=20 one could reduce all 20 positions modulo 8,080 before transmission, using 13 bits each or 260 bits in total. The hidden-limit version needs 64 readings before reduction by a candidate modulus. An exact velocity at tick six can replace the tick-five position by subtraction. Storing both factors directly takes ten bits for 625 possibilities. No noise tolerance, speedup or continuous-time result is claimed. These measurements take place inside the first multiplier. The zero output and the factor-exchange obstruction in later layers remain unchanged.

## Replay

Run `python3 -B twins.py` in this folder with Python 3.12 and NumPy 2.3.5. Use assertions. The test reuses [the grouped simulator](observers.py) and checks six launches with [the original integrator](bounded.py). The column headed “other consistent caps” counts launches with multiple candidates, including the true one. The hidden-limit test verifies the winning limit separately from the recovered factors at that limit. All tests are internal.

[Can an entire color history hide a sum?](CIRCLES.md) tests the distinction between prediction and reconstruction on a different system.
