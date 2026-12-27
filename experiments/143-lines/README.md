# 143 · What forbids a transition?

The familiar one-step change appears on the ring when the probe varies once per lap. The restriction follows from that probe. In the nonlinear wave equation the exact restriction on the change of winding comes from repetitions of the input.

## What a ring loses about hydrogen

Consider spin-free hydrogen with no fine structure, in the [electric dipole approximation](https://physics.nist.gov/Pubs/AtSpec/node17.html). The principal level n gives an energy in this model. A state also has angular labels ℓ (orbital angular momentum) and m (its projection in units of ℏ). The [spherical harmonic](https://dlmf.nist.gov/14.30#E1) has a factor exp(i m φ) as we go around the axis. That is the part a ring reproduces directly. See [141](../141-atoms/) for what multiple rings can recover.

The components of the electric dipole have azimuthal factors exp(±iφ) and 1. Multiplying exp(i m φ) by these shifts m by ±1 or leaves it alone. The polar angle matters too. Integrating in that direction imposes Δℓ = ±1. Only the angular part of the matrix element is tested here. A nonzero answer alone gives no intensity or transition rate.

For example, compare [two transitions to 1s](https://farside.ph.utexas.edu/teaching/qmech/lectures/node122.html). Both start at n = 2 and m = 0. The state 2p with m = 0 can contribute through the axial component. Its angular integral is proportional to the integral of z² over [−1,1], where z is the cosine of the polar angle. For 2s it is proportional to the integral of z and vanishes. Knowing just the two n and m labels cannot distinguish these cases. The word *forbidden* here concerns E1 only.

On a ring, the mean of exp(i(m+q−m′)θ) over equally spaced sites vanishes unless m′ = m+q modulo the number of sites. Choosing a probe with q = ±1 gives the in-plane rule. There is no axial coordinate on the planar ring. A scalar probe mimics the unchanged m, without enforcing the polar integral. Replacing the probe by q = ±2 moves the rule to two steps. This is a statement about overlap with a chosen probe.

We checked 1,404 ordered pairs of orbital states from principal levels 2 through 9 down to levels 1 and 2, using only downward transitions. The exact angular integral was nonzero in 129 cases. The E1 angular rules gave all 129 and no others.

| Ring multipliers | Correct inclusions | Extra inclusions | Missed angular transitions |
|---|---:|---:|---:|
| ±1 | 86 | 266 | 43 |
| 0 and ±1 | 129 | 421 | 0 |
| ±2 | 0 | 280 | 129 |

Of the 311 distinct labels (n,n′,m,m′), **83** contain a mixture of permitted and forbidden transitions. The best possible binary decision from these labels alone still gives at least 123 errors. This counts states in our particular list, with equal weights and no adjustment for how often each is populated.

## How a mode outside the rule can appear

For the [72 update](../72-slips/), take an initially uniform field and a first layer 1+b exp(2iθ). In continuous angle a half-turn leaves those data the same. Any evolution preserving that symmetry excludes the mode exp(iθ). On an even grid the same argument holds. On an odd grid the half-turn lands between samples.

Take N = 3ᵏ sites. The linear spatial operator preserves the frequency of each term. The cubic combines three frequencies as a−b+c, with the minus sign coming from conjugation. Starting with frequencies 0 and 2, the extreme frequencies after t ≥ 1 steps, before wrapping, are

    1−3^(t−1) and 1+3^(t−1).

Thus at step k+1 both extremes first land on +1 modulo N. This coincidence of sampled waves is called aliasing. The [plan](PLAN.md#an-exact-line-created-by-the-grid) gives the exact sum of their coefficients. For real nonzero b it is

    (−1)^k (b/17)^((N−1)/2) (1+b).

Changing b from 1 to −1 cancels those terms. The integer three enters through the cubic. The denominator 17 comes from the chosen damping and time step. These facts concern a spatial Fourier component of a classical field. They do not specify a photon frequency.

| Sites | First +1 at b = 1 | Its coefficient, rounded | First +1 at b = −1 |
|---:|---:|---:|---:|
| 9 | 3 | 2.395 × 10⁻⁵ | 4 |
| 27 | 4 | −2.019 × 10⁻¹⁶ | 5 |
| 81 | 5 | 1.211 × 10⁻⁴⁹ | 6 |

The exact integer calculation confirmed all twelve first appearances, including b = 1/2 and 2. In the linear control there were none. Of the nine nonzero first coefficients, five had magnitude below 2⁻⁵², the gap from 1 to the next larger binary64 number. This benchmark says nothing about whether a particular floating-point calculation could resolve them.

## The integer obeys a different restriction

Give the initially uniform ring a velocity 3 exp(i(qθ+.137)). There are g = gcd(q,N) repeated sectors. The update is the same in every sector. Whenever the polygon avoids zero, each copy makes an integer number of turns. Thus the winding W must be a multiple of g. For q = 6 on 36 sites, for example, a net change by one is impossible.

If each sector instead starts as its predecessor rotated in the complex plane by 2πm/g on both input layers, the cubic and all linear terms preserve the rotation. One sector contributes m/g plus an integer number of turns. Hence W = m modulo g. This holds for arbitrary strength, without linearization. A balanced kick 3i cos(qθ) also preserves reflection. Traversing the reflected polygon reverses the sign of W and leaves the input unchanged, forcing W = 0 at each regular time.

**The copy count matters.** On 36 sites the first-step sweep for q = 6 gave either 0 or 6 turns. On 35 or 37 sites it gave every integer from 0 to 6. The rotating polygon's chords then pass the origin one at a time as strength increases. All 46 probes between the predicted thresholds passed. In the time evolutions every one of the 9,640 readings obeyed the divisibility condition, including 4,820 zero readings under balanced kicks.

### Why only one turn survived this test

The rotating kick reached the predicted q at time .5 in all 20 trials. **Eight of sixteen endpoint predictions at time 40 failed.** The table shows all changes of the sampled integer for positive q on a ring of length 36. Negative q reversed the signs.

| q | History on both grids | Times of changes on 36 sites | Times on 72 sites |
|---:|---|---|---|
| 1 | 0, 1, 0, 1 | .5, 2, 3.5 | .375, 2, 3.375 |
| 2 | 0, 2, 0, 2, 0 | .5, 2, 3.75, 4.5 | .375, 1.875, 3.625, 4.5 |
| 3 | 0, 3, 0 | .5, 2 | .5, 1.875 |
| 4 | 0, 4, 0 | .5, 2 | .5, 1.875 |
| 6 | 0, 6, 0 | .5, 1.75 | .5, 1.75 |

The first winding was always lost by time 2. For q = 2 there was even a second successful buildup followed by another loss. We had predicted survival for q = 2 and 3 and extinction for 6. The time-40 value for q = 4 was left open. The times in the table are first readings after each change, without interpolation.

There is a geometric confound that explains why this cannot be an absolute one-turn limit. With q dividing N the calculation is exactly q copies of a **single** kick on a ring of length 36/q and N/q sites. The update sees that shorter spatial period. If instead we multiply both length and site count of the q = 1 experiment by q, keeping h and d fixed, the entire q = 1 history repeats q times by uniqueness. Wherever that reference has winding 1 the copied wave has winding q. This is an exact symmetry statement for the update. The listed reference histories were evaluated numerically.

One possible explanation for losses is the absence of a stationary uniformly wound solution. Inserting uⱼ = R exp(iqθⱼ) in the update requires

    R² = 1−4 sin²(πq/N)/h².

For q = 6 this gives zero on 36 sites and a negative value on 72 sites. But q = 2,3,4 all allow positive R on both grids. Existence of that shape fails to explain which kicks reach it. We have no proof of the boundary between survival and loss as the repeat length changes, or of permanence beyond time 40.

## Reproduce

Run `python run.py 143` to generate the [angular comparisons](angular.csv), [mode coefficients](modes.csv) and [winding readings](turns.csv). Run `python -B experiments/143-lines/check.py --details` for an independent replay. It uses a factorial formula and moment integrals, packed integer polynomial products, and a ray-crossing count with an alternative velocity update. Minimum polygon radii differed by at most 5.1 × 10⁻¹³. No reading met the ambiguity threshold.

The angular column omits nonzero normalization factors. In the mode table divide the integer polynomial by its denominator and evaluate at exp(2πi/N), in ascending powers. In the winding table b is the first-layer offset for threshold probes only. Time for rotating and balanced trajectories is 9 times the tick divided by N. The [plan](PLAN.md) gives every parameter, control and scoring condition.
