# 395 · Can opposing changes leave one turn?

**One of the two turns survives.**
At time 6 the arrow at the first
dip has changed sign, forcing a zero there.
At time 20 the wave makes one positive turn
and its energy is below .699. This lies
below the [barrier of .939](PLAN.md#the-two-minima-and-the-initial-turn-count)
for reaching zero again, so that one turn
lasts forever.

This is a finite launch on a ring of length
16π, with damping 1/2. It leaves open the
small alternating departures from the exact
stationary wave in [392](../392-crossover/).
The net loss of one turn does not count the
zeros or locate the first one in time.

## Start with two unequal dips

Write θ=x/8. Before applying a common factor
exp(iθ), give the field real part

    cos(θ)/5 − cos(θ)⁴⁸/8

and imaginary part h(sin θ), where the
[polynomial h](PLAN.md#launch-and-predictions)
changes rapidly near zero. This curve makes
one turn. Multiplication by exp(iθ) adds
the second. Give the wave velocity

    −exp(iθ) cos(θ)⁴⁸/16.

The two shortest arrows are at 0 and 8π.
Both start positive and real. Reflection
followed by conjugation preserves the wave
and keeps these two arrows real.

| Center | Initial value | Initial velocity | Value at time 6 |
| --- | ---: | ---: | ---: |
| 0 | .075 | −.0625 | −1.010128 to −1.010127 |
| 8π | .325 | +.0625 | .887765 to .887766 |

At time 20 multiply every arrow by
−exp(−iθ). The real part then exceeds .267
everywhere, so the transformed wave stays
in the right half-plane and makes zero
turns. Undoing the transformation gives
the reported +1.

## How to check the continuous wave

The [series generator](series.py) proposes
a polynomial in time and a Fourier series
in space on each of 160 steps. The field
and velocity must join exactly. Substitution
in the wave equation gives a residual at
every point, including frequencies outside
the proposed series.

The [error estimate](PLAN.md#an-error-bound-for-any-proposed-motion)
uses that residual to bound the difference
between the reference and the true wave.
The error norm Y includes the spatial
derivative, the field and a combination
of velocity and field. It bounds the field
error at every point. Even the coarser
estimate passed all 160 steps. The refined
estimate gives

| Time | Upper bound on Y |
| ---: | ---: |
| 6 | 2.738 · 10⁻¹⁷ |
| 20 | 1.468 · 10⁻¹¹ |

At time 20 the reference energy bound is
below .698930757. The corrected energy bound
also stays below .698930757.

## Reproduce

Run `python run.py 395` for the [driver](oneleft.py).
The [step table](steps.csv) stores both
error bounds in units of 2⁻⁹⁶. Divide the
[endpoint coefficients](endpoint.csv)
by 5·2⁹⁶ to recover the reference field
and velocity.

**Full verification requires**
`python -B experiments/395-oneleft/check.py --details`.
The [checker](check.py) rebuilds the launch,
checks all joins and recomputes the cubic
products in a different order and integer
base. Without `--details` it checks only
the saved bounds and endpoints. The full
calculation can take several minutes. The
independent audit passed on the exact launch,
all joins and all 160 time polynomials.
Every forecast passed.
