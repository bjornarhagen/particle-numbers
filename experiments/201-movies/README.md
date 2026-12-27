# 201 · Two density images can reveal the winding

**On an ideal free ring, two perfectly timed density profiles can
recover the whole angular wave, up to one common phase, if at
least three modes are present.** A poor choice of times can hide
the difference between three turns backward and one forward,
no matter how many images you take on that clock.

## Seven steps or eight?

Use four angular waves with −3,−1,1,3 turns. Add them with the
following amplitudes, dividing each row by √50 so its mean density
is one. Use z=exp(iθ).

| Wave | −3 | −1 | 1 | 3 | Initial winding |
| --- | ---: | ---: | ---: | ---: | ---: |
| A | 6 | 3 | 2 | 1 | −3 |
| B | 2 | 1 | 6 | 3 | +1 |

At time zero the unnormalized waves are

    A = z⁻³ (2+z²)(3+z⁴),
    B = z⁻³ (2+z²)(1+3z⁴).

They have identical density. Exchanging 1 and 3 preserves the
length of the last factor at every angle. But the origin lies
inside the circle traced by 1+3z⁴ and outside the one traced by
3+z⁴. That changes winding by four.

Let the angular mode m accumulate phase −m²τ, using the free
model below. The two groups of frequencies have squared values
1 and 9. Their relative phase changes by eight units per unit of
time. The [calculation](PLAN.md#when-the-clock-hides-a-turn) gives

    density A − density B = −1.28 sin(2θ) sin(8τ).

At every multiple of π/8 both images agree. At π/7 their largest
difference is about .555, attained at 45° and three other angles.
At π/16 it reaches 1.28. This is the predicted signal for an
ideal pair of preparations. It is not measured atomic data.

## Which physics is assumed?

[Cold atoms can be held in ring traps](https://arxiv.org/abs/1102.2895).
[One experiment](https://arxiv.org/abs/1406.4073) measured the
direction of circulation through interference with a central
reference disk after expansion. We ask what **in-place density
alone** could reveal if the atoms occupied one pure angular wave
on a uniform thin ring, with negligible interactions and transverse
motion. Repeated preparations would be needed to estimate densities.

In that limit take the free Schrödinger equation on the ring.
For mass μ, radius R and physical time t use τ=ℏt/(2μR²).
Then exp(i m θ) evolves by the phase factor exp(−i m²τ).
[201's model](PLAN.md#what-is-an-image-here) differs from the
[damped nonlinear equation](../156-persist/). Both describe
phase winding when the wave stays nonzero on the circle.
We do not transfer a dynamical law between them.

[Time-dependent reconstruction on a periodic domain](https://arxiv.org/pdf/quant-ph/0511173#page=5)
by Mouritzen and Mølmer recovers off-diagonal entries of a density
matrix. See also [Rigas et al. on vortex tomography](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.78.060101).
Here we exploit a finite band and a single pure state to test a
specific choice of two times. We make no claim of priority.

## Why the divisors matter

Allow every mode from −M through M, including gaps in the list.
Use two exact density profiles at 0 and Δ with the same angular
origin. At least 4M+1 evenly spaced angular readings on each ring
suffice to recover each profile. Initial winding is defined only
if the initial wave never vanishes.

The profiles distinguish all pure waves in the stated class if
and only if **no** two positive integers d,h with d+h≤2M make
dhΔ a multiple of π. This is the same criterion for always
distinguishing different initial windings.

* For an irrational Δ/π this holds automatically.
* For rational Δ/π reduce the fraction and call its denominator P.
  Every factorization P=bh must have b+h>2M. If some d,h violate
  the time test, b=gcd(P,d) and P/b divide d and h respectively,
  so this is equivalent. At a prime denominator the only sum
  to check is P+1.
* For M=3, both 7 and 10 work. Eight fails by 2×4 and nine by
  3×3. At denominator 137 the largest guaranteed M is 68. These
  are factors of the timing denominator. The number of atoms
  never enters the test.

The [proof](PLAN.md#how-to-recover-the-coefficients) starts at
the widest separation between occupied modes. Only the two end
modes produce that stripe frequency in the density. Its motion
between images gives their positions. Descend one separation
at a time. Subtract the interior products using information
already recovered from larger separations. Two products remain.
They have different known time factors exactly when the relevant
timing test succeeds. Solving these two equations recovers both
products. With at least one interior mode, three cross-products
also determine the magnitudes. The [converse](PLAN.md#when-the-clock-hides-a-turn)
constructs a pair like A,B for any failure of the test.

## What can still go wrong?

* **One mode** always gives a uniform density, irrespective of
  winding. A statistical mixture of independent angular modes
  also looks uniform. **Two modes** with real amplitudes 2 and 1
  can swap amplitudes without changing their movie. The stronger
  mode sets the winding.
* **Noise** matters even with three modes. On modes −1,0,1
  use (ε,2,1) and (ε,1,2), divided by √(5+ε²), with 0<ε<1.
  Their windings are 0 and 1 throughout. The largest density
  difference at any angle or time is only 4ε/(5+ε²). This can
  be arbitrarily small.

* **Missing a frame** can turn a good separation into a bad one.
  At M=3 the gap π/10 works, 2π/10 fails by reducing to π/5,
  then 3π/10 works again. Success concerns exact data. Even a
  single reconstruction step may amplify error by a factor
  1/|sin(dhΔ)|.

## Checks

Of [2,094 timing choices](clocks.csv), 96 passed. The grid contains
reducible fractions and repeated spacings and gives no estimate of
success under random timing. We tested [4,075 examples of ambiguity](aliases.csv)
including overlaps when d=h and only three modes remain.
The [controls](controls.csv) include **780 successful recoveries**
with exact complex arithmetic, covering all allowed supports at
six choices of band and time. The final two columns for frame
rows give the folded residue of 8j modulo P and the peak multiplier.
For the ε rows they give ε and the exact maximum density difference.

[movies.py](movies.py) works with integer polynomials in a root
of unity and uses a geometric sum to invert the two equations.
[check.py](check.py) independently sums over the primitive roots,
using conjugation to extract real and imaginary components.
The finite comparisons test the identities and inverse procedure.
The [proof](PLAN.md) supplies the result for arbitrary band sizes
and coefficients.

Run `python run.py 201` to regenerate.
Run `python -B experiments/201-movies/check.py --details` to verify.
