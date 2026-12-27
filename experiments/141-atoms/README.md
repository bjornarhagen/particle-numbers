# 141 · What can a ring see of an atomic orbital?

**A ring can read the signed magnetic quantum number of a pure angular
mode. It can miss that mode completely if the ring lies on a node.** An
ideal hydrogen shell with principal number n has n² spatial modes. One
great circle of complex wave values reveals only 2n−1 independent
coefficients. Read n distinct great circles and all n² can be recovered,
even if the circles all pass through the same two points.

This result assumes exact complex amplitudes with a common phase reference
and a suitable radius. There is no atomic detector in the experiment.
Counting winding alone loses much more information.

## What makes the integer

In the [ideal Coulomb model of hydrogen](https://ocw.mit.edu/courses/8-06-quantum-physics-iii-spring-2018/439fc15f7ed10dd76c69dc3f7fea600e_MIT8_06S18ch2.pdf#page=1)
the spin-free spatial energy depends only on n. It is −1/(2n²) in atomic
units. Each allowed [angular mode](https://dlmf.nist.gov/14.30#E1)
has a degree ℓ from 0 through n−1 and an integer m from −ℓ through ℓ.
Around the axis the wave has a factor exp(i m φ). If the remaining
factor is nonzero, walking around this circle makes the complex arrow
turn m times.

This is the same winding operation used on the [wave ring](../72-slips/).
A nonvanishing pure mode has this simple reading because we chose the
axis defining m. A superposition need not have a single magnetic quantum
number. The angular factors also occur in the [transition test](../143-lines/).

Of 64 angular modes through ℓ=7, **28 vanished everywhere on the equator**.
All 64 were visible at polar angle 60°. The reason for the first result is
parity. At the equator the relevant derivative of the Legendre polynomial
vanishes exactly when ℓ+m is odd. A vanished mode has undefined winding
there. For each visible mode, 64 samples gave winding m. With only eight
equally spaced samples, +7 turned into −1 because the samples of these
two modes coincide.

## Why the number of rings is exactly n

Choose a sphere around the nucleus at a radius where no radial factor
of this shell vanishes. The angular functions on it have degrees through
n−1. Their total dimension is

    1 + 3 + 5 + … + (2n−1) = n².

For n=3 the s, p and d modes contribute 1, 3 and 5 coefficients. On the
equator only five distinct Fourier frequencies remain. Even two visible
modes, s and d with m=0, contribute to the same constant around the ring.

| Principal number n | Spatial modes | One circle | Two circles | Three circles | Four circles |
|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | 1 | 1 | 1 |
| 2 | 4 | 3 | 4 | 4 | 4 |
| 3 | 9 | 5 | 8 | 9 | 9 |
| 4 | 16 | 7 | 12 | 15 | 16 |

The entries count independent complex coefficients determined by the
specified number of **distinct** great circles. A full ring means we know
the complex function everywhere along the circle.

The key to the [proof](PLAN.md#prediction-for-any-number-of-views) is to
describe what vanishes. On the unit sphere the shell can be represented
by two homogeneous polynomials, of degrees n−1 and n−2. Antipodal values
separate the two parities. If a field vanishes on one great circle, both
polynomials contain its plane's linear equation as a factor. Each new
plane removes another degree from the possible invisible fields. After k
circles the number of missing coefficients is **max(n−k,0)²**.

For instance, in shell 3 the function xy vanishes on the planes x=0
and y=0. Its coefficient is the one remaining uncertainty after those two
views. Any third distinct great circle sees it. The [rank tests](shells.csv)
matched the formula and the repeated-view control in all 132 cases
through n=8. The proof does not guarantee stability when the views are
close together.

### Ways to lose the answer

* **Choose the wrong radius.** At two Bohr radii, the ideal 2s radial
  function is zero and the 2p function is nonzero. Even with many great
  circles only three of four spatial coefficients can be recovered.
* **Keep only winding.** The angular functions 1+z/2 and 1−z/2 on the
  unit sphere both have zero winding around every circle. One is larger
  near the north pole and the other near the south.
* **Keep only intensity.** Complex conjugation leaves every squared
  magnitude unchanged. It reverses winding. A pure +m and its conjugate
  −m are indistinguishable by intensity, even on the entire sphere.

## Scope of this edition

This is a partial study. The public driver and checker cover modes and shell ranks.
The comparison with hydrogen energies and ground configurations is withheld, including its
data, tests and numerical results. See the [source notes](../../ATTRIBUTION.md#data-omissions).
Run `python run.py 141` and `python -B experiments/141-atoms/check.py` at the project root.
