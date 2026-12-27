# 141 · How much of an atomic shell fits on one ring?

In [93](../93-shadows/) the winding depended on the view of a field. Here
keep a complex field and change which circles we read. In [97](../97-bispectrum/)
only a few harmonics of a binary ring sometimes identified the whole
pattern. How much do complete ring readings identify on a sphere?

Use a standard atomic model as a controlled example. The omitted atomic
comparisons used previously seen data. We recorded the rank, winding and
control predictions before running the corresponding tests.

## Physical inputs

Take the spin-free nonrelativistic Coulomb model of hydrogen, fixing the
nucleus and working in atomic units. The principal number n gives energy
−1/(2n²). Its spatial modes have angular degrees ℓ = 0,…,n−1 and magnetic
indices m = −ℓ,…,ℓ. See the [hydrogen spectrum](https://people.math.harvard.edu/~ctm/home/text/class/harvard/114/14/html/hydrogen.html)
and [MIT notes on Coulomb degeneracy](https://ocw.mit.edu/courses/8-06-quantum-physics-iii-spring-2018/439fc15f7ed10dd76c69dc3f7fea600e_MIT8_06S18ch2.pdf#page=3).
Restrict a superposition at fixed n to a sphere of radius R where all the
radial factors are nonzero. Each radial factor then merely rescales a
coefficient. Use complex amplitudes with a common phase reference. This
is a mathematical restriction of wavefunctions. It presumes access to far
more information than detector counts or position probabilities.

The ring wave equation and the Coulomb equation have different dynamics.
Our connection concerns angular modes and the winding of complex values.
In particular, the scalar ring eigenmodes of −∂²/∂φ² have eigenvalue m²,
one spatial mode at m=0 and two at each positive square. This gives no
sequence of degenerate spaces with dimensions n².

## Winding tests

On a latitude z=cos θ of the unit sphere, the angular part is proportional
to (1−z²)^(|m|/2) times the |m|-th derivative of the Legendre polynomial
P_ℓ(z), times exp(imφ). See [NIST's spherical harmonics](https://dlmf.nist.gov/14.30).
Whenever the coefficient is nonzero the ring winds m times. When zero the
whole ring vanishes and its winding is undefined.

For ℓ=0,…,7 test every m at z=0 and z=1/2. At the equator predict exactly
the indices with ℓ+m even survive, because P_ℓ contains every power of the
same parity up to ℓ with nonzero coefficient. At z=1/2 predict all survive.
For each surviving mode check the polygon winding with 64 ordered samples.
Use 16 points per quadrant at angles 2 arctan(j/16), 0 ≤ j < 16, followed
by the successive quarter-turn rotations. This gives rational unit vectors.
Include zero values explicitly as undefined. A negative control uses only
eight equally spaced points. Predict that m=7 looks like −1.

The equator also constrains a superposition at **fixed ℓ**. Its values at
opposite points differ by (−1)^ℓ. For a curve avoiding zero the argument
change in each half-turn must be the same integer multiple of π with parity
ℓ. Thus its winding has that parity. At fixed n one may combine degrees of
both parities when n>1. In particular, 1+z/2 and 1−z/2 are different allowed
angular profiles with identical zero winding on every circle. Complex
conjugation also preserves intensity while reversing winding.

## Prediction for any number of views

Read the **whole complex function** on each of k distinct great circles.
The prediction for the number of independent complex coefficients they
determine is

    rank = n² − max(n−k,0)².

On one circle this gives only 2n−1, the Fourier modes with |m|≤n−1.
The n-th distinct circle should add exactly one final coefficient. Even
putting all the circles through the same two points should preserve this
count. Repeating one view should keep the rank at 2n−1.

Here is a proposed proof. A degree-ℓ spherical harmonic is the restriction
of a homogeneous harmonic polynomial of degree ℓ. Multiply by suitable
powers of x²+y²+z², equal to one on the sphere. Every angular function
in this shell is then a sum of two homogeneous polynomials of degrees
n−1 and n−2. Negative degrees denote a zero space. The two parts have
opposite parity and can be separated by reading antipodal points. Each
homogeneous polynomial vanishing on the unit sphere vanishes everywhere
by scaling. Thus the dimension of this larger-looking space is

    n(n+1)/2 + (n−1)n/2 = n².

The n² orthogonal spherical harmonics fill it. Vanishing on one great
circle forces each part to vanish on its entire plane by scaling. Each
polynomial is therefore divisible by the plane's linear equation, as
seen by choosing that equation as a coordinate. Distinct such factors
divide jointly. The two degrees remaining after removing all k factors
are n−1−k and n−2−k. This gives the missing dimension above. The same
argument constructs indistinguishable fields when k<n.

Check n=1,…,8, k=1,…,n+1. For j=0,…,k−1 take normal vectors (1,j,j²),
then (1,j,0), then k copies of (1,0,0). Use exact ranks of plane
substitutions and an independent evaluation at rational plane vectors.
Explicitly break the radius assumption at n=2. The two radial factors are
proportional to (2−R)exp(−R/2) for 2s and R exp(−R/2) for 2p. They solve
the radial Schrödinger equation at energy −1/8. At R=2 predict two
distinct circles recover three spatial coefficients and miss the fourth
even with unlimited further circles.

## Scope of this edition

This is a partial study. The public driver and checker cover modes and shell ranks.
The comparison with hydrogen energies and ground configurations is withheld, including its
data, tests and numerical results. See the [source notes](../../ATTRIBUTION.md#data-omissions).
Run `python run.py 141` and `python -B experiments/141-atoms/check.py` at the project root.
