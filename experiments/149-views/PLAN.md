# 149 · What do near-coincident views cost?

[141](../141-atoms/) gave a sharp answer with exact complex measurements.
Here the questions are how much a small measurement error can conceal
and what signed information survives without a common phase reference.
All measurements below are ideal mathematical operations. The study
presupposes the angular model and does not propose an atomic detector.

## The norm of the inverse measurement

As in 141 take the spatial shell n at a radius avoiding radial nodes.
All functions are combinations of spherical harmonics through degree
d=n−1, equivalently polynomial restrictions of degree at most d. Place
n distinct great circles through the north and south poles. Each meridian
plane gives two opposite azimuths at every height. Measure the full complex
field on each circle in a common phase convention.

Use n planes with slopes t_j=j/p, j=0,…,d, in the xy projection. Let
M be the maximum over nonzero fields of

    largest magnitude on the sphere / largest magnitude on these circles.

This is the worst amplification of an error field within the model space.
The same bound applies to differences of two unrestricted amplitude
fields. It does not assume a unit-normalized wavefunction, a distribution
of hardware errors, or any particular fitting algorithm.

### Lower bound

Use the homogeneous polynomial

    F(x,y,z) = (1/d!) Σ_{j=0}^d binom(d,j) ∏_{0≤h≤d,h≠j} (p y − h x).

In plane j, F=(−1)^(d−j) x^d. Its maximum measured magnitude is exactly
one, reached on the first plane. But at (0,1,0) its value is

    L_d = (2p)^d/d!.

Thus M ≥ L_d. This field alternates signs where it is sampled and combines
the separate contributions with the same sign where it is hidden.

### Upper bound

Fix a height z and write the field as a function of azimuth θ. Taking the
half sum and half difference of opposite azimuths separates even and odd
powers of (cos θ, sin θ). Each part is bounded by the maximum measured
magnitude at the sampled directions. Multiply terms by powers of
cos² θ + sin² θ to obtain homogeneous parts of degrees D=d and D=d−1.
This reasoning uses opposite azimuths at the **same** height.

Each degree-D part H is determined by slopes j/p with j=0,…,D. Apply
ordinary polynomial interpolation to H(1,t). Its j-th value is the
measurement of this part multiplied by (1+t_j²)^(D/2). On returning
to the unit circle the interpolation multiplier is

    ∏_{h≠j} (sin θ − t_h cos θ)/(t_j − t_h).

Each numerator has magnitude at most √(1+(D/p)²). The absolute product
of denominators is j! (D−j)! / p^D. Summing the resulting bounds gives

    L_d ≤ M ≤ U_d + U_{d−1},   U_D = (1+(D/p)²)^D (2p)^D / D!.

For fixed n≥2 the upper and lower bounds have ratio tending to one as p
increases. Predict M exceeds two trillion at n=8,p=100 and the bound
ratio is below 1.01 at p≥1,000 for every tested n. Use n=2,…,8 and 12
and p=1,10,100,1,000,10,000. Verify F on all sample planes and at
(0,1,0) by exact arithmetic. Check the interpolation coefficients on
every monomial, with the upper bound computed independently.

## Uniform meridians

Use k planes at azimuths πj/k, j=0,…,k−1. Define the measured mean square
by averaging over their 2k azimuths and integrating each ray uniformly
in z from −1 to 1, with the height integral divided by two. Equal steps
in arc length would use a different measure.

At each height the squared modulus has frequencies through 2d. The
sample average keeps exactly the frequencies divisible by 2k. For
k≥n this leaves just the constant term. Thus the measured mean square
equals the spherical mean square **exactly**. This statement uses a
different norm from the clustered-view bounds.

For k=1,…,n+1 count ordered pairs of distinct frequencies in −d,…,d
with equal sampled phase sequences. Predict none at k≥n, exactly two
at k=n−1, and at least one whenever k<n. As a control, evaluate
Im((x+iy)^d). Its spherical mean square is

    (1/4) ∫_{−1}^1 (1−z²)^d dz.

Predict zero measured mean square precisely when k divides d. In every
other case it should agree with the spherical value. This control need not
expose every insufficient set of planes.

## Can intensity reveal the sign?

On a nonvanishing latitude restrict to a pure mode A exp(i m θ). As in
141 an intensity profile alone cannot determine the sign, even with all
angles available. Normalize the constant magnitude to one. At N equally
spaced points let v be one value and w its next neighbor in a known
direction. In addition to individual intensities, consider the coherent
pair measurements

    R = |v+w|² = 2(1+cos(2πm/N)),
    Q = |v+i w|² = 2(1−sin(2πm/N)).

The quarter-turn explicitly supplies an orientation. These two extra
measurements require coherence between neighboring samples. Adding the
two intensities separately would lose the cross terms.

For every m from −d to d compare all possible m′ at N=2d,2n and 4n.
Use exact equalities of angles modulo one turn. Predict that R alone
always ties opposite indices, Q alone identifies the sign for every
nonzero m at N=2n but can lose the magnitude, and at N=4n Q alone
identifies m. At N=2n the pair (R,Q) should identify m, while at N=2d
the two extremes ±d should remain tied even together. Check also that a
vanished mode provides no phase information. At n≥3 the degree-two
m=±1 equatorial example gives v=w=0 for both signs, before normalization.

Store `stability.csv` with exact lower and upper bounds, `uniform.csv`
with the alias counts and mean squares, and `phase.csv` with the pure
mode ambiguities. An independent checker should test each comparison,
including the effect of oppositely directed indices. Any disagreement
rejects that prediction. No atomic energy splittings or physical noise
levels are inferred.
