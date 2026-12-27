# 93 · Can a shadow lose a turn while the arrow survives?

[72](../72-slips/) measured the winding of a two-component field. Give the arrow a third component. Project **the same evolving ring** onto three planes. Look for a lasting loss of winding in the original plane and for a change visible in only one view. Can a common physical wavelength or a reflection symmetry explain which integers survive?

For related geometry see [Kim, Takei and Tserkovnyak on thermal phase slips](https://arxiv.org/abs/1509.00904). Their magnetic wire uses stochastic spin dynamics. Here we have a deterministic second-order wave with variable length. We supply the initial integer. We make no identification with a magnetic material.

## Equation and launches

Use a periodic line of length L = 160n and a three-component field F = (X,Y,Z).

```text
F_tt + γ F_t = F_xx + (1 − |F|²)F − μ Z e_z
γ = 1/32            k = π/80
F(x,0) = R (cos kx, sin kx, 0)
F_t(x,0) = (0, 0, ε k g(x))
```

The plane Z = Z_t = 0 recovers 72 exactly. Use R² = 1 − k² in the continuum and 1 − k̂² on the lattice, where k̂ = 2 sin(kh/2)/h. Both helices are stationary without the velocity. Center x on the ring. With s = x/40, use two pulses of equal integrated squared speed,

```text
g_even = max(0,1−s²)⁴
g_odd  = √19 s g_even.
```

The ratio of the integrals of s² (1−s²)⁸ and (1−s²)⁸ on [−1,1] is 1/19. Also test (g_odd + 0.01 g_even)/√1.0001. There is no later forcing.

## A lower bound on the full arrow

The continuum energy

```text
E = ∫ [|F_t|²/2 + |F_x|²/2 + (1 − |F|²)²/4 + μ Z²/2] dx
```

decreases at rate γ ∫ |F_t|² dx. For 2 ≤ n ≤ 6 the launch costs less than 0.75. This bound covers the smooth data and a linear interpolation of nodal positions and velocities. The latter has gradient at most k, radius at least √(1−k²) cos(kh/2), and speed at most 0.1k. At n = 7 we use only 0.01k and E < 0.87.

Let r = |F|. If r never exceeds 0.95 anywhere at some time, the potential costs at least L(1−0.95²)²/4. Otherwise reaching a minimum m below 0.95 on a closed path costs at least √2 ∫ₘ^0.95 (1−r²) dr by the gradient and potential inequality of 72. It follows that **r > 0.12** for n ≤ 6 and **r > 0.04** at n = 7, throughout any continuous energy-dissipating evolution with these data. This proves a statement about a continuum evolution. The finite grid needs a separate check.

For μ ≥ 1 the potential is at least (1 − X² − Y²)²/4. The extra terms are (μ − 1 + X² + Y²) Z²/2 + Z⁴/4. Thus the same argument protects the **xy radius** and its winding for μ ≥ 1. This proof concerns the xy projection specifically.

## Exact control with uniform velocity

As a separate continuum example, set g = 1, ε = 0.01 and μ = 0.5 k². The field stays of the form (A cos kx,A sin kx,Z). Set r = Z/A, J = A Z′ − Z A′. While A is positive,

```text
r′ = J/A²              J′ = (k² − μ) A² r − γ J.
```

Let e be the starting energy per length and a,b = 1 ∓ 2√e. Energy gives a ≤ A² + Z² ≤ b. Until r reaches r* = 1/√3, both r and J are nonnegative. Compare from below with r′ = J/b and J′ = (k²−μ) a r/(1+r*²) − γJ. The replacement has nonnegative off-diagonal entries and a positive growing exponent. With J(0)>0 it reaches r* in finite time. A cannot reach zero first. As r passes r*, the projected ellipse (X/2 − √3 Z/2,Y) loses all n turns while the xy winding is still n. Check the time bound with a numerical integration of the two amplitudes. This exact example leaves open what a localized launch can do to **xy itself**.

## Predictions before the simulation

1. A transverse Fourier mode of wavenumber q obeys the linearized equation z″ + γ z′ = (k̂² − μ − q̂²) z. Use the same centered time recurrence as the main solver, with the initial velocity coefficient computed directly from the launch. For g_even track mean Z (q = 0). For g_odd track twice the mean of Z sin(2πx/L) (q = 2π/L). Compare the first |coefficient| ≥ 0.01 on the same step clock. For ε = 0.01 on the two main grids require the same crossing decision and a time within 5% wherever predicted. Score unstable growth and eventual winding change separately.
2. The odd launch has the reflection (X,Y,Z)(−x) = (X,−Y,−Z)(x). It excludes the constant Z mode. At μ = 0.95 k² the first allowed mode should grow for n = 5,6,7 and decay for n = 2,3,4. At μ = 0.90 k² the split among the main counts should be between 3 and 4. These cuts depend on ring length. Compare each prime with the adjacent composites. A change between neighbors alone gives no evidence for a prime rule.
3. With the odd symmetry, both spatial fixed points remain on the X axis. The full arrow cannot vanish, so the signs there cannot change. Thus **any resolved xy winding keeps the parity of n**. Off those points a transverse crossing has a reflected crossing with the same winding sign and opposite Z. Predict equal total signed counts at the two poles and zero signed spherical sweep, within 10⁻⁶ hemispheres. Reversing the vertical velocity instead should preserve the xy history, exchange the two tilted views and reverse the signed area. Test the effect of a shifted mesh and the small even admixture without assuming that the odd rule survives.
4. **Primary dynamical test.** At μ = 0.5 k² and ε = 0.01 predict a smaller final absolute xy winding for both localized pulses at all four main counts. Require a resolved result, a nonzero full field throughout and a recovered xy projection with minimum spatial chord above 0.5 throughout the last quarter of the run and no further xy slips in that quarter. Require the same final integer on both main grids and h = 1/4. For a stronger claim of complete erasure require zero final winding and report failures, including the parity obstruction. At μ = 1 require no xy change. At μ = 0 an apparent loss as all projected amplitudes vanish would fail the recovery rule.
5. **Different shadows.** Also project onto (X cos θ − Z sin θ,Y) for θ = ±60°. For each main test in item 4 seek an instant with two different windings, both with minimum projected spatial chord above 0.1. Require this on all three grids. Count finite-time changes and final differences separately. These projections are related views.

## Grid and run matrix

Use centered damped stepping as in 72 with h = 1 and 1/2, d = 0.4h, x = (j + 0.5)h − L/2. The pitch has 160 or 320 cells. Keep arithmetic symmetric for the two neighboring sites. At each h take n = 3,4,5,6, both pulse shapes and ε = 0.01.

| μ | End time |
| --- | ---: |
| 0 | 3,072 |
| 0.25 k² and 0.5 k² | 4,096 |
| 0.90 k² | 12,288 |
| 0.95 k² | 32,768 |
| k² and 1.1 k² | 4,096 |
| 1 | 2,048 |

At 0.5 and 0.95 times k², with the same respective end times, add these comparisons. Keep the baseline values for all unspecified settings. These give 280 trajectories including the main tests.

* Use ε = 0.001 and 0.1. Separately reverse ε to −0.01 at n = 5,6.
* Use the mixed pulse on both grids. Separately use offset 0.125 in place of 0.5 for h = 1/2 on both pure pulses.
* Use h = 1/4. Separately use d = 0.2h at h = 1/2 for n = 5,6.
* Extend to n = 2 and 7 on both main grids. These two counts are outside the primary test.

## Checks on every space–time cell

* For each cell, project all four vertices onto the full unit vector at its earlier left vertex. The smallest dot product bounds the norm throughout any convex interpolation, including bilinear and either triangulation. Require a minimum above the applicable continuum floor by at least 10⁻⁸. Save the weakest cell. Check the discrete half-step energy ledger with work and nonlinear residual and the conserved zero xy charge under damping to 10⁻⁶.
* Read each projected winding on every step. Count oriented zeros on both space–time triangulations as in [72](../72-slips/). Edges or diagonals within 10⁻⁸ of projected zero make that view unresolved from that step. Require exact agreement between the net signed slips and the change of winding at every resolved step. Keep the full-field test going even if one view becomes ambiguous. Classify each slip by the sign along the view normal at the interpolated zero. Save the four full vectors for each event patch. Include disagreements and unresolved runs in denominators.
* Compute the point closest to the origin on each projected segment using the displacement vector and a parameter clamped to [0,1]. An earlier endpoint test can lose precision for nearly coincident vectors. Check such an example, coincident and antipodal points, collinear vectors, and an interior minimum before the simulation.
* Independently sum the signed spherical area traced by the normalized vectors. Use the orientation (time,position) on the space–time grid. For unit vectors a,b,c define Ω = 2 atan2(det(a,b,c), 1+a·b+b·c+c·a), the oriented [triangle solid angle](https://doi.org/10.1109/TBME.1983.325207). Let H be the sum divided by 2π. For each view with oriented unit normal p set C = W − Σ Ω(p,a,b)/(2π) around the spatial ring. With Q₊ and Q₋ the signed slip sums through the poles ±p, check both identities

```text
ΔW = Q₊ + Q₋          H + ΔC = Q₊ − Q₋.
```

The edge contributions of the spherical caps cancel internally except at the pole opposite p, where a turn contributes 4π. Require the second identity within 10⁻⁶ at the saved times. A sweep of one signed hemisphere per lost turn requires the endpoint correction to be negligible and all net slips through one pole. Test these conditions instead of assuming them.
