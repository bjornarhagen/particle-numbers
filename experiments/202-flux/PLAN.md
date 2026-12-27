# 202 · Can threading one flux quantum force the ring to switch turns?

**Prediction.** On a ring of length L≥25 in the continuum wave below, start at field one and zero velocity. Sweep one flux quantum, monotonically and at any rate. The field stays nonzero and the phase winding in the original coordinates stays zero. Yet the preferred static winding changes from 0 to 1 halfway through. When the flux finally stays at one, positive damping should produce a uniform current opposite the applied flux. Zero damping should still protect the winding but need not produce a steady current.

We predict protection also for **asymmetric** initial velocities of sufficiently small energy. The work bound, rather than symmetry of the initial state, is the main test. All computations here test analytic inequalities. We use no trajectories or experimental data to choose a sweep rate.

## What transfers from the cold-atom models?

[Altman et al., Eqs. 3–5](https://arxiv.org/pdf/cond-mat/0411047#page=2) treat the order parameter of lattice bosons near a superfluid to Mott-insulator transition. At commensurate filling, after the scaling in [175](../175-modes/PLAN.md#a-connection-with-an-existing-physical-model), their undamped equation restricted to one coordinate is our wave at γ=0 and A=0. A spatially uniform vector potential adds a phase twist around a ring. For example, [Cominotti et al., Eqs. 1–2](https://arxiv.org/pdf/1409.1835#page=2) consider interacting bosons under a dimensionless flux, with crossings at half integers in the barrier-free case. Their many-body Hamiltonian and energies differ from ours.

We **propose** the following driven classical field on 0≤x≤L with periodic boundary conditions and smooth initial data. Use a fixed gauge with no scalar potential, no spatial obstacle and a uniform externally prescribed vector potential A(t). Its continuous piecewise C¹ path is eventually constant. Take constant γ≥0.

    G = 2π/L,       A(t)=G Φ(t),       D=∂ₓ−i A(t),
    u_tt + γ u_t = D²u + (1−|u|²)u,
    E = ∫ [|u_t|²/2 + |Du|²/2 + (1−|u|²)²/4] dx.

At fixed A the substitution v=exp(−iAx)u reduces the equation to [170](../170-settle/) with boundary multiplier exp(−2πiΦ). At integer Φ this is still periodic. At varying A the substitution produces terms involving A′, so treating the evolution as a succession of static gauge changes would be unjustified. The explicitly driven equation above is an additional modeling hypothesis. Neither the cited static ring Hamiltonian nor the zero-flux wave establishes that a specific experimental ramp implements it. A rotating barrier also exerts a spatially nonuniform force. Arbitrary sweep speed here is mathematical, with no assertion that a fast experimental sweep stays in a low-energy effective regime.

[Eckel et al.](https://arxiv.org/abs/1402.2958) measured hysteresis using a rotating repulsive perturbation. [Kumar et al.](https://arxiv.org/abs/1608.02894) observed a temperature dependence of persistent-current decay and critical velocity. [Polkovnikov et al.](https://arxiv.org/abs/cond-mat/0412497) study thermal and quantum phase slips below the mean-field instability. None of those mechanisms is included by adding deterministic drag γ alone. Observing a slip while satisfying the conditions below would challenge the applicability of this model to that system.

## What the winding measures

For a nonvanishing field write m for its integer phase winding. Its integrated phase gradient relative to A, divided by 2π, is m−Φ. This need not be integer. Shifting Φ by an integer n and multiplying u by exp(i n G x) shifts m by n, preserving m−Φ and the current density j=Im(conjugate(u)Du).

At fixed flux there is a uniform stationary twist in sector m whenever |κ|<1 for κ=G(m−Φ). It has

    u=√(1−κ²) exp(i m G x),    E/L=κ²/2−κ⁴/4,    j=κ(1−κ²),

up to constant phase. The global minimizer uses the nearest integer to Φ. Indeed if a is the spatial mean of |u|² and k is the smallest |κ| over all integers, Fourier expansion and Jensen's inequality give E/L≥k²a/2+(1−a)²/4. Equality at the minimum requires a=1−k², constant modulus, and Fourier support only at the nearest integers. Here k≤π/25<1. At a tie a sum with both coefficients nonzero has nonconstant modulus. Thus there are two minimizing twists at each half integer, with opposite currents.

An evolving wave need not follow this minimum. At Φ=1 a wave that retained m=0 has relative winding −1. If the flux then stays fixed and E≤.939, multiplication by exp(−iGx) places it in the periodic setting of 170. For γ>0 the convergence theorem there gives final current −G(1−G²). For γ=0, consider the exact constant-in-space solution a(t) starting at a=1, a′=0 and A=0. It satisfies a″=(1−A²−a²)a. For a sufficiently quick continuous linear ramp to G, the endpoint tends to (1,0) as the duration tends to zero, since the acceleration stays bounded locally independent of ramp duration. At fixed A=G the scalar potential (a²−1+G²)²/4 then has conserved scalar energy strictly between 0 and (1−G²)²/4. This yields a periodic positive oscillation, so j=−G a² is not steady.

## The work done by a sweep

Let V(t)=∫₀ᵗ |A′| dt be total variation so far, in units of inverse length. Put e=E/L and J=∫ j dx. Integration by parts, Cauchy–Schwarz and Jensen give

    E′ = −γ∫ |u_t|² dx − A′ J,
    |J|/L ≤ √[2a(e−(1−a)²/4)] ≤ √[2e(1+2√e)].

The final inequality uses a≤1+2√e. It follows that

    √(1+2√e(t)) ≤ √(1+2√e(0)) + V(t)/√2.                 (1)

One can differentiate at positive e and extend by continuity from the last zero if needed. This also gives the finite-time energy bound for continuation of the smooth solution. On finite time intervals A is bounded. Thus |u_x|≤|Du|+|A||u| and the estimate for a control the ordinary H¹ norm, which bounds the cubic's derivative in one dimension. The usual wave energy estimates for spatial derivatives then continue the local solution.

For initial E=0 and V≤G this gives

    E(t) ≤ (2π²/L) (1+π/(√2 L))².

The right side decreases with L. Check it is below .939 even at L=25. A profile meeting zero would require more, by the radial bound in 170 since |∂ₓ |u||≤|Du| almost everywhere. Equivalently use the [arch lower bound](../173-arch/PLAN.md#the-least-cost-of-a-zero) on the periodic radius. This use of the energy bound is strict relative to the arch. The smoothness argument at equality in 173 might fail with a twisted boundary condition. Thus every partial sweep obeys the no-zero claim including any waiting intervals.

## How much asymmetry or backtracking can this tolerate?

Maximize 2a(e−(1−a)²/4) over a≥0 with e≥(1−a)²/4. The maximum occurs at a=1+b² where

    b≥0,      e=b²/2+3b⁴/4,      b²=(√(1+12e)−1)/3.

Indeed differentiation gives e=(3a²−4a+1)/4. Choose the larger root, the sole positive maximum for e>0. Its value gives |J|/L≤b(1+b²). Since de/db=b(1+3b²), integrating yields

    F(e(t)) ≤ F(e(0)) + V(t),      F(e)=3b−2 atan b.     (2)

Again extend from positive e by continuity. For E₀≤.939 an initial energy allowance, each of (1) and (2) supplies an inclusive sufficient bound on the **total** flux variation V/G, respectively

    C₁=√2 [√(1+2√(.939/L)) − √(1+2√(E₀/L))] / G,
    C₂=[F(.939/L) − F(E₀/L)] / G.

For example a sweep 0→1.04→1 has variation 1.08. For either bound, protection applies to arbitrary smooth initial velocities with ∫|u_t|²/2≤E₀ at u=1, A=0. It also applies to arbitrary smooth initial data within the same total energy, using their own initial winding. Failing this estimate does not imply a slip. In particular C₂ need not be a sharp threshold.

## Current maximum, finite-ring instability and an exact control

The derivative of j on a twist vanishes at κ²=1/3, also the zero of the undamped long-wave squared speed (1−3κ²)/(1−κ²) in 175. At fixed flux the same linearization uses κ=G(m−Φ) and q=Gℓ, ℓ a positive integer. Its restoring matrix has positive trace 2(q²+1−κ²) and determinant

    q² (q²+2−6κ²).

Thus there is a growing nonconstant linear mode exactly for κ²>1/3+G²/6, with equality giving a zero restoring eigenvalue. Positive damping preserves this sign criterion because temporal roots satisfy s²+γs+λ=0 for each restoring eigenvalue λ. For γ=0 a zero eigenvalue allows linear growth in time. Here “growing” refers to exponential instability.

Even beyond that threshold an exactly uniform twist is a stationary solution. More generally u=a(t)exp(i m G x) stays in its single Fourier mode for every sweep from pure data of that mode. The real amplitude solves a″+γa′=(1−κ(t)²−a²)a for real initial a,a′. Even a sign flip gives the same winding on both nonvanishing sides. Instability, energetic preference and forced changes of winding are different tests.

## Tests and rejection

1. In `work.csv` enclose C₁ and C₂ at L=25, 8π and 216 with E₀ in {0,.005,.01,.1}. Test variations 1, 1.08, 1.1, 2, 3, 3.1, 4. For L=25 and 8π at zero seed energy expect C₁ to pass 1 and fail 1.08, and C₂ to pass 1.08 and fail 1.1. At both lengths expect C₂ to pass 1 for .005 and fail for .01. At 216 and E₀=0 expect C₂ to pass 3.1 and fail 4. Check every C₂>C₁. Record all misses. A failed inequality withdraws only that guarantee.
2. In `modes.csv` use L=8π, Φ in {0,1/2,1,7/3,12/5,3}, m=0,1 and modes ℓ=1,2,3,4. Check exact energies, current, nearest-mode status, long-wave speed squared, trace, determinant and exponential instability. Predict at m=0, Φ=7/3 a negative long-wave speed squared yet no unstable mode, and at 12/5 exactly one unstable positive mode index. Record the undamped and damped sign criteria. Test the equal-energy pair at 1/2 and the current −15/64 on the protected branch at 1.
3. In `controls.csv` check the bound (1) at 25, compare its result with the original .939 threshold and with the sharper bound on work in (2), and test the quartic maximization identities. Check invariance under simultaneous integer translations (m,Φ)↦(m+n,Φ+n) for n=−1,1,137 and reversal of current on negating m and Φ. Test the quick-ramp limiting scalar energy, the determinant at the finite-ring threshold and the stability classification above. Record the variation tests of item 1.

Require two independent implementations with exact rational or outward interval arithmetic. Use the alternating arctangent series with the next term bounding the tail, and for π the identity π=16 atan(1/5)−4 atan(1/239). This follows from the tangent addition formula with the result in the first quadrant for π/4. Verify the enclosures, integer comparisons and sign controls. An unresolved sign or disagreement withdraws that numerical conclusion. The tests concern this effective field only. They give no experimental decay rate, measured critical velocity or prediction for atom counts.
