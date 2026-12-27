# 205 · Can a rotating weak link leave the winding unchanged?

[202](../202-flux/) assumed a uniform drive in a nonlinear wave equation. A rotating repulsive potential acts locally. Here we change to a different equation in which passage to the rotating frame gives a uniform vector potential **and** leaves a localized barrier. We predict a no-slip regime for arbitrary ramp durations, even with time-dependent barrier strength.

[Wright et al.](https://arxiv.org/abs/1208.3608) observed phase slips induced by moving a weak link in an annular sodium condensate. [Pérez-Obiol and Cheon](https://arxiv.org/pdf/1907.04574#page=2) analyze stationary 1D Gross–Pitaevskii solutions with a rotating point barrier. [Pérez-Obiol, Polo and Cheon](https://arxiv.org/pdf/2007.11243#page=1) discuss ramping a link from rest and raising one already in motion. We study a smooth finite-width barrier and a sufficient dynamical inequality. We do not fit any of these data.

## Assumptions and units

Assume a thin uniform ring of radius R, a single coherent classical field, repulsive 1D coupling g, particle mass M, and fixed particle number N with mean line density n=N/(2πR). In lab coordinates, with arc length z and physical time T, use

    iℏΨ_T = −ℏ² Ψ_zz/(2M) + (g|Ψ|² + U)Ψ,       ∫ |Ψ|² dz=N.

A 1D approximation requires transverse motion to remain frozen, with thermal and interaction energies small relative to the excitation gap and negligible transverse excitation by the drive. A coherent mean-field approximation further requires weak interactions and control of phase fluctuations around the ring. See [Petrov, Shlyapnikov and Walraven](https://arxiv.org/pdf/cond-mat/0006339#page=1) on why tight confinement does not imply phase coherence. We assume these conditions. The model excludes vortices crossing a finite transverse width, thermal activation, quantum tunneling, atom loss and dissipation. Formal limits of narrow barriers or fast ramps may lie well outside the physical approximation.

Set μ=gn, ℓ=ℏ/√(2Mμ), x=z/ℓ, t=μT/ℏ, L=2πR/ℓ≥25, and ψ=exp(it) Ψ/√n. Take U/μ=a(t)V(x−s(t)), where V≥0 is periodic C², 0≤a≤1, and s is a lifted displacement. Use continuous piecewise C¹ strength and speed c=s′. Then

    iψ_t = −ψ_xx + (|ψ|²−1+aV(x−s))ψ,      ∫ |ψ|² dx=L.
    G=2π/L,   A=c/2=GΦ,   Φ=Ω/Ω₀,   Ω₀=ℏ/(MR²).

Here Ω=(ℓμ/(Rℏ))c is the barrier's angular velocity. One unit in Φ is a **speed increment**, unrelated to how often the obstacle has circled the ring.

In the rotating coordinate y=x−s(t) put u(t,y)=exp(−i∫₀ᵗ A² dt) ψ(t,y+s(t)). Translation adds i c u_y to the equation. The extra uniform phase adds A² u. Hence with D=∂ᵧ−iA,

    i u_t=−D²u + (|u|²−1+aV)u.

This transformation is exact for the stated lab equation, including varying speed. No instantaneous change to twisted boundary conditions is needed.

If the field has no zeros, its phase winding m is identical in these two frames. The lab circulation of velocity is 2πℏ m/M. The lab particle current at the corresponding point is nℏ Im(conjugate(u)u_y)/(Mℓ), and the mass current is M times that. Relative to the obstacle replace u_y by Du. The dimensionless particle current in the rotating continuity equation is 2 Im(conjugate(u)Du). Mean lab angular momentum per particle in units of ℏ is ∫ Im(conjugate(u)u_y) dy/(LG). A varying density can make this differ from m. A winding test alone does not give the instantaneous current.

## A work estimate that follows both controls

Use the [170](../170-settle/) radial energy barrier .939 for L≥25. It requires only the energy of a single profile. Define

    H = (1/2)∫ |Du|² + (1/4)∫ (|u|²−1)².

If H≤.939, then u has no zero since |∂ᵧ |u||≤|Du| almost everywhere. Energy here uses the same normalization as 170. The physical lab Hamiltonian at zero speed, including the barrier, equals 2μnℓ times (H+a∫V|u|²/2), plus the constant μN/2. We do not use the long-time relaxation theorem of 170.

Let W=V−mean(V) and B=‖W‖₂ using the spatial integral. Complete the square in the density and include the barrier,

    E = (1/2)∫ |Du|² + (1/4)∫ (|u|²−1+aW)².

This equals H+a∫V|u|²/2−a∫V/2+a²B²/4 by mass conservation. Its derivative has only explicit time terms. The wave terms vanish by the Schrödinger equation and conservation of ∫|u|². Thus

    E′ = −A′∫ Im(conjugate(u)Du) + (a′/2)∫ W (|u|²−1+aW),
    (√E)′ ≤ √(L/2)|A′| + (B/2)|a′|.

This follows from Cauchy–Schwarz and extends through zero by continuity, or by differentiating √(E+ε). These estimates also bound the H¹ norm on each finite time interval for regular data. The 1D cubic is locally Lipschitz there by Sobolev embedding, so the lab solution continues. Use regular data to justify the identities by differentiation, or approximate in H¹.

Take a launch of bare energy at most E₀, measured by H with A=0. Let

    C = √(L/2) G,
    DΦ = |Φ(0)| + ∫₀ᵗ |Φ′|,
    P = a(0) + ∫₀ᵗ max(a′,0).

Initially √E≤√E₀ + C|Φ(0)| + a(0) B/2 by the triangle inequality. At any later time √H≤√E+a B/2. Since a(0)+∫|a′|+a(t)=2P,

    √H ≤ √E₀ + C DΦ + B P.                               (1)

A single pulse 0→1→0 and a barrier initially at one that only falls both give P≤1 throughout. A monotone speed ramp from 0 to Ω₀ or starting at Ω₀ and holding it both give DΦ≤1. Once a is permanently zero we may continue the coordinate frame at the last speed regardless of the unused actuator's motion.

A separate starting condition is the zero-speed ground state for a(0)V. The constant field is an admissible trial, so its ground energy including the barrier is at most a(0)∫V/2. This gives the same starting bound √E≤a(0)B/2 at Φ(0)=0, hence (1) with zero in place of √E₀ **even though its bare energy may be positive**. A mass-constrained ground state exists by weak H¹ compactness of a minimizing sequence, strong uniform convergence of a subsequence and lower semicontinuity. Taking the modulus cannot raise the energy. A nonnegative minimizer has no zero by the stationary ODE and uniqueness for value and derivative both zero, so its winding is zero. Equality in the modulus comparison forces constant phase up to an overall choice. At integer Φ=1, multiplication by exp(iGy) sends the instantaneous zero-speed ground states to rotating-frame ground states of winding 1. Thus a protected evolving m=0 state cannot follow the ground state to that speed.

For comparison use a barrier starting at full strength, ramping only downward, with initial speed zero. For the ground state or constant launch, keeping the unshifted energy H+a∫V|u|²/2 gives the alternative

    √H ≤ √(∫V/2) + C DΦ.                                 (2)

Indeed a′≤0 gives only nonpositive work on that term. This test can benefit from very small area. Unlike (1), it is sensitive to an additive constant in V even though such a constant only contributes a global phase. We test both estimates on their common domain, and separately apply (1) to the pulse and already moving protocols.

## Uniform controls without a barrier

For V=0 at fixed A, use the exact solution exp(i m G y−iκ² t) where κ=mG−A. Removing this factor from u gives the linearized equation for deviation h,

    i h_t = −h_yy − 2iκh_y + 2 Re h.

For positive q=jG, j an integer, the real and imaginary parts give frequencies

    ω = 2κq ± q √(2+q²).

All are real. In particular an exactly uniform state at m=0 does not develop exponential growth even at high speed. The long-wave sound speed is √2 in the gas frame. For the energetic test at fixed mass use a real perturbation r cos(qy) plus i b sin(qy). The Hessian of rotating energy constrained to mass has the sign of

    (q²+2)r² + q²b² + 4κq rb.

To see the mass correction, subtract κ²∫|u|²/2 before taking the second variation at this stationary mode. The other quadrature reverses the cross term. The determinant has sign 2+q²−4κ². There is a negative direction exactly for 2|κ|>√(2+G²). Equality gives a neutral mode. Existence of a negative direction does not give a slip under conservative dynamics.

## Predictions, exact checks and failures

These inequalities apply for the whole time interval on which their right sides stay at most √.939. A failed estimate leaves the winding undecided. We chose the tests by hand using C≈.89 at L=8π and ≈.30 at 216.

1. In `barriers.csv`, take the centered periodic obstacle V=V₀ max(1−4y²/w²,0)³, using the representative nearest zero. Test lengths L=8π,216, widths w=.01,1,4,10 and heights V₀=.01,.03,.1,.15,.3,1,2. Compute ∫V=(16/35)wV₀ and ∫V²=(1024/3003)wV₀². Evaluate (1) with P=1 and E₀=0 and (2) at DΦ=1,2,3,4. Predict at L=8π and DΦ=1 that (1) alone passes at w=1,V₀=.1, and (2) alone passes at w=.01,V₀=2. Predict neither bound passes at w=1,V₀=.15 there. At L=216 and w=10 predict (1) works up to DΦ=1 for V₀=.3 and through DΦ=3 at V₀=.03. Compare the thresholds after adding the constant one to the potential at L=8π, w=1, V₀=.1.
2. In `controls.csv` test the contributions to (1) for piecewise linear protocols specified by successive (Φ,a). Use L=8π, w=1 and V₀=.1. Predict success with zero seed for (0,1)→(1,1)→(1,0), (1,0)→(1,1)→(1,0) and (0,0)→(1,1)→(1,0). Predict failure of this estimate if the second protocol is repeated twice, or if the third reaches speed 1.1 before returning to 1. For the third unmodified protocol expect success with E₀=.0005 and failure by E₀=.001. Verify algebraic moments and the effect of using a uniform barrier alone.

3. In `speeds.csv` take L=8π, Φ=0,1/2,1,12/5,17/6,3,4 and m=0,1. Test harmonics j=1,…,6. Require real frequencies and compare the long-wave, finite-ring energetic and [202](../202-flux/) exponential growth criteria separately where the latter stationary branch exists. At m=0 predict that 12/5 gives a growing mode in 202 but no negative direction here. At 17/6 expect supersonic relative speed here with no negative direction. At 3 expect a negative direction at j=1 and neutral at j=2. Test integer changes of coordinates, reversal, the lab and moving current distinction, and the angular momentum of a nonuniform interference state with Fourier amplitudes 2,1 in modes 0,1 divided by √5. The latter has winding zero and mean lab angular momentum ℏ/5 per particle at the chosen instant.

Save the individual forecast comparisons in `controls.csv`. Use exact rational or outward interval arithmetic including π and square roots in two implementations. Require agreement of bounds and signs, preserving missed forecasts. No dynamic simulation is needed. A missed prediction about the inequality does not falsify the wave equation. A verified slip within the hypotheses and a passing bound would contradict our argument. An experimental discrepancy could also arise from the scaling, preparation or validity assumptions.
