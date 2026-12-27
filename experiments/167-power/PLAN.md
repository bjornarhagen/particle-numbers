# 167 · Can phase change the permanent winding at fixed power?

[156](../156-persist/) found a permanent negative turn on a ring of length 8π. [158](../158-phase/) varied relative phase at fixed power on a shorter ring and certified two different winding magnitudes at one time. Combine those questions on the longer ring. Can a phase change alter the **permanent magnitude** and even delay relaxation for arbitrarily long?

## A family with identical frequency powers

Use the [156 equation and energy](../156-persist/PLAN.md), with θ=x/4 and 0≤s≤π/2,

    u_tt + (1/2)u_t = u_xx + f(u),      f(u)=(1−|u|²)u,
    u(0,x)=1,        u_t(0,x)=i v_s(x),
    v_s(x)=2 sin θ + cos(2θ−s).

The mean of v_s vanishes. Its spatial mean square is 5/2. Its two-point correlation at every lag y equals 2 cos(y/4)+cos(y/2)/2 by orthogonality. Hence every launch has the same initial total energy 10π and power at each frequency. A three-factor measurement distinguishes these phases. The derivative v′_s=(cos θ+cos(2θ+π/2−s))/2 has mean cube 3 sin(s)/32 by the same averaging as in 158.

At s=π/2 the family agrees exactly with the selected two-harmonic launch of 156. Its winding is −1 from T=13 on, with a normalized L² velocity tolerance of 2⁻³². This is an existing result used as one endpoint. At s=0 the initial profile is invariant under θ↦π−θ. By uniqueness this reflection persists, forcing zero winding whenever the field avoids zero. The following experiment tests whether the energy drops below .939 for this second launch too. The [barrier on length 8π](../156-persist/PLAN.md#a-radial-barrier-on-the-shorter-ring) would then exclude every later zero.

## One new continuum calculation

Translate x by 2π at s=0. The velocity becomes i(2 cos θ − cos(2θ)). Use [156's complete residual and shifted energy proof](../156-persist/PLAN.md#reference-and-full-residual) with the following changes.

* Allow Gaussian integer coefficients in units of 1/S, S=2ᵇ. Set the initial constant to S and the degree-one coefficients at modes ±1 to i S/H, at ±2 to −i S/(2H), with all other initial position and velocity coefficients zero. H is the number of steps per unit time. Round cancellation coefficients to nearest separately in each coordinate, ties up. Keep all joins exact.
* The translated reference is even. Enforce a[j,l]=a[j,−l] throughout. Thus with w=A+iB, the coefficient arrays of A,B are the real and imaginary parts of the reference array divided by S. The squared modulus polynomial is A²+B². The cubic is that polynomial times A+iB. Include every degree and mode of both products. A replay should instead conjugate and reverse spatial frequencies as in [158](../158-phase/).
* The squared modulus coefficients are real. Use their absolute values in the upper and lower bounds U,V as in 156. In the residual integral and terminal energy use squared complex moduli. Keep exactly the Y<1/4096 test of 156, the 2⁻¹²⁸ rounding step, and the terminal energy upper bound 4π(√J+6/4096)² with √J rounded upward to 2⁻⁸⁰ and π<22/7. No Fourier mode dominance is needed here. Once the energy test passes, every accepted perturbation has the same terminal winding as the reflection-symmetric launch. Indeed interpolate the initial velocities along a line segment. The same estimate applies throughout the segment. Finite-time continuity and the barrier give a homotopy avoiding zero.

Try (K,p,H,b)=(32,10,8,48), then (128,16,16,80) if necessary. Test every integer time from 8 through 24 at which the energy error tests have held continuously from launch. Stop at the first passing energy test. Retain failed tests. As in 156 use the least passing reference and its complete history to check normalized L² velocity tolerances 2⁻ʲ for j=16,24,32,40,48,56,64,72,80. Use smooth periodic perturbations, with initial position fixed. The first failed step ends that tolerance attempt. A failure of an estimate leaves the actual dynamics open.

Predict that the first reference fails, the second passes by T=16 and at least the tolerance at j=80 passes. These are separate tests. No pilot at the new launch preceded the predictions. A successful exact case alone, together with 156, would give two permanent winding magnitudes at identical power. A certified j=80 gives an explicit sign-rule control at s=2⁻⁸⁰. Its RMS velocity difference from s=0 is √2 sin(s/2)≤s/√2. Its mean derivative cube is positive, as is the mean derivative cube at s=π/2. Predict W=0 for the former and −1 for the latter, defeating any rule based only on this sign.

## A boundary between eventual outcomes

The following conclusions require a successful s=0 endpoint and the verified s=π/2 result. Use **unnormalized** spatial L² norms from here on, and the real inner product.

For all phases, E≤10π<32. At every time some point has radius below 2, since otherwise potential energy alone would be at least 18π. Reaching radius 9/2 and returning would cost at least √2 times the integral of r²−1 from 2 to 9/2, which exceeds 32. Thus |u|<9/2 at every point and time.

For two solutions with parameters s and q set e=u_s−u_q, α=1/4, m=11/2, z=e_t+αe and

    Y²=‖z‖²+‖e_x‖²+m²‖e‖².

The eigenvalues of Df+(α²+m²)I lie between A−3(9/2)² and A, where A=1+α²+m²=501/16. Their absolute values are bounded by A. The [shifted-energy calculation](../156-persist/PLAN.md#an-error-norm-that-uses-the-damping) gives Y′≤(A/(2m)−α)Y≤2.6Y, with zero residual. The initial norm Y(0)=4√π |sin((s−q)/2)| is at most 3.55 |s−q|.

Each vector (u_t,u_x,(1−|u|²)/√2) has norm √(2E)<8. Their difference has norm at most

    √(1+α²/m²+9²/(2m²)) Y ≤ 1.54 Y.

Compare their squared norms to obtain

    |E(t,s)−E(t,q)| ≤ 44 |s−q| exp(2.6t).

This calculation gives continuity at every finite time in H¹×L², and hence uniform continuity in space for the field as the parameter varies. For smooth perturbations of one launch along the earlier tolerance segment the identical argument applies to differences of the initial velocities. Their initial energies remain below 32 by the tolerance and the triangle inequality.

At every fixed time beyond both successful certificates some intermediate s must give a zero at that time, because a homotopy avoiding zero would preserve winding. The choice of s can depend on time.

Let D be the set of s for which at some finite time E<.939 and W=0. It is relatively open. Let s* be the first s outside D. Both endpoints have neighborhoods with opposite outcomes, so 0<s*<π/2. At s* energy remains at least .939 for all time. Otherwise every nearby parameter would have the same permanent winding as s* by continuity and the barrier. Parameters arbitrarily close on its left belong to D, a contradiction. This argument follows [161](../161-delay/). It neither finds the boundary numerically nor requires uniqueness.

If j=80 succeeds, s*>2⁻⁸⁰. For n≥1 define sₙ=s*−2⁻⁸⁰·10⁻ⁿ. All of these are in D. At time t=18+.88n the energy loss relative to s* is bounded by

    44 · 2⁻⁸⁰ · exp(2.6·18) · (exp(2.6·.88)/10)ⁿ.

Predict this is below .089 for every n≥1, so the energy stays above .85 through that time. Test n=1,2,4,8,16,32,64,128,256,512. As a control replace .88 by .89. Predict that this eventually fails the same comparison. A failed comparison says nothing about an upper bound on the actual delay.

## Why every launch in D converges to one constant

The axes fixing a real sign in 161 are absent at generic s. We must allow any unit complex constant. We predict convergence to a **single** constant for each s in D. Here are the extra arguments needed.

First obtain the [strong compactness used in 161](../161-delay/PLAN.md#compactness-and-the-limiting-states) for damping 1/2. With v=u_x, F=Df(u)v, both ‖v‖ and ‖F‖ are uniformly bounded. For

    J₁ = (‖v_t‖²+‖v_x‖²)/2 + ⟨v,v_t⟩/4 + ‖v‖²/16

the cross term has magnitude at most ‖v_t‖²/4+‖v‖²/16. Integration by parts gives

    J₁′ = −(‖v_t‖²+‖v_x‖²)/4 + ⟨F,v_t+v/4⟩
        ≤ −J₁/6 + ‖v‖²/48 + 2‖F‖² + ‖F‖‖v‖/4.

The inequality uses ⟨F,v_t⟩≤‖v_t‖²/8+2‖F‖². Smooth launches give a uniform initial J₁, hence a common H²×H¹ bound at all times and an L² bound on u_tt from the equation. The translates are precompact in H¹×L² on compact time intervals as in 161. Limiting solutions inherit the energy identity and all spatial bounds. Every accumulation profile in the remote future is stationary by monotonicity and dissipation. For a launch in D all such limits have energy below .939 and winding zero. The conserved spatial current of a stationary state must then vanish. The radial equation at a maximum and minimum gives radius one, as in 161. Consequently velocity and spatial derivative tend to zero in L², and the field approaches the set of unit constants uniformly in space.

To rule out drift around the circle let M(t) be the spatial mean and h=u−M. The time-dependent internal charge

    Q = ∫ Im(conj(u) u_t) dx

satisfies Q′=−Q/2 by differentiating and integrating by parts. Its initial value vanishes because the velocity has zero mean. Thus

    L Im(conj(M) M′) = −∫ Im(conj(h) h_t) dx.

At late times |M|>1/2 and every point on every segment from M to u has squared radius above 31/32. The largest eigenvalue of Df there is below 1/32. Since h has zero mean,

    ⟨h,f(u)⟩ = ⟨h,f(u)−f(M)⟩ ≤ ‖h‖²/32,
    ‖h_x‖² ≥ ‖h‖²/16

by the first nonzero frequency of this ring. Hence

    d/dt (⟨h,h_t⟩ + ‖h‖²/4)
      = ‖h_t‖²−‖h_x‖²+⟨h,f(u)⟩ ≤ ‖u_t‖²−‖h‖²/32.

The expression in parentheses stays bounded and the energy law makes ‖u_t‖² integrable. Thus ‖h‖² is integrable too. The absolute derivative of a continuous argument of M is bounded by 4‖h‖‖u_t‖/L, integrable by Cauchy–Schwarz. The argument converges and |M| tends to one. The field and velocity therefore converge in H¹×L² to a single constant phase at rest.

In particular every sₙ eventually reaches .85. Shifting each trajectory to its first such level gives a convergent subsequence on each bounded interval, by the same diagonal argument as in 161. The limit is defined for all real times, inherits Q=0, has energy .85 and winding zero at time zero, and converges to one unit constant in the future. If its past limiting energy were below .939, the entire trajectory would have protected winding zero and its past stationary accumulation profiles would all have zero energy. This contradicts the lower bound .85. Thus its past energy limit is at least .939. We do not identify the past profiles or claim any relation to the actual phase limit at s*.

## Evidence

Save the reference decisions and velocity tests in `attempts.csv`, all per-step bounds in `steps.csv`, terminal J and energy checks in `targets.csv`, and delay comparisons in `clocks.csv`. Keep only summaries of the polynomial calculations. Full replay must reconstruct the coefficients independently and verify the complete residual, both radius bounds, every join and the terminal quantities. Check the 156 endpoint against its archived decisions. The established 156 certificate is a separate dependency. Bound exponentials with rational Taylor intervals and a geometric remainder. Check all constants in the delay comparison, including derivative, amplitude and energy bounds. Numerical checks of inequalities do not replace review of the analytic implications.
