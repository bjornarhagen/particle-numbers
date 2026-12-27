# 161 · Can a launch delay relaxation for arbitrarily long?

Use one of the engineered continuum launches of [147](../147-continuum/PLAN.md). Keep the length L=216 and damping γ=160. Activate just the first packet, at 0≤x≤96, with positive orientation. Elsewhere T=1. In the packet write y=x/96 and set

    T(x) = exp(2πi(35y⁴−84y⁵+70y⁶−20y⁷)).

For s∈[0,1] take

    u_tt + 160 u_t = u_xx + f(u),     f(u) = (1−|u|²)u,
    u(0,x)=1,      u_t(0,x)=160s(T(x)−1.01).

The family has the reflection symmetry u(t,96−x)=conj(u(t,x)) by uniqueness. In particular u(t,48) and u(t,156) are real. Use unnormalized spatial L² norms and the real inner product on complex numbers. Use [138's continuum energy and global existence](../138-refine/README.md#smoothness-and-the-reach-of-the-pulses),

    E = ∫ [|u_t|²/2 + |u_x|²/2 + (1−|u|²)²/4] dx,    E′=−160 ‖u_t‖².

## Claims to challenge

1. There is a critical s* strictly between .01 and .995 with E(t,s*)≥.939 for **every** t≥0. For every s<s* the wave eventually has permanent winding zero and converges in H¹×L² to the state (+1,0). Here H¹ includes both the spatial profile and its derivative in L².
2. For every integer n≥1 set sₙ=s*−10^(−6−n). Then E(t,sₙ)>.85 for every t≤368n from launch. Each of these waves still converges to (+1,0). Thus the delay cannot have a finite upper bound even on this one side of s*. We do not claim to know s* numerically.
3. At each t≥.075 there is some launch in this family with u(t,48)=0. This parameter is allowed to depend on t. No zero at a specified time is claimed for s* itself.
4. Shifting the sₙ trajectories to their first energy level .85 admits a subsequence converging on every bounded time interval to a nonstationary solution defined for **all real times**. Its future tends to (+1,0). In its remote past every accumulation point is stationary with energy at least .939. No uniqueness of the limiting orbit or of such past stationary profiles is claimed.

These are analytic predictions. The proposed arguments precede the arithmetic tests below. The claims concern this continuum flow. None of the grid time-stepping or spatial interpolation rules are used.

## The barrier on length 216

A point of the continuum curve reaching zero requires energy above .939. Suppose there is a zero and put R=max|u|. For R≥.95 the two paths from zero to .95 each pay the radial cost of [138](../138-refine/), using |∂ₓ|u||≤|uₓ| almost everywhere. The total cost is at least

    √2 (.95−.95³/3) > .939.

For R≤.95 use the [156 refinement](../156-persist/PLAN.md#a-radial-barrier-on-the-shorter-ring) at the actual length 216. Put b=1−R². Keep 54b² of potential energy in reserve, then pair the remaining potential with the gradient by the arithmetic-geometric mean inequality. With a=1−r²≥b, √(a²−b²)≥a−b²/a gives

    E ≥ 54 b² + √2 ∫₀ᴿ √((1−r²)²−b²) dr
      ≥ √2(R−R³/3) + (54−√2 ∫₀ᴿ dr/(1−r²)) b².

The last integral is at most .95/(1−.95²)<10. The coefficient of b² exceeds √2. Now

    b²−(2/3−R+R³/3) = (1−R)²(3R²+5R+1)/3 ≥ 0,

so E≥2√2/3>.939. All radial estimates integrate along continuous spatial arcs, with no assumption that the radius is monotone. Thus once E<.939, winding and the signs at the reflection axes are defined and constant thereafter.

## Uniform short-time and amplitude bounds

Use the continuum calculation in [147](../147-continuum/PLAN.md#a-bound-starting-from-the-continuum-launch) with free reference

    w = 1+s(1−exp(−160t))(T−1.01).

The new reference is a convex combination of 1 and the old reference. All its size, gradient, curvature and speed bounds therefore apply unchanged. Through τ=.075 the error estimate of 147 gives |u|≤1.1, ‖u−w‖∞<.066 and ‖u−w‖<.013. At τ the kinetic and gradient cost together are below (.821+.07)². The potential costs at most 54 everywhere in the family, so E<55 thereafter. At these energies some point has radius below 2. Reaching 6 and returning costs at least √2 ∫₂⁶(r²−1) dr >55. Thus |u|<6 at **all** times.

For s≤.01 the reference w at τ differs from 1 by at most .0201. For s≥.995 it differs from T by at most .01+2.01(.005+10⁻⁵), using exp(−12)<10⁻⁵. Both are below .0202. Hence u is within .09 pointwise and within .31 in L² of its target. Straight interpolation of the two spatial curves preserves winding. The total energy is below (.821+.07)²+(2.1 × .31/2)²<.939. The two endpoint intervals have permanent winding 0 and +1 respectively, with opposite signs at x=48 from τ on.

## Why one more decimal place forces more delay

For the difference e between two launches s and q use the shifted energy of [156](../156-persist/PLAN.md#an-error-norm-that-uses-the-damping) with parameters based on the actual damping here,

    z=e_t+80e,     Y²=‖z‖²+‖e_x‖²+6400‖e‖².

The derivative of f+12800I on the radius-six disk has eigenvalues 12801−r² and 12801−3r², both between zero and 12801. Pair the difference equation with z and integrate by parts to obtain

    (Y²)′/2 ≤ −80Y² + 12801 ‖z‖ ‖e‖ ≤ Y²/160.

This gives Y(t)≤4800|s−q|exp(t/160) since Y(0)≤160·2.01√216|s−q|. It proves continuous dependence at every finite time in H¹×L² and hence uniform convergence of spatial profiles by the one-dimensional embedding. The zero at x=48 for some parameter at each t≥τ follows by the intermediate value theorem.

For t≥τ compare the vectors (u_t,u_x,(1−|u|²)/√2), whose squared norm is twice the energy. Each norm is at most √110. For the first two components the joint norm of the difference is at most √2 Y by e_t=z−80e. The last component differs by at most 12Y/(80√2). The full vector difference has norm below 1.5Y when Y>0. Consequently

    |E(t,s)−E(t,q)| ≤ 16Y(t) ≤ 76800 |s−q| exp(t/160).

Let A be the set of parameters for which, at some finite time, E<.939, the winding is zero and u(t,48)>0. A is relatively open by finite-time continuity. Set s*=min([0,1] outside A). Both endpoint intervals have neighborhoods with their stated winding and sign, so .01<s*<.995. If E ever dropped below .939 at s*, all nearby parameters would have the same winding and sign from that time on. The parameters just below s* lie in A, forcing s* into A as well. Thus E(t,s*)≥.939 forever.

At t=368n and s=sₙ, the energy difference from s* is below .0768 because exp(2.3)<10. This gives E>.85, and monotonicity extends the lower bound back to time zero. More generally the time to reach .85 grows at least logarithmically in the inverse distance to s*, on its left. We will prove it is attained for sₙ. The argument needs no derivative condition at a level crossing.

## Compactness and the limiting states

We need strong convergence of both spatial derivatives and velocities along subsequences of time translates, even if the launch parameter varies. Here is a direct estimate. For v=u_x the equation is

    v_tt + 160v_t − v_xx = F,   F = Df(u)v.

There is a common initial energy bound, so both ‖v‖ and ‖F‖ are uniformly bounded using |u|<6. The modified energy

    J = (‖v_t‖²+‖v_x‖²)/2 + ⟨v,v_t⟩ + 80‖v‖²

satisfies

    ‖v_t‖²/4 + ‖v_x‖²/2 + 79‖v‖² ≤ J ≤ 3‖v_t‖²/4 + ‖v_x‖²/2 + 81‖v‖²,
    J′ = −159‖v_t‖² − ‖v_x‖² + ⟨F,v_t+v⟩
       ≤ −J + 81‖v‖² + ‖F‖²/4 + ‖F‖ ‖v‖.

The last line uses ⟨F,v_t⟩≤‖v_t‖²+‖F‖²/4. The initial J is uniformly bounded by the fixed smooth profile. Hence the translated fields and velocities stay bounded in H²×H¹, and the equation also bounds u_tt in L².

At a fixed time, the H¹ bound on each of u, u_x and u_t gives a uniform modulus of continuity in space by Cauchy–Schwarz. Thus their joint values are precompact in L² by Arzelà–Ascoli. Their time derivatives are bounded in L², so the three fields are uniformly Lipschitz in time with values in L². On bounded translated intervals a subsequence converges uniformly in time in H¹×L². Use a diagonal subsequence on increasing intervals. The equation passes to the limit in distributions, including the nonlinearity by uniform convergence in space. The integrated energy identity, including dissipation, passes by strong convergence. The compactness and continuity properties used here persist for limits by taking closures in these same spaces.

For the remote future, or the remote past of a bounded limiting solution defined on the entire time axis, energy has a finite limit. Any sequence of translates to that end has a subsequence converging on compact time intervals to a solution with **constant** energy. Dissipation forces velocity zero, so the limiting profile Q solves Q″+f(Q)=0. This is a classical equation since Q is continuous. In particular its energy equals the limiting energy. Multiplication by Q and integration give

    E(Q) = (216−∫ |Q|⁴ dx)/4 ≤ 54.

Any stationary profile of winding zero without a zero is constant of modulus one. Indeed Im(conj(Q)Q′) is constant. Its integral after division by |Q|² is zero, so it vanishes. Q has constant phase and its positive radius r solves r″=(r²−1)r. At the maximum r≤1 and at the minimum r≥1. Positive sign at x=48 therefore forces Q=1. Every parameter in A has energy eventually bounded strictly below .939. All its limiting profiles avoid zero by the barrier and inherit winding zero and positive sign at x=48. Compactness with this unique accumulation point gives convergence to (+1,0). In particular each sₙ eventually reaches .85 from above. At s* the stationary limits have energy at least .939 and cannot equal either the constant field or the unit-turn uniform twist.

## An entire trajectory from the delayed launches

Let tₙ be the first time with E=.85 for sₙ. Shift time by tₙ. Since tₙ>368n, any fixed compact interval belongs to these trajectories for all sufficiently large n. Extract a limiting solution by the compactness argument above. At time zero the limit has energy .85, winding zero and positive sign at x=48. The last two claims use the strict barrier gap, uniform convergence and the permanent labels of sₙ. They remain true in its future, so the solution tends to (+1,0). It cannot have been stationary at time zero because there is no such stationary state of energy .85. This does not require a nonzero instantaneous velocity.

If the energy limit as time tends to −∞ were below .939, the entire limiting trajectory would have the same protected winding and sign as at time zero. Its past stationary accumulation points would therefore also have to be (+1,0), contradicting the past energy bound from below by .85. Thus the past limiting energy is at least .939. This argument does not identify the past limit with the forward limit of the particular launch s*.

## Arithmetic tests and controls

Use rational inequalities for the constants above, including the [147 estimates](../147-continuum/PLAN.md#a-bound-starting-from-the-continuum-launch), the barrier, the interpolation and derivative factors. Bound exponentials by finite sums with a geometric remainder for upper bounds. Test explicit delay witnesses at n=1,2,4,8,16,32,64. For each, compare the certified slope 368 with slope 369. Predict 368 works for every n and 369 eventually fails **the same energy comparison**, leaving the actual delay open. Include as a second control the field of constant modulus one at rest. It has E=0 and therefore cannot supply the high-energy accumulation profile.

Retain the rational margins and delay comparisons. Independently verify all inequalities. Failed inequalities withdraw the relevant bound. The logical implications, compactness and passage to the limit need mathematical review in addition to checking the arithmetic.
