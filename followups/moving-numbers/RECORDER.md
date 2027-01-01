# A reciprocal string recorder

Experimental · 1 January 2027

**Two continuous Hamiltonian models can record the overlap of passing waves.** With zero restoring stiffness, a detector with ordinary inertia can store some of the waves' energy with a provable second-order readout error at weak coupling. A second design records an exact displacement if completely unloaded. That exact record carries no separate detector energy. Adding a restoring spring links the two designs by an explicit change of variables.

For signed integer inputs of fixed capacity, a uniform average of the first detector's velocities carries enough signal for exact rounding. An additional ideal exchange can give a moving mass both the answer and some kinetic energy.

The second design uses the geometry of signed area. This connection is built into a kinetic energy, so it tests what such a choice can do. The models provide no evidence that a natural system selects that geometry.

[Verifier](recorder.py) · [Evidence](recorder.txt) · [Predictions](#predictions-before-tests)

## What to measure

Two finite-energy wave profiles travel in opposite directions on the real line. The target at position x and read time T is

    I(x,T) = ∫ from 0 to T of f(x−t)g(x+t) dt.

With f supported on [−1,0] and g on [0,1], at T=1 this equals the full convolution at 2x. Any contributing pair of arguments a,b has t=(b−a)/2 in [0,1]. Both models are autonomous after preparation. They assume equal wave speeds, a common time variable, a detector coordinate at each point and a designed local coupling. No observer multiplies the fields during the run.

## 1. An ordinary inertial detector

Take displacements u,v for two strings and w for a line of masses with no direct coupling between neighboring detectors. Canonical momenta equal velocities. Write q=u_x−εwv. The Hamiltonian is the integral of

    H₁ = (u_t² + v_t² + w_t² + q² + v_x² + κw²)/2.

Here κ≥0 is detector stiffness and ε>0 sets the coupling. One elastic element has a preferred strain εwv. Its energy is a square, bounded below even for large amplitudes. Varying the shared energy gives

    u_tt = q_x          v_tt = v_xx + εwq          w_tt + κw = εvq.

The source of the recorded acceleration also changes the waves. Local energy satisfies ∂t H₁ = ∂x(u_t q + v_t v_x) by differentiation. There is no drive work after launch. The system is invariant under time reversal with all velocities reversed. Reciprocity here means mutual coupling through one energy. The displacements v and w use fixed references. Conservation of their combined translation momentum is not assumed.

Launch u_x=f, u_t=−f, v=g, v_t=g′ and w=w_t=0. An antiderivative of f can have different constant plateaus at infinity without costing strain energy. Initial energy is ∫(f²+g′²)dx. Measure **D=w_t(T)/ε**.

### A finite-time guarantee

For compact, continuously differentiable inputs with |f|, |g|≤1 and |g′|≤16/5, the following uniform bound holds for 0<T≤1, ε≤1/4. It also holds through T=2 for ε≤1/16.

    |D−I| ≤ κT³/6 + ε² C(T)
    C(T) = 8T³/3 + 4T⁴/3 + T⁵/15.

Here is a direct proof. On an interval where |q| and |v| are at most 2 and |v_t|≤4, the oscillator solution bounds |w_t| by 4εt and |w| by 2εt². This uses |cos|≤1 and |sin(ωt)/ω|≤t, including the limit ω=0. The forcing in v is bounded by 4ε²t². The [one-dimensional forced wave formula, §5.1.2](https://www.math.uchicago.edu/~luis/pdenotes.pdf#page=82) gives, with g evaluated at x+t,

    |v_t−g′| ≤ 4ε²t³/3           |v−g| ≤ ε²t⁴/3.

The first bound follows by integrating the maximum force along the two characteristics. The second integrates it again. Set p=−u_t. Then p_t=−q_x and q_t=−p_x−ε(vw)_t. The latter source is bounded by ε²(8t+8t²). Integrate along the characteristics for q+p and q−p to obtain, with f evaluated at x−t,

    |q−f| and |p−f| ≤ ε²(4t²+8t³/3).

All three assumed bounds improve strictly throughout the stated ranges. This closes the estimates by continuity. For completeness, the variables q,p,v_t,−v_x,v,w,w_t form transport equations of constant speeds 0 and ±1 with polynomial local sources. On a bounded set their characteristic integral equations are contractions on sufficiently short time intervals. The same estimates bound v_x as for v_t. All variables remain bounded, permitting continuation to T.

Finally D integrates vq with weight cos(√κ(T−t)). Use |vq−gf|≤2|q−f|+|v−g| and 1−cos r≤r²/2. Integration gives the claim. At T=1 the coefficient C is 61/15. For an extra unit of waiting C rises to 224/5. These bounds give no unlimited storage guarantee.

### The waves must change

If at separation the outgoing waves matched both free waves exactly, u_x v would vanish. Then q²=u_x²+ε²w²v². The free waves alone already account for all initial energy, leaving no room for nonzero detector kinetic energy. This rules out an undisturbed full output with a powered record in this model.

The second-order scale also occurs in a simple stress test. Take κ=0 and smooth compact profiles f,g both equal to 1 throughout the observation cone at x=0 through t=1. They overlap from the start. In that cone q=1−εwv, v″=εwq and w″=εvq. While 0≤q≤1 and 1≤v≤2, w is increasing with w≤εt² and v≤1+ε²t⁴/12. These keep q≥1−2ε²≥1/2 and v<2 for ε≤1/4. Thus w≥εt²/4. Also v−1≤εw(t)t²/2, so

    1−vq = εwv²−(v−1) ≥ εw/2 ≥ ε²t²/8.

Consequently 1−D(0,1)≥ε²/24. This establishes the order for the larger input class. It does not prove a matching lower bound for initially separated pulses.

## 2. An exact position record at zero load

Change the mechanics. Use coordinates U,v,z and a positive kinetic energy with the square (z_t−αvU_t)² in place of a separate z_t². In canonical momenta π, a, d the Hamiltonian density is

    H₂ = ((π+αvd)² + a² + d² + U_x² + v_x² + κz²)/2.

It is nonnegative and even in all momenta taken together. Put P=U_t=π+αvd and J=−U_x. The equations are

    z_t = d + αvP       d_t = −κz
    P_t = −J_x + α(vd)_t          J_t = −P_x
    v_tt = v_xx − αdP.

Prepare P=J=f, v=g, v_t=g′, z=d=0. For κ=0, d remains identically zero. The waves propagate freely and **z(x,T)=αI(x,T)** exactly. It stays fixed once the overlap ends. A nonzero initial d would rotate the two velocity responses through the opposite terms αd v_t and −αd P and also introduce drift in z. The preparation matters.

At each position the unloaded record obeys dz=αv dU. In the coordinate Z=z−αUv/2 this reads

    dZ = (α/2)(v dU−U dv).

This is the signed area relation in the [Heisenberg group, Le Donne §2.1](https://link.springer.com/chapter/10.1007/978-3-031-98832-5_2), with an orientation choice. When v starts and ends at zero, the trace in the (v,U) plane can close along v=0 without changing the integral. The coupling explicitly supplies this geometry. Both models put bilinear dependence into the energy law. They show how the waves and detector can act together under that law. For other endpoints the boundary term matters.

The measured coordinate is neutral. Its energy terms d²/2 and κz²/2 both vanish in this preparation. The exact record can encode a position relative to a reference. Extracting mechanical work from that position would require specifying and paying for the interaction. Suddenly attaching a load κ adds κz²/2 per unit length.

### A load connects the two designs

For κ>0 and α>0 set ε=α√κ in model 1. The following fields then solve model 2 with the same initial data in its stated variables.

    P=q         J=p         d=−√κ w         z=w_t/√κ

Keep v unchanged. For instance α(vd)_t=−ε(vw)_t reproduces the strain source, and z_t=d+αvq follows from the w equation. Substitution gives the remaining equations and equal energy densities point by point. In particular z/α=w_t/ε. This relates the wave and detector variables for the two models. It does not assert identical physical displacements or a nonsingular transformation at κ=0.

The first bound now controls the loaded position reading. Reducing κ at fixed α reduces both the load error and the energy stored in the detector for a bounded interval. Compensating by increasing α to keep α²κ fixed retains the backaction term in the bound.

## What a calibrated integer reading costs

For a concrete test let φ(s)=16s²(1−s)² on [0,1], zero elsewhere. Its derivative has magnitude at most 16/(3√3). Choose an integer capacity N≥1 and independently launch f(x)=(m/N)φ(−x) and g(x)=(n/N)φ(x) for signed integers |m|,|n|≤N. The center integral at time 1 equals (128/315)mn/N².

Take α=1 and κ=1/(64N²) in model 2. Multiply the measured z by 315N²/128 and round to the nearest integer. The proved pre-rounding error is at most

    (315/128)(1/6+61/15)/64 = 2667/16384 < 1/2.

Hence even this loaded recorder returns mn in the ideal calibrated model. The input amplitudes, detector stiffness, pulse shape, sampling time, gain and rounding are supplied. Position uncertainty must shrink as 1/N² to retain the guarantee. The ordinary velocity recorder additionally needs division by ε. This is a single measurement, with no proof of reusable arithmetic or a computational advantage.

## A finite receiver that can take energy

A detector exactly at one point is unnecessary. Integrate over the full interval [−1/2,1/2] at T=1. This is also the mean, since the interval has unit length. The free target vanishes outside. The change of variables a=x−t, b=x+t gives a factor 1/2, so the mean is

    A mn/N²,     A = (∫φ)²/2 = 32/225.

Use the ordinary detector with κ=0 and ε=1/(8N). Write R for the mean of its actual velocity w_t. The uniform bound above gives

    |225 N³ R/4 − mn| ≤ (61/15)/(64A) = 915/2048 < 1/2.

Thus rounding the scaled velocity gives the exact integer product. Even a nonzero additive error in R of magnitude strictly less than 109/(115200 N³) is safe under this bound. For |mn|≥1, |R|≥1133/(115200 N³). There is a positive kinetic-energy budget in the average motion.

One ideal readout would exchange this uniform velocity component with a resting unit mass. Give the mass velocity R and subtract R from the velocity of every detector in the interval. The integral of velocity lost is R. Expanding the square shows that the lost kinetic energy is R²/2, exactly the mass's gain. Positions are unchanged at that instant, so neither elastic energy nor interaction energy changes. This modifies subsequent evolution.

The continuous Hamiltonian produces the measurable field before any exchange. The simultaneous exchange itself is an additional ideal operation, with a clock and access across the interval. A local mechanism to implement it over finite time remains open. For the loaded displacement model take α=1 and κ=1/(64N²). Multiplying the mean of z by 225N²/32 gives an error bounded by 1905/4096. That position bound alone supplies no velocity exchange.

## Checks, units and limits

The [replay](recorder.py) uses NumPy, centered spatial differences and classical fourth-order Runge–Kutta with Δt=Δx=1/n. A padded interval [−10,10) keeps the numerical stencil away from the periodic seam. Each update costs linear work in the 20n sites. For unit pulses the continuum launch energy is 1664/315. Writing h=max(0,1−2|x|), direct integration gives the free profile

    I(x,1) = 256 h⁵ ((1−h)²/30 + (1−h)h²/70 + h⁴/630).

| Run at n=256, T=1 | Center | Maximum error against free profile | Detector energy |
|---|---:|---:|---:|
| Strain, κ=0, ε=1/4 | 0.405986 | 0.000627 | 0.001303 |
| Strain, κ=0, ε=1/8 | 0.406286 | 0.000170 | 0.000326 |
| Strain, κ=0, ε=1/16 | 0.406361 | 0.000056 | 0.000082 |
| Kinetic, α=1, unloaded | 0.406386 | 0.000037 | 0 |
| Kinetic, α=1, κ=1/64 | 0.405421 | 0.000930 | 0.000326 |

The exact free center is 128/315 ≈ 0.406349. Changes in the center and maximum error from n=128 to 256 met the 0.001 criterion. The loaded change of variables agreed within 10⁻¹² in matched runs. This is a consistency check on the implementation. The missing input gave zero, and sign reversal negated the record.

The finest initial grid left discretization error comparable to the smallest coupling effect. A subsequent n=512 check reduced the unloaded profile error below 0.000010. Subtracting the unloaded result on the same grid gave maximum differences 0.00003809 at n=256 and 0.00003808 at n=512 for ε=1/16. At n=256 the peak energy drift was about 0.000023 through time 1. These numerical differences are diagnostics. The guarantees come from the inequalities.

After the local tests, seven receiver checks used signed integers with capacities 1, 2 and 5 and a trapezoid rule on the unit interval. All rounded correctly. For inputs −4 and −3 at capacity 5, the outgoing speed was about 0.00170665 and the scaled value 11.99991. The kinetic transfer was about 1.46×10⁻⁶ in model units. The checker verifies momentum and kinetic-energy balance for the exchange.

For physical units choose length ℓ, speed c, displacement b and common mass per length ρ. Time is measured in ℓ/c and total energy in ρc²b²/ℓ. The physical strain coupling is ε/(bℓ), kinetic coupling α/b and oscillator frequency squared κc²/ℓ². These models assume ideal local nonlinear elements and freely prepared detector coordinates. No material construction, damping tolerance or empirical particle law follows.

For later experiments, always distinguish a readable coordinate from energy available to move a receiver. A useful next test is a finite-duration connection to a receiver with a fixed noise floor, counting coupling and reset work.

## Predictions before tests

Take two unit wave fields u, v, plus one free detector displacement w at each location. The stored elastic energy is the integral of ((u_x−εwv)²+v_x²)/2. Give all three unit kinetic densities. Predict a local detector velocity divided by ε within (61/15)ε² of the free overlap integral at time 1 for two opposed polynomial pulses. Set φ(s)=16s²(1−s)² on [0,1] and zero elsewhere. Use incoming strain f(x)=φ(−x), displacement g(x)=φ(x), ε=1/4, 1/8 and 1/16. The center should tend to 128/315. Test the full profile, a missing pulse, sign reversal, conservation and cost. For ε=1/16 test a further unit of waiting against a weaker bound. Also check whether a flat field in the observation cone misses its free reading 1 by at least ε²/24. That would establish a real second-order limitation.

Compare at least two spacings and the analytic free-target integral. Require the center and largest profile error to change by less than 0.001 on the final refinement before treating the numerical comparison as resolved. The exact claims rest on differential inequalities, independent of simulation.

**Second prediction before the runs.** A positive kinetic coupling using the velocity combination z_t−αvU_t should give an exact displacement integral at zero detector load. A restoring energy κz²/2 should turn this into a reciprocal measurement with nonzero energy. I predict a correspondence with the strain model if it also has restoring energy κw²/2 and its coupling is ε=α√κ. Test κ=1/64, α=1 and the same opposed pulses at time 1. Predict agreement of the two loaded readings to roundoff under matched integration and deviation from the free answer by at most κ/6+(61/15)ε². This test checks the variable change. It is not independent evidence of a physical device.

**After the local checks.** The bounds suggest that a finite receiver can take the signal and energy. Integrate over [−1/2,1/2], use ε=1/(8N), κ=0, normalize pulse amplitudes to m/N and n/N. Predict an ideal unit-mass exchange gives the product after scaling by 225N³/4 and rounding. Test several signed products at capacities 1, 2 and 5, and require the scaled error to stay within the analytic 915/2048 plus 0.001 numerical allowance.
