# A string that carries the sampled displacement record

Experimental · 1 January 2027

**An ideal continuous string can reproduce every sampled position of the free linear line, including all echoes.** Two launches with the same total energy, momentum, occupied region and distribution of speeds give **identical position samples forever**. Yet the same moving receiver takes **3/4 of a momentum unit in one case and 1/4 in the other**. Those are the extreme values allowed by that energy budget.

This is a linear transport result. It covers the signal recorded by a detector and its possible reaction on a source. It does not implement the nonlinear calculation generating that signal. Traveling-wave descriptions of finite differences are established work. See [Julius O. Smith III on the equivalence and boundaries](https://arxiv.org/abs/physics/0407032). The focus here is what fixed position samples determine about a physical interaction.

[Check the examples](sampled_string.py) · [Output](sampled_string.txt) · [Predictions](#predictions-recorded-before-testing)

## Which systems agree?

Start L unit masses at rest. At each integer n, every adjacent pair adds its current displacement difference to the velocity of the left mass and subtracts it from the right. Add q(n) to velocity 0. Then drift for one tick with the new velocities. The ends are free. Denote sampled displacements by Uⱼ(n), 0≤j<L.

Use a uniform string on [0,L] with unit tension, linear density, wave speed and impedance, and measure at xⱼ=j+1/2. In normalized variables

    u_tt = u_xx              E = ∫(u_t²+u_x²)/2 dx
    P = ∫u_t dx              free ends have u_x = 0.

For a physical tension T and density ρ the speed c=√(T/ρ) and impedance Z=ρc. One cell has length d and one tick lasts d/c. With displacement unit b, the mass, momentum, force and energy units are ρd, Zb, Tb/d and Tb²/d. These follow by rescaling the wave equation. See [Caltech on force, impedance and power](https://xiechen.caltech.edu/documents/30664/Ph12-lecture1111.pdf#page=1). The model assumes a nondispersive linear string, transverse motion and exact timing.

### A single finite-energy preparation

Take zero displacement and velocity 2q on [0,1/2], zero elsewhere. Its momentum is q and energy q². Extend velocity v evenly at both ends with period 2L. The free solution is

    u(x,t) = (1/2) ∫ from x−t to x+t of v(s) ds.

Differentiating gives the wave equation and the free boundary conditions, in the weak sense at jumps. The samples obey the same second-difference recurrence as the line, since u is a sum of two traveling functions and even extension equates each ghost sample with the neighboring end sample. At n=0 they vanish. At n=1 only the first sample equals q, with all remaining samples zero. These two rows determine every later sample.

For integer n the integration endpoints are half integers. Each velocity block centered at 2kL is either fully included or fully excluded up to endpoints. Therefore

    Uⱼ(n) = q times the count of integers k with |j+1/2−2kL| < n.

For nonzero q the first nonzero sample is tick j+1 and the next increase is at 2L−j. In particular q=1 doubles there. Superposing launches gives Σ q(s) over 0≤s<n−j before the first echo. Applying later launches this way means a uniform velocity jump on half a cell. It is an ideal distributed impulse with finite energy, a different operation from a point force at the boundary.

## What position samples forget

Partition [0,L] into bins centered at integer i=0,…,L. End bins have width 1/2, the rest width 1. Let pᵢ be their initial momenta. The first two sampled rows already determine the whole position record. Even if initial displacement is allowed to vary between its zero samples, its traveling contributions at tick 1 vanish because they also come from sample points or their mirror images.

For L≥2 the first row after launch requires 2p₀+p₁=2q, pᵢ+pᵢ₊₁=0 for 1≤i<L−1, and `p[L−1]+2p[L]=0`. For L=1 it requires p₀+p₁=q. Equivalently the bin totals are

    p₀ = q−a
    pᵢ = 2a(−1)^(i+1)       for 0<i<L
    p_L = a(−1)^(L+1).

Every value of a works. Motion of zero mean within a bin is also invisible. By the integral Cauchy–Schwarz inequality, constant velocity in each bin minimizes its kinetic energy at fixed momentum. Initial strain only costs energy. Hence

    E ≥ (q−a)² + 2(L−1)a² + a²
      = q² − 2qa + 2La² ≥ q²(1−1/(2L)).

The last bound is attained with a=q/(2L), zero initial displacement and constant velocity in each bin. The original localized preparation a=0 minimizes energy when motion is confined to the first half cell. The broader minimum requires preparing motion throughout the string, including near the receiver.

**Prediction for a new interaction.** At t=L, the free velocity field is the initial one reversed in space. This follows by differentiating the traveling integral and using the even periodic extension. The final half cell now carries momentum q−a. A receiver that can take this momentum distinguishes the two minimum-energy preparations despite identical records. For L=4 and q=1 the two transfers are 1 and 7/8. Even matching energy allows a difference. Choosing constant bin velocities with a=q/L instead of a=0 gives the same energy q² and transfers q−q/L. Both comparisons change the spatial extent of the preparation.

## A moving receiver and a stream without echoes

Model a receiver as a mass 1/2. At a scheduled instant exchange its velocity V with the average velocity w of the last half cell, adding V−w uniformly to that cell's velocities. The cell mass is also 1/2. This conserves transverse momentum and energy because the cell's velocity variations around its mean and all strains stay unchanged. A resting receiver leaves with velocity 2(q−a) at tick L.

### Same energy, momentum, support and speeds

For q=1 prepare velocities 3 and 1 on the first two quarter cells, with zero velocity elsewhere. Reverse the two speeds for the second preparation. Both have energy 5/4 and momentum 1. Both have the same bin totals as the localized unit pulse, so even the entire sampled displacement record agrees. At time L both can give momentum 1 to a half-cell receiver.

In a separate continuation, swap the mean velocity on the last **quarter** cell with that of a resting mass 1/4. By the spatial reversal, its departing speed is 3 for the first preparation and 1 for the second. It takes momentum 3/4 or 1/4. The placement of the faster part predicts the outcome. Someone with access only to the integer positions cannot distinguish the preparations. The swap changes later observations.

This distinction is sharp. For any velocity confined to the first half cell with total momentum q, let p be the momentum that the terminal quarter-cell receiver will take. The two original quarters carry p and q−p. Their kinetic energies give

    E ≥ 2p² + 2(q−p)² = q² + 4(p−q/2)².

At E=5/4 and q=1 this gives 1/4≤p≤3/4. The two launches attain both limits. The original half-cell energy minimum E=q² forces the unique value p=q/2.

### Receiving a sequence

For the uniform localized preparation, the whole string at tick L has displacement q. Its only motion is uniform velocity 2q on the final half cell. The exchange removes all remaining energy and momentum. The displacement stays q instead of doubling later. This is a destructive measurement of the traveling motion.

An exact stream follows by superposition. Each tick a fresh mass 1/2 arrives at the first half cell with velocity 2q(n) and performs the same exchange. A fresh resting receiver takes the velocity of the final half cell. Between these events the string evolves freely. A localized pulse of integer age k with 0<k<L has velocity q and slope −q on [k−1/2,k+1/2] and zero velocity and slope elsewhere, by the traveling formula. Thus at each exchange the input cell is at rest and only the arriving pulse occupies the output cell. The cells have disjoint interiors even at L=1.

The outgoing receiver at n has velocity 2q(n−L), with negative indices zero. Every position sample gives the prefix Σ q(s) for 0≤s<n−j without a return. Each symbol brings and removes energy q(s)². Only the pulses in flight contribute to the string energy. A nonzero mean input can still produce unbounded displacement. The mechanism needs fresh or recycled moving masses, a clock and exact simultaneous contact across a half cell. It is an ideal momentum exchange, with no model of how to build that coupler. A quarter-tick early pickup of a single unit pulse sees speeds 1 and 2 over equal parts of the terminal cell and takes only 9/16 of the energy.

## Continuous boundary traction and source recoil

A second construction starts with a completely resting string. Apply boundary force F(t)=−u_x(0,t), leaving the far end free. Write A(t) for its cumulative integral, zero for t≤0. The solution is

    u(x,t) = Σ over k≥0 of [A(t−x−2kL) + A(t+x−2(k+1)L)].

At any finite time the sum is finite after dropping terms with zero arguments or negative times. The two terms reflect at the far end with equal sign. At the near end the derivatives telescope to the applied force. Each sample uses A only at half integers.

In a slot of unit duration starting at integer n let s=t−n and q=q(n). A force 2q for the first half and zero for the rest gives the required first and reflected samples at every tick. More generally a force with integrals q and 0 on the two halves works. A full-slot constant force q gives only q/2 on the first sample. The same error occurs for the shorter box if the sensor shifts from x=1/2 to 3/4.

A separate possibility is a sensor that travels along the string without loading it. Before any echo, x(t)=x₀+βt with |β|<1 reads A((1−β)t−x₀). It gets the cumulative signal through symbol n at t=(x₀+n+1/2)/(1−β), while it remains on the string and ahead of the return. That requires a changed sampling clock and gives no physical pickup model.

For an outgoing pulse before any return, the endpoint speed is F so the injected energy is ∫F². Requiring the first half integral q costs at least 2q² by Cauchy–Schwarz. The half box attains this. A point impulse squeezed to duration ε costs at least q²/ε. After returns always use actual power F u_t(0,t), which may be negative.

### Matching a moving source at both position and velocity

Give a free unit source the opposite force −F throughout each slot. Its velocity changes by −q. Its displacement differs from an instantaneous kick followed by drift by ∫sF(s)ds, equal to q/4 for the box. The following signed force also sets this moment to zero.

    F(s) = q(5−12s)      for 0≤s<1/2
           q(9−12s)      for 1/2≤s<1.

Integrating verifies the two half integrals and zero moment. Its squared norm is 5q². This is minimal with these three constraints. Any feasible difference from this force is orthogonal to the two half-slot indicators and to s, hence orthogonal to this force itself. A force always of the sign of nonzero q cannot have zero first moment.

The string samples and source state now agree exactly with a discrete equal-and-opposite kick even if q is chosen from their current sampled states. The test uses the source displacement minus the first sample, clipped to ±2. This bridge needs a sampled controller and an actuator doing work ∫F(u_t(0,t)−V(t))dt, where V is the source speed. Momentum conservation does not pay for that work. The controller reads the first sensor at x=1/2. The actuator applies the force at x=0.

### A permanently attached mass

A terminal mass M changes the reflection. With incident velocity a and mass displacement y, the reflected velocity is y′−a. Force balance consequently gives M y″=2a−y′ in normalized units. From rest, y+M y′=2∫a. The physical velocity multiplier is M/Z for physical mass M. Before a second pass from the source, a(t)=F(t−L). Thus position plus scaled velocity recovers the doubled incident integral exactly even though position alone lags. For the unit half box at t=L+1/2 and M=1/2, y≈0.736 while the corrected reading is 2. This load changes subsequent echoes and does not implement the scheduled exchange above.

## Why the ordinary continuous mass chain fails

For L≥2 a continuous chain of those same unit masses and unit springs has nonzero frequencies ωₖ=2 sin(kπ/(2L)), 1≤k<L, by substitution of the modes cos(kπ(j+1/2)/L). An initial unit velocity at mass 0 gives its first displacement as a weighted average of sin(ωₖ)/ωₖ including the zero-mode limit 1. The weights are squared source components of the orthonormal modes. Some weight lies on nonzero modes, so the answer is strictly less than 1.

Even arbitrary finite-duration forcing cannot match the whole echo sequence thereafter. In the discrete response the first site's sample increments repeat every 2L with ones at phases 0 and 1, hence a nonzero Fourier component at π/L. The continuous chain's sampled increments contain only a constant and the frequencies ±ωₖ. All are below π in magnitude. The first positive one is smaller than π/L and the second, when present, is larger by sin x≥2x/π on [0,π/2]. None can supply the missing component. Averaging against exp(−iπn/L) over increasingly many ticks proves the contradiction. This excludes the specified continuous chain. Retuned systems or continuing drives pose different questions.

## Verification and scope

Run `python3 -B sampled_string.py` with the standard library. The checker advects the two velocity components (u_t∓u_x)/2 by half a cell per half tick. Piecewise linear profiles stay exact under transport, reflection and the specified forcing. It integrates displacement, momentum, energy and work with rational arithmetic. It compares three string implementations with direct mass updates at 9,204 site-time pairs across lengths 1 through 12. Additional checks cover the matched preparations through tick 6L, timed exchanges with signed streams and feedback. The quarter-cell test halves both spatial and temporal step, scales displacement accordingly and branches at arrival to try the receiver. Only the finite-chain normal modes and permanently attached mass use floating point. Work per simulated slot and storage scale linearly with L for these profiles.

The exactness concerns normalized samples in a lossless model. The string has continuous internal degrees of freedom. The inferred arithmetic cannot establish which motion a real apparatus has prepared. For later rounds, test proposed equivalent states by coupling each to the same new receiver, budget the reaction and energy, and report which output survives. A useful next check is whether spatially local couplers of finite duration can approximate the ideal exchange over many symbols without cumulative echoes. The hidden motion here is ordinary structure below the sampling resolution. This example shows exactly how a coarser reading can preserve one operation and miss another.

## Predictions recorded before testing

A continuum string of normalized length L with free far end, speed one and impedance one should reproduce the entire free L-site unit-step impulse response, including every reflection. Sample at x=j+1/2 and drive the near endpoint with force 2q on the first half of each slot. Predict a double-height sample at 2L−j for a unit impulse and failure if the pulse fills the whole slot or the observation coordinate is changed. Check impulses and signed streams through several traversals for L=1 through 12. Compare the continuous finite mass chain with the unit impulse, which should already miss the first source sample for L≥2.

For a moving source receiving the opposite force, I predict velocity agreement and a displacement error of q/4 after the box pulse for unit source mass. A signed piecewise linear force q(5−12s) in the first half of a slot and q(9−12s) in the second should reproduce both sampled source variables while preserving all string readings. Predict energy 5q² per isolated outgoing pulse versus 2q² for the box. Check momentum, work and feedback with signed inputs. A mass attached at the far end should change the echo. Its displacement plus a scaled velocity should still give the incoming integral before another round trip.

**Further prediction before tests.** The actual passive version uses uniform initial velocity 2q over the first half cell and zero displacement. I predict this gives all the integer samples of a single kick, costs energy q² and puts the entire pulse velocity 2q on the last half cell at time L. A mass of 1/2 exchanging velocity with that cell at the arrival instant should remove the echo and take the energy. Repeating the two exchanges on fresh source and receiver masses each tick should transport an arbitrary signed stream while leaving the prefix in the displacement, indefinitely in the ideal clocked model. Compare exact rational displacement, momentum and energy with multiple pulses in flight. Shift a pickup by a quarter tick and expect incomplete capture.

**Energy prediction before tests.** Dropping the localization constraint should lower the single-pulse passive energy minimum to q²(1−1/(2L)). I predict that a globally distributed alternating velocity component leaves every integer position sample unchanged but changes how much momentum an ideal terminal mass can extract at time L. Check the uniform localized preparation and this lower-energy preparation against the same independent discrete replay.

**After the first checks, before the matched tests.** The initial energy difference is a possible clue to the hidden state. Predict that a=0 and a=q/L give identical total energy, momentum and all position samples but different terminal half-cell transfers. As a stricter test keep even the launch support and velocity histogram fixed. Give the first two quarter cells speeds (3,1) or (1,3), zero elsewhere. Predict the same unit response and the same whole half-cell transfer yet a receiver covering just the outermost quarter cell at tick L should take momentum 3/4 or 1/4 respectively.
