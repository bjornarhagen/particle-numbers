# 171 · Why did one coarse binary launch lose its turn?

[160](../160-binary/) gave zero turns at time 24 for its 156-derived forward launch with N=72, M=1 and eight grid sites per block. It gave −1 with M=2 and sixteen sites per block, also −1 at N=144, M=1 with eight sites per block. Several things changed at once. Hold the 72 block bits fixed. Test the fast transport, reaction, sampling, time step, arrangement within a block and position of the cumulative rounding threshold separately.

The target is a numerical diagnosis. Each method approximates the same continuum problem when its physical input is held fixed. The continuum certificate for the **smooth** 156 comparison and the transfer for sufficiently large N do not give the answer at 72. We will retain counterexamples even if they overturn the proposed explanation.

## The launch and the concentration test

Use length L=8π, damping γ=1/2, α=γ/2=1/4, u(0)=1, u_t(0)=i v and f(u)=(1−|u|²)u. Read the N=72 forward block string of 156 from [160's masks](../160-binary/masks.csv). Each block has width a=L/72. Inside a block with bit b and fractional position s, let

    v = 27 (b φ_λ(s) − 1/9).

For 0<λ<1, place a [160 pulse](../160-binary/PLAN.md#from-marks-to-velocities) stretched onto [0,λ] and a second pulse stretched onto [λ,1]. For λ=0 use one whole pulse. Then λ=0 and λ=1/2 reproduce M=1 and M=2. For every test function F, integrating F of the split profile over a block gives exactly the same integral as for a single pulse. Each piece contributes its length times the original integral. This fixes the entire continuum velocity histogram, initial energy and block averages. Replacing λ by 1−λ reverses the order within each block only.

The ordinary centered update uses q sites **per block**, independent of λ. Thus q=8 at λ=0 and q=16 at λ=1/2 are replications of the two known cases at N=72. Each other q or λ comparison below is new. No new pilot preceded the forecasts.

## Methods on matched spatial grids

Use h=L/(72q), N_t=ceil(48/h), d=24/N_t, and x_j=(j+1/2)h unless stated. The base recurrence is

    (1+g)u_{n+1}=2u_n−(1−g)u_{n−1}+d²(Δₕu_n+f(u_n)),
    g=γd/2,    u_{−1}=1−i d(1+g)v.

* C uses the base update, three-point spatial second differences and midpoint samples.
* T halves only d by doubling N_t.
* V puts the nodes on the block boundaries with x_j=jh.
* A takes exact cell averages of v at the default node positions instead of point samples.
* F replaces Δₕ by Δₕ−(h²/12)Δₕ². This cancels the leading spatial dispersion term for smooth inputs.
* Z keeps the original centered operator on a remainder after removing the explicit fast wave.
* D uses a characteristic grid and exact initial line integrals.

For C,T,V,A,F record initial mean and energy discrepancies from the continuum. A changes the sampled velocity energy. This control does not isolate a change of propagation.

### Replacing the fast transport

Let P be a periodic primitive of v. For the original quintic write u = 1+Z+e where

    Z(t,x) = i exp(−αt) [P(x+t)−P(x−t)]/2.

Here [168](../168-scale/) is applied to the difference from a constant launch. The remainder satisfies

    e_tt + γe_t = e_xx + f(1+Z+e) + α²Z.

Start the centered update for e with both layers zero. This is consistent because both force terms vanish at launch. Evaluate Z at every layer by integrating the prescribed input itself. On the first half of a pulse the primitive from zero is (5t⁴/2−3t⁵+t⁶)/2 at t=2s. On the other half use symmetry and total area 1/2. Integrate stretched pulses by rescaling this primitive. This method still samples the nonlinear force and the slower response on the centered grid.

### Characteristic update

Now take d₀=h/2 and ρ=exp(−αd₀). Use the midpoint grid at even ticks and shift it to the right by h/2 at odd ticks. The left and right points x±d₀ are both on the preceding layer. With m the mean of these two values and u_old the value at the same x two ticks earlier, use

    u_new = (1+ρ²)m − ρ² u_old + d₀²ρ f(m).

To obtain this rule write r=exp(αt)u. For r the characteristic diamond has source α²r+exp(αt)f(u). Integrating over the diamond and approximating the source at its center gives coefficient 2+α²d₀² on the free average of r. Replacing this by 2 cosh(αd₀) preserves the constant solution and changes the coefficient by order d₀⁴. Transforming back gives the rule above. Set the first odd layer to 1+Z(d₀,x), which includes the integral of the launch over the initial base of the triangle. This still discretizes the source. Neither D nor Z is a certificate of the continuum dynamics.

## Which perturbations should matter?

At q = 8,16,32,64,128 run C,T,V,A,F,Z,D for λ=0 and λ=1/2. Also run C and D at 256. To vary the split, add λ=j/8 for j=1,2,3,5,6,7 at q=64 and 128 with C and D.

1. Predict that the λ=0 replication yields zero and λ=1/2 replication gives −1. On both launches predict terminal winding −1 for C,D at 128 and 256. The alternative is that concentration physically changes the outcome. It gains support if the two refined methods agree with each other but the λ outcomes differ.
2. Predict that at λ=0, q=8 half the time step alone still gives zero while both Z and D give −1. This is the main test of the fast-wave hypothesis. Record all outcomes of the other controls. If sampling changes alone split the result this is evidence of sensitivity there too. No method that restores an integer is automatically the most accurate.
3. Predict C and D agree on −1 at q=128 for all six unequal two-pulse splits. Check both orders separately. If W differs between λ and 1−λ even after refinement, the ordering of unequal pulses merits further study.

## Additional interventions

Perform these on grids with q=64 and 128. A changed input can change a perfectly accurate answer. These are diagnostic perturbations.

* **Rounding.** For λ=0, replace the bit string by each of three alternate cumulative rounds. Use C and D. With θ_j=2πj/72 put

      p_j = 2j/9 + [72/(27π)] [2(1−cos θ_j)+(1−cos(2θ_j))/2],
      b_j = floor(p_{j+1}+δ)−floor(p_j+δ),    δ=1/4, 1/2, 3/4.

  Use exact endpoint totals 0 and 16. This changes which blocks fire. Every alternative retains 16 occupied blocks and has no adjacent pair since 2/9+2v_smooth/27 stays in (0,1/2) for v_smooth=2 sin θ+sin 2θ. Predict at least one shift changes the terminal turn from that at δ=0 consistently across C and D at both q. If they all give −1 this proposed sensitivity fails here.
* **Frequency bands.** Use C at δ=0. In the sampled velocity of λ=0 replace the Fourier coefficients at |m|≤K by those of λ=1/2. Also do the converse. Count m in cycles per ring. Use K=2,36,72,144. These hybrid signals can lose the histogram constraints. They test whether effects attributed to small scales can instead be produced by matching a limited band. Predict that matching just the first two harmonics and the constant causes no change in either winding. If both originals agree, compare the fields quantitatively too.

Save the mean, initial energy, imaginary part of v̂₁² conjugate(v̂₂), and distances from each altered terminal field to the unaltered λ=0 and λ=1/2 fields of that method and resolution. For the Fourier diagnostic take the DFT divided by the number of sites on the midpoint grid of each input. Its cubic product is invariant under common shifts of the spatial origin. For D this is only an input diagnostic, since D uses exact velocity integrals. A change in the cubic sign is not assumed necessary for a change of W.

## Observations and scoring

Take t=1/2,1,2,4,8,12,16,20,24 and x_j=jL/576 with 0≤j<576. Use linear interpolation in space and time. In D use even layers for all readings, including interpolating across t=24 when needed. For every trial compare the 576 complex field samples with D at δ=0 and the same original λ at its highest q, namely 256 for λ=0 and 1/2 and 128 for the others. Compare actual fields without rotating their phases. This common reference can itself have error. Record maximum discrepancy, root mean square discrepancy and minimum sample radius.

1. At q=8, λ=0 predict smaller early discrepancy with D and Z than with C. Sum the three maximum discrepancies at t=1/2,1,2.
2. At λ=0 and 1/2 predict C and D each reduce their maximum discrepancies between q=64 and 128 at t=2 and 24. Predict differences under .05 between the two methods at q=256 at t=24. Disagreement is a reason to withhold any numerical conclusion at that resolution. Agreement still allows a common error.

For each trial record the terminal polygon winding and minimum chord radius on its full spatial grid. Record the changes in winding between successive full layers, using only even layers for D and including the final interpolant at t=24. For each change record both times, windings and minimum chord radii. These are recorded transitions. Multiple opposing changes inside a single time interval can go undetected. No claim about the exact number or location of spacetime zeros follows from this procedure.

Save the 126 trials in `trials.csv`, spatial comparisons in `samples.csv`, recorded transitions in `events.csv` and 28 intervention comparisons in `interventions.csv`. For D and Z report exact-input mean zero and initial energy 4π·27²·466/6237. For all other cases use the nodal energy. Cross-check the two original launches against [160](../160-binary/trials.csv). Use an independent implementation for the inputs, updates and angular readout. Preserve misses and marginal cases. An unstable polygon, method disagreement or unresolved convergence is a result, and none of these measurements alone certifies a continuum winding or permanence.
