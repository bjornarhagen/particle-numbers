# A fixed Hamiltonian for the return trip

Experimental · [Orbits](RETURN_ORBIT.md) · [Contact width](RETURN_MARGIN.md) · [Hamilton equations](return_energy.py) · [Force test](contact_bracket.py) · [Evolution](RETURN_DYNAMICS.md)

**A single time-independent, nonnegative Hamiltonian can schedule the reciprocal calculation, release an answer and restore the working state.** This statement applies to finitely many weighted elements with two canonical pairs each. It uses engineered velocity-dependent interactions, finite spatial contact range, matched oscillators and a fresh escaping packet. It does not establish finite propagation time through a material coupling.

## Put the direction in the energy law

Give each element i a longitudinal position xᵢ, canonical momentum pᵢ, mass mᵢ>0 and internal coordinates (uᵢ,vᵢ) with canonical area mᵢ duᵢ∧dvᵢ. Normalize the masses on each track to one. Keep the [fixed harmonic wells](RETURN_ORBIT.md) of frequency 1/H for work elements. Output elements move on a free line. Denote the sum of work potentials mᵢ(xᵢ−centerᵢ)²/(2H²) by V.

For an interaction e from element j to element i, let rₑ=σⱼ(xⱼ−xᵢ). Choose a smooth unit-integral kernel k of compact support. Let Φₑ be its integral up to rₑ. Define the [internal generator](DRIVER_RECOIL.md)

    Gₑ = signₑ mⱼmᵢ vⱼ h(uᵢ,vᵢ),

where h is v, −u or −u²/2 for across, up or shear. The arithmetic sign is fixed for each connection. The output uses the up rule. Add interaction terms to the longitudinal momenta inside the kinetic energy,

    Aᵢ = Σₑ Gₑ ∂ᵢΦₑ,     πᵢ = pᵢ+Aᵢ,
    energy = Σᵢ πᵢ²/(2mᵢ) + V.

Here ∂ᵢ differentiates in xᵢ. This is a form of minimal coupling with internal variables. For background on connections, curvature and force, see [Marsden, Lectures on Mechanics, section 7.5](https://www.cds.caltech.edu/~marsden/volume/LecturesOnMechanics/lom.pdf#page=157). The specific choice of A is part of this experiment.

## Why the prescribed paths are solutions

Hamilton's equations give ẋᵢ=πᵢ/mᵢ. For any function B of the internal variables alone,

    Ḃ = Σₑ Φ̇ₑ {B,Gₑ},
    {F,G} = Σᵢ (Fᵤᵢ Gᵥᵢ − Fᵥᵢ Gᵤᵢ)/mᵢ.

A completed forward crossing changes Φₑ by one and a backward one by minus one. This gives the sign needed for the [inverse sequence](CLEAN_COPY.md) without a timed switch. Differentiating πᵢ gives

    π̇ᵢ = −∂ᵢ V + Σⱼ ẋⱼ (∂ⱼ Aᵢ − ∂ᵢ Aⱼ + {Aᵢ,Aⱼ}).

The two spatial derivatives cancel since each Gₑ is independent of x. The remaining bracket vanishes when all simultaneous generators commute. Disjoint contacts commute. Within one packet encounter each driver element enters through v alone and each target through the same h. Even contacts sharing an element within this encounter have zero bracket.

Start outside all contacts. Along the proposed [finite-width orbits](RETURN_MARGIN.md), simultaneous generators commute at every time. Evolve the internal variables on those paths and set pᵢ=mᵢẋᵢ−Aᵢ. The equations just derived show these variables solve the entire Hamiltonian system. Local uniqueness follows from its smooth right side, and the explicit trajectory stays finite for the complete cycle. At the endpoints A vanishes, the work oscillators have returned to their initial positions and velocities and all their internal variables have been restored. The output has left with the answer. The escape of one packet is why the full state can differ after a closed work cycle.

## A change in the travel speed

For unit masses take two drivers of vertical coordinates a,b and a target (u,v). The simultaneous generators av and −bu²/2 have bracket abu. At a=b=u=1 and both signed separations zero, use initial longitudinal speeds +1,+1,−1. With k(r)=35(1−4r²)³/16 inside |r|≤1/2 and zero outside, the extra accelerations are +1225/128, −1225/128, 0. Total momentum from these forces balances, yet the two drivers separate. This C² kernel has enough regularity for the equations. The script checks all 640 canonical derivatives on sampled states by finite differences, and the independent check tests the bracket and kernel normalization.

## What the model leaves out

Internal coordinates have no free energy term. A large register value can cost zero additional energy when the particles are apart. Positivity of this Hamiltonian alone places no bound on internal range, required forces, or preparation costs. Velocity-dependent coupling is supplied, as are the oscillators and track connections. A direct interaction at finite separation acts instantaneously across that separation. Establishing finite-speed mediation requires a further model with its own state and energy.
