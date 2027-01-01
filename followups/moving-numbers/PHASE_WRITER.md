# Does a phase-independent reading require a phase-prepared writer?

Experimental · [Energy carrier](ENERGY_SIGNAL.md) · [Preparation](phase_writer.py) · [Bias control](phase_bias.py)

**An empty oscillator and a fixed mixer can prepare the required blank from a reference oscillator of completely unknown phase.** The price is the empty mode and a calibrated division of energy. With all modes occupied and independent unknown phases there is a precise obstruction to a smooth exact writer with no other degrees of freedom.

## Start with one empty mode

Use the [two populations](ENERGY_SIGNAL.md) with total action Γ=100+σ. Take signal (u,v)=(0,0) and any reference (w,z) of radius √(2Γ). Rotate the two modes into each other by a fixed angle β=σ arcsin(1/√(2Γ)). In two-vector notation the operation is

    signal′ = cos β signal + sin β reference,
    reference′ = −sin β signal + cos β reference.

This is canonical, preserves total oscillator energy and commutes with the common free rotation. It is generated at unit parameter by β(vw−uz). One can choose β as a smooth function of Γ constant near each of the two tag values. On those plateaus no extra angle derivative occurs. The signal now lies parallel or antiparallel to the remaining reference. In the rotating coordinates Q=0 and P=σ exactly for every initial reference phase. No external phase comparison is required. A fixed mixing angle or interaction duration still has to be provided. This is a preparation step, separate from the moving device.

The check varies both tags over 2,048 preparations. A nonzero aligned initial signal amplitude of 0.01 makes the writing gain about 1.00997 at fixed total energy. The common phase remains unknown. It does not prepare an empty mode from arbitrary noise.

## Why the empty mode changes the question

Take any finite set of canonical oscillators, all with fixed strictly positive actions. Their unknown independent angles fill a compact torus. Let a smooth Hamiltonian family of transformations depend on a real input y and start at the identity. For an action-only reading D, its output derivative at zero averages to zero over the uniform torus. It is a sum of angular derivatives of the Hamiltonian multiplied by constants depending only on the initial actions. Each derivative integrates to zero. A unit derivative for the average needs a different starting condition or a different kind of family.

An even stronger pointwise limitation allows a fixed preparation before the y-dependent response. Pull the zero-input transformation back, so that the new observable is D composed with that transformation and the remaining family starts at the identity. If every phase gives the same zero-input reading, the pulled-back observable is constant on the initial torus. The infinitesimal Hamiltonian on this compact torus has a maximum. There its angular derivatives vanish, making the Hamiltonian vector tangent to the torus. The derivative of the reading there is zero. A uniform nonzero slope for all phases is impossible. This argument requires that all degrees of freedom of this closed writer are included in the positive-action torus. At zero action an oscillator loses its angle, so the tangency argument no longer holds.

## Averaging can conceal the problem

For two occupied oscillators with actions A≠B, use the same mixer at angle π/4−y/(A−B). At zero the half difference of output actions is √(AB) cos φ where φ is their phase difference. Its derivative is one for every φ. The random offset averages to zero for uniform φ, but the variance of an average over N independent copies is AB/(2N). This explains how a unit mean slope can coexist with the failure of an exact blank on each run. Neither the positive energies nor the use of waves by itself selects ordinary arithmetic.
