# A reciprocal contact through a string with finite propagation speed

Experimental · [Discrete line](LOCAL_SIGNAL.md) · [Traveling waves](string_return.py) · [Normal modes](string_modes.py) · [Local gate](DRIVER_RECOIL.md)

**Two fixed canonical registers can perform a reciprocal gate while restoring a vibrating string between them.** This ideal classical example uses prescribed local pulses and perfectly reflecting ends. It separates propagation from the instantaneous dependence on a nearby particle in the [moving model](RETURN_ENERGY.md). It does not derive the pulse program from the string.

## One signal at each end of the calculation

Use a string of length 27 with fixed ends, unit wave speed, unit mass density and tension one. Let φ be its displacement. The ports are at x₁=9 and x₂=18. Each holds a canonical pair and a scalar observable, A at port one and B at port two. During the interaction add to the string energy

    A h₁(t) φ(t,9) + B h₂(t) φ(t,18).

The registers have zero free energy. A and B are conserved since each appears only through itself. Write M=(A,B). The string obeys the wave equation with point forces −Mᵢ hᵢ, and each register follows its own Hamiltonian vector field for integrated strength

    λᵢ = integral of hᵢ(t) φ(t,xᵢ) dt.

We need λ₁=B and λ₂=A. Then choosing A=v on a driver and B equal to v, −u or −u²/2 on the target gives the ordinary [across, up or shear gate](DRIVER_RECOIL.md), including the driver's recoil. A sign flip at one port gives the inverse.

## Pulse timing and return

Use local time s=t−xᵢ. The pulse a₁ is +2 on [1,2), −2 on [5,6) and zero elsewhere. Use −1 on [3,4) and +1 on [7,8) for a₂. Set

    hᵢ(t)=aᵢ(s)−aᵢ(s−54).

The free string repeats after 54 since the two fixed-end reflections reverse sign twice. Equivalently the angular frequencies are nπ/27. Every force contribution from the first visit is canceled by its opposite one period later. At time 108 all displacement and velocity return, including any original free vibration. The free part also cancels from each λ.

For the forced part write Fᵢ for the primitive of aᵢ vanishing before its support. A point force sends half of its integrated value along each direction. To impose the fixed ends, take positive images at xᵢ+54k and negative images at −xᵢ+54k. At a receiving point xⱼ each term samples Fᵢ at t−xᵢ minus the distance from the image. Terms from the second visit have a minus sign and a further delay of 54.

During the first slots at j only positive direct paths from i≤j contribute. During the second slots exactly the contributions from i≥j survive. To check this, the cross-port direct delays including positive images are 9,45,63,… and the negative images start at 27 then 81. At second-visit local times the 63 path from left to right cancels the new 9 path. The 45 path from right to left remains. Self paths of length 54 occur twice and one is canceled by the new direct response. The other reflected self paths miss the slots. Therefore

    λ₂ = −A/2 ∫ a₂ F₁ = A,
    λ₁ =  B/2 ∫ a₁ F₂ = B.

The self terms vanish. Each control separately recovers its net work, measured by Mᵢ times the integral of hᵢ φₜ. The cross terms now involve a₁a₂, zero by disjoint supports. Individual work recovery is an extra constraint. A common pulse shape of unit area within each slot gives the same identities.

## Two independent calculations

The traveling-wave verifier propagates exact piecewise constant left and right velocities. In one time step signals move one cell, wall velocities reverse, and a point force adds half its value to each departing wave. At a port the local velocity equals the sum of both incoming velocities plus half the force. With matching unit slots this is exact for the chosen piecewise data. The checks cover 98 signed gates on an initially vibrating string. Coincident openings halve the gate but restore the line while leaving work changes +6 and −6. A delayed echo leaves a changed line.

The independent calculation projects onto sine modes and integrates the forced oscillators analytically over rectangular pulses. Keeping 54 modes gives a worst matrix error of about 0.794, mostly spurious self action. Keeping 27,000 leaves about 0.00162. An almost perfect cross coefficient is a poor test of full recovery. The exact claim uses the wave solution with all modes, not finite hardware.

Using a communication mode that returns after a joint gate has precedents, including [Spiller and colleagues](https://arxiv.org/abs/quant-ph/0509202) in a quantum setting. This calculation is classical and makes no claim of priority. It needs synchronized controls, a nondispersive medium, fixed ports and a recurrence of every mode.
