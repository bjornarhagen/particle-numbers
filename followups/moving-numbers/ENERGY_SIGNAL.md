# Transmit a number as a difference of positive oscillator energies

Experimental · [Moving links](LINKED_STREAM.md) · [Two stages](energy_signal.py) · [Rotation test](energy_angles.py) · [Writing](PHASE_WRITER.md)

**A signed difference of two populations' oscillator energies can drive a second multiplier directly.** Independent phase changes on the way to the next device preserve the number. The same phase changes *before* writing can destroy it. The construction supplies a calibrated blank and special couplings.

## One ordinary reading on every lane

Give each element two unit-frequency canonical oscillators (u,v) and (w,z), using the element mass as symplectic weight. Their actions are I=(u²+v²)/2 and J=(w²+z²)/2. Add their positive free energy mΓ=m(I+J) to the [longitudinal Hamiltonian](RETURN_ENERGY.md). Use mass 1/2 on each of two elements with Γ=101 and Γ=99. Assign σ=+1 above 100.5 and −1 below 99.5 with a smooth interpolation between the plateaus. The ordinary readout is the packet mean of

    D = σ(I−1/2).

The second oscillator supplies both an energy reserve and a local reference. Write w=√(2J) sin φ and z=√(2J) cos φ. In the frame of that oscillator use

    Q=u cos φ−v sin φ,     P=u sin φ+v cos φ.

The pairs (Q,P) and (φ,Γ) are canonical with the same weights. Direct differentiation gives {Q,P}=1/m and {Q,Γ}={P,Γ}=0. Hence I=(Q²+P²)/2. Each local interaction conserves Γ and commutes with the free rotation. A smooth cutoff away from the operating range can remove the angle singularity near J=0.

## A multiplier and a fresh output

Prepare Q=0 and P=σ on each blank. Encode y by shifting P by y. The two values of D are y+y²/2 and y−y²/2, with mean y. The mean increase of I is y²/2, paid out of J.

For each driver and target use the following internal generators times the two masses, with target coordinates Q,P. Every sender, including work at the copy, supplies its own D.

| Contact | Generator per mass product |
| --- | --- |
| Across | D P |
| Shear | −D Q²/2 |
| Copy | −D Q |

The first two encounters leave work at Q=a, P=σ+ab. Its mean D is ab since the common Q² term also cancels. The next blank gains ab in P. Each source experiences a rotation in its Q,P plane because D generates such a rotation. It conserves D. During the copy the net recoil angle is proportional to the outgoing mean Q, zero. The inverse shear and across encounters undo the input rotations and restore the work. These statements use the [separated bands](LINKED_STREAM.md). The bracket within each encounter vanishes since the same observable appears on every shared element. The free rotations introduce no extra longitudinal force. With H=40 a complete cycle is forty internal periods. The reversal here is a second crossing in the opposite direction. Ordinary simultaneous momentum reversal need not be a symmetry of this Hamiltonian. In particular, the across and shear generators are even under that reversal.

For |a|,|b|≤1 each encoded driver has |D|≤1.5. During across, |Q|≤1.5, and during shear |P|≤2.5 since |Q|≤1 after across. At copy |D| on finished work is at most 2, so outgoing |P|≤3. All actions I stay below 9 and J above 90. The large reserves here simplify the proof. The values 99 and 101 have no significance outside this calibration.

## What travels well and what fails

All 343 two-stage triples in the check transmit the product through the same reading. In 1,000 independent free rotations of both modes the energy reading stays correct while the phase-based mean P changes. These extra rotations represent a transmission perturbation. They preserve both actions. No assertion about return of a perturbed angle is needed.

A quarter turn of the blank in the relative plane before writing sends (0,σ) to (−σ,0). It has zero ordinary reading and mean Q zero. Adding y to P now leaves the mean D zero at every y. Even the attempted one is lost. The reading needs no time reference at the receiving end, but the writing apparatus has prepared relative angles. An oscillator model with no prepared phase must address [this separate question](PHASE_WRITER.md).
