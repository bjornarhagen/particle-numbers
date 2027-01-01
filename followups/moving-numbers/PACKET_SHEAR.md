# One fixed reading for addition, subtraction and multiplication

Experimental · [Packet tests](packet_shear.py) · [Matrix check](packet_maps.py) · [Reuse](PACKET_CHAIN.md) · [Cost](GENERATOR.md)

**Two moving packets can give an answer that is itself another packet of the same kind.** The ordinary number is always its vertical first moment. Addition uses two shifts. Multiplication uses one shift followed by a shear. No intermediate observation or conversion into digits occurs.

This is a different model from the reciprocal strings. Here the drivers act on another packet and travel on unchanged. We supply the interaction law, fresh receiving packets and which encounters occur. That distinction matters when asking what arose from the motion.

## The drawing to keep in mind

Picture a cloud on a sheet of graph paper. Its average vertical coordinate is the number. Start a new cloud centered at the origin.

* To add 2 and 3, move the cloud up by 2 and then by 3. Its center is now at (0,5).
* To multiply, move the cloud right by 2. Next slide each vertical strip up by three times its horizontal position. The center moves to (2,6).
* Reverse the order of those physical encounters and the center ends at (2,0). Exchanging the input numbers while preserving the prescribed roles gives (3,6).

The shear has already put the multiplication into the kinematics. The question is whether whole incoming packets can drive those motions, including when they have very different shapes, and whether the next encounter can use the resulting packet as it stands.

## Field law

A packet is a smooth compact density ρ(t,x,u,v) of unit integral. Here x is the propagation coordinate and u,v are internal coordinates. Nonnegative densities suffice. Set

    m(ρ)(t,x) = ∬ v ρ(t,x,u,v) du dv,
    P(ρ) = ∫ m(ρ)(t,x) dx.

The local moment m is a fixed linear coupling across an internal cross section. It is part of the device. No field has direct access to an integral over the whole propagation line. The observer P uses the same vertical coordinate on every packet.

For one encounter a driver D travels freely with speed −1, and the receiver R travels with speed +1. On their separate tracks use

    (∂t−∂x)D = 0,
    (∂t+∂x)R + 2m(D)(t,x) X·∇ᵤᵥR = 0.

Choose X=(1,0) for a horizontal translation, X=(0,1) for a vertical translation or X=(0,u) for a shear. Reverse a sign for a negative operation. These choices are fixed by the connections. The relative speed two accounts for the factor two.

On a receiving characteristic x=t+ξ the driver is sampled at its initial position 2t+ξ. Across a complete crossing the integrated strength 2∫m(D)(t,t+ξ)dt equals P(D) for every ξ. Thus the motion in the internal plane is exactly the corresponding translation or shear with that parameter, independently of how the incoming number was distributed in x, u or v. Internal transport preserves each mass and the squared field norm by unit Jacobian. Neither is an accounting of the energy needed to implement the coupling in a material.

## What the moments do

Let U denote the horizontal first moment. A horizontal shift by a sends U to U+a. A vertical shift by b sends P to P+b. The shear of strength b sends P to P+bU and keeps U. These are integral identities for any unit packet. They give the claimed results when U=P=0 initially. If those initial moments are u₀,v₀, multiplication reads v₀+b(u₀+a). An unprepared receiver is an extra operand.

These transformations give the ordinary shear and translation relations of the Heisenberg group. In particular shifting by a, shearing by b, shifting by −a and shearing by −b restores the original shape translated vertically by ab. The four operations require signed copies of the inputs. Two suffice to transport the value while retaining a changed shape. For the underlying bracket geometry compare [Nagel, section 4.3](https://people.math.wisc.edu/~ajnagel/Combined.pdf#page=12). The fields here use X=∂u and Y=u∂v, whose bracket is ∂v. The volume-preserving dynamics use the standard [passive transport equation](https://www.slmath.org/ckeditor_assets/attachments/306/jacobcourseiii.pdf#page=13) without diffusion.

## Checks and cost

The packet program represents separated lobes by their masses and centers. Affine transformations act on these numbers exactly even when the lobes have nonzero spread. The tests cover 1,521 ordered pairs, with three spellings per value, through each operation. Independent rational matrices check composition, inverses and the four-step return.

Transport is continuous in the internal plane. A finite array introduces a boundary and a resolution limit. The first moment has a bounded linear gain on a fixed observation box, but its gain grows with the box. First-moment coupling also requires simultaneous access to an internal cross section. This is local along x only. We have no proposed physical realization or speed advantage. Ordinary arithmetic can predict the visible result using just a few moments.
