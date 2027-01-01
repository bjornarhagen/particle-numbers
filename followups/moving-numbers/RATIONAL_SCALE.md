# A clocked correction with no golden threshold

Experimental model · [Polynomial limit](BEST_CORRECTION.md) · [Reversibility](REVERSIBLE_SCALE.md) · [Closed form](rational_scale.py) · [Clock integration](scale_clock.py) · [Best sensitivity](MINIMAL_RECOIL.md)

**A single autonomous Hamiltonian can protect any prescribed positive input floor d in this model.** The golden boundary was specific to a quadratic map. A cubic generator acting for finite time gives a rational map, whose cost depends on how small a floor we demand.

## Correct both channels together

Take two momenta (n,z) encoding n/z and conjugate positions (q,r). During internal flow time use

    G=−(1−z)(nq+zr).

Then z′=z(1−z) and n′=n(1−z). For exposure log A with A>1, the result is

    (n,z) → A(n,z) / [1+(A−1)z].

The ratio stays fixed. At z=0 the map is also regular, though the represented ratio is unavailable. The conjugate coordinates transform by the inverse transpose of the momentum derivative. With m=1+(A−1)z, a=m/A and b=m²/A they become (aq, br+(A−1)na q). They stay zero on the prepared slice. Replacing A by 1/A inverts the transformation on its image.

After multiplying two incoming scales from [d,1], the raw scale is in [d²,1]. Monotonicity makes the exact condition for a corrected output in [d,1]

    A d² / [1+(A−1)d²] ≥ d,     equivalently A≥1+1/d     for 0<d<1.

At d=0.1 this needs A≥11. At unit scale that same A multiplies errors in r when q=0. The ratio remains exact only for exact arithmetic on the pair. Errors already in the ratio remain there.

## An autonomous realization

Supply one angular clock coordinate x of period one and its momentum p. Set k(x)=(log A)(1−cos(2πx)). Take the nonnegative Hamiltonian

    H=[p+k(x)G]²/2.

Start at x=0,p=1. The quantity p+kG is conserved, hence x advances at unit speed. G is also conserved. The other variables follow the G flow with rate k(x). After one lap its integral is log A. The clock angle and momentum return, since k is again zero. This is an ideal local clock acting on co-located canonical variables. It assumes a prepared direction, a given coupling profile and a read or handoff after one cycle. If left alone it applies the correction again.

This construction has a marginally stable clock speed and permits arbitrary clock momentum in the model. It makes no finite precision or dissipation guarantee. The peak coupling grows like log A. If a separate bound |z′/z|≤K applies in laboratory time, reaching d from d² already requires time at least log(1/d)/K. The [polynomial bound](BEST_CORRECTION.md) prices binary arithmetic layers. A finite flow of a polynomial vector field lies outside that model. The [sensitivity bound](MINIMAL_RECOIL.md) prices still another resource.

The checks invert 1,900 rational examples exactly and integrate all six variables through eight full clock orbits. The verifier also checks a zero-scale round trip using the formula without dividing by z. No claim of global completeness at negative scales is needed. These tests verify this local mechanism independently of how the two inputs are brought to it.
