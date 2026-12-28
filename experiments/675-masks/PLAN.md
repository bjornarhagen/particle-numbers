# 675 · Two visible zeros with a common partner

[156](../156-persist/) used two sines in a velocity.
Here use them in the field on [201](../201-movies/)'s free
ring. No damping or nonlinear force. This plan precedes new
measurements. The operation is now a coherent **sum**, then
one common wait. Read signed winding P throughout.

## Small challenge

Take A=.5+i s (2 sin x + sin 2x) for s=−1,+1 and the same
B=.5 at rest. Both input labels and the winding of the sum
should be zero. A and its opposite should have identical
brightness at every site, identical Fourier powers and the same
kinetic energy. At π/2 each odd harmonic acquires −i while
each even harmonic is unchanged. Expect the answer s.
At multiples of π expect zero. Reversing only the first
sine should keep the result. Removing it should give zero.
Removing the second sine should hit zero and make the
quarter-period winding undefined.

In controls.csv record

    second first offset step winding

for second=−1,1 then first=−1,0,1, offset=−1,0,1,
step=0…4. Use A=.5+i (2 first sin x + second sin 2x)
and t=step·π/2+offset/32. Require the nominal integer
even under these time errors and sampled minimum radius
above .15. Separately test the undefined control analytically.
Suppress the dispersion by using phase −jt on mode j instead
of −j²t. Expect that broken calculation to lose the split.

## How much information could a partner request?

Divide [0,π] into N equal slots, with fractional local
coordinate v and w=2π(3v²−2v³). In slot j put

    A = .5+i sⱼ sin w,        sⱼ ∈ {−1,+1}
    B = .5+i bⱼ(cos w−1),     bⱼ ∈ {0,1}.

At the antipode repeat A and conjugate B. Endpoints join
with zero first derivative. Supply the same partner to
both members of every paired trial. No adaptive pulses.

Predict that U(π/2)(A+B) has winding Σ sⱼ bⱼ and minimum
radius at least one. At multiples of π expect zero. At
3π/2 expect the first answer again. Every A has the
same brightness profile. With any single slot selectable by
the partner, a summary of A made before knowing B should need
N bits. If only the all-on partner is allowed, N+1 messages
should suffice and be necessary.

Use tests.csv with columns

    size signs mask launch quarter half third full

in increasing size N=1…5 then signs,mask=0…2ᴺ−1. Bit j
in signs encodes +1 when set and −1 otherwise. Bit j of mask
is bⱼ. Count windings at the five successive quarter periods.
Check directly from antipodal pairs in the driver. Independently
propagate finite Fourier interpolants and count winding by
ray crossings. Require all integers, including the numbers of
distinct response rows and all-on values, to agree exactly.
Also check a coarse sampling failure (slot endpoints only),
and that changing the direction of the odd phase reverses
the real displacement but preserves the total winding.
Derive a continuum timing and field error allowance. Charge
for the chosen profiles, preparation, energy, common clock
and spatial resolution. Do not infer faster computation
from a single scalar answer.
