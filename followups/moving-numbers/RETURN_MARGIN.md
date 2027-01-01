# How wide can a returning packet be?

Experimental · [Orbits](RETURN_ORBIT.md) · [Pair timings](return_margin.py) · [Boundary check](margin_roots.py)

**Work packets can have finite width, unequal speeds inside each packet and arbitrary correlations with their internal state.** A sufficient geometric condition separates even the earliest and latest parts of neighboring interactions. Outside it, the outward and returning operations can disagree about which contact happened first.

## A width and velocity budget

In the [periodic construction](RETURN_ORBIT.md) add ξ cos(t/H)+ζ sin(t/H) to each work element's position. This means a position error ξ and a velocity error ζ/H at launch. Assume ξ²+ζ²≤1/4 separately for each element. Each travels in its track's own harmonic well and stays within half a unit of the prescribed center. Use contact kernels supported on |r|≤1/2. No element needs a particular distribution of offsets.

Put S=H sin(t/H). For work tracks i,j the contact is confined to

    |S−(τᵢ+τⱼ)/2| ≤ 3/4.

The two packet offsets contribute at most one to the signed separation, and the kernel another half. The relative separation changes by two units per unit S in the central trajectory. On any common track the centers of these bands differ by at least two. The bands therefore have at least half a unit of clear space in S. They lie strictly between zero and H. For each pair of elements the signed separation is a single sinusoid minus the positive constant τᵢ+τⱼ. Its value at T=πH/2 is above the whole contact band and its values at 0 and 2T are below. Thus every element pair completes both crossings. It stays outside the band throughout the final half period.

Give the outgoing packet an initial offset of magnitude at most 1/4 and speed error at most 1/(8πH). Over the first period it too stays within half a unit. Its relative speed with any work element on the output track remains positive because the nominal rate is at least one and the total speed deviation is at most (1/2+1/(8π))/H. Its meeting lies within 1.5 time units of T by the nominal separation bound. There S≥H−1.5, well above the last work band. Each point of the output thus receives a complete reading before any return operations.

The proof uses the [reciprocal interactions](DRIVER_RECOIL.md). Inside a single contact band every source element's vertical coordinate and every target element's generator H_target are conserved, so simultaneous contributions can be integrated separately. Distinct bands that overlap in time act on disjoint tracks. This yields the same final state as a list of complete contacts, even for smooth densities. The absolute velocity tolerance decreases with H.

## What fails first?

For one multiplier put strengths 2 and 3 on tracks 0 and 1. Use a point blank on track 2. Change only the two input positions by −4 and +4. The shear now acts before translation on the outward trip. It goes first again on the return trip because the position perturbations change sign across the turning point. The output reads zero instead of six, and the working blank retains −6. These contacts are separate. The problem here is the order.

The program brackets each contact boundary numerically for 7,168 pairs of lobes in 32 signed programs. It checks disjoint bands on shared tracks and uses exact fractions for the internal changes. An independent formula checks 40,000 boundary positions, including tracks with much longer periods. The geometry is supplied. The [mechanical model](RETURN_ENERGY.md) checks whether such orbits can survive the contact forces.
