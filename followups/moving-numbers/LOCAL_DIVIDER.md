# A local mechanical divider for a hidden number

Experimental model · [Two readings](PAIR_CONTACT.md) · [Finite-speed contacts](STRING_RETURN.md) · [Flow](local_divider.py) · [Return test](divider_return.py) · [Offset costs](PROBE_RECOIL.md)

**An oscillator trajectory can turn two calibrated readings into a usable third register.** At ordinary product zero a 16-element example sends seven to the probe. Multiplying a fresh two by that probe would give fourteen. The area measured along the path supplies the division. It needs a known range, preparation, a programmed coupling and timing.

## Prepare a concrete pair

Draw four independent fair signs i,j,k,l. Set u=i/2+j/4+k/16+l/4 and v=l+bu, using all sixteen combinations with equal mass. The ordinary average of v is zero. The two [source readings](PAIR_CONTACT.md) are

    D=mean u sin(πu)=cos(π/16) cos(π/4)/(2√2) ≈ 0.2451963,
    N=mean v sin(πu)=bD.

Conditioning on the other signs, the i terms cancel in every unweighted sine. The i-weighted term leaves a cosine divided by two. Replace any of these inputs with another preparation giving the same form and positive D. The receiver below uses no knowledge of the realized b or D.

## A detector with a fixed response

Load momenta (p₁,p₂)=(D,N) at positions (x,y)=(0,0). Prepare a probe (Q,P)=(0,0). For ω=0.1 take

    k(x)=30(x−1/2)²(3/2−x)²   on [1/2,3/2], zero elsewhere,
    H=[(p₁−k(x)yQ)² + p₂² + ω²(x²+y²)]/2.

The integral of k is one and by symmetry its first moment is one. Hamilton's equations keep Q fixed. With Q=0, x=D sin(ωt)/ω and y=N sin(ωt)/ω. The detector receives P′=k(x)y x′. Up to the first turning point it gains

    P=b ∫ from 0 to D/ω of x k(x) dx.

For D≥0.15 this equals b. The fixed observation time is 5π. A time integral without the factor x′ would depend on traversal speed. The program instead supplies a detector weighted by displacement. The path has slope b regardless of time, but the measurement only works if enough of that path lies inside the active region.

Writing h as x−1/2 clipped to [0,1], the cumulative fraction is 5h³−9h⁵+5h⁶. At D=0.1 only 27/64 arrives. A hidden seven now gives 2.953125. At D≤0.05 the motion gives zero even for a nonzero value. Lowering ω increases the working range at the cost of period and travel. With load errors e_N,e_D, |e_D|<D and D+e_D≥0.15, absolute error is bounded by (|e_N|+|b| |e_D|)/(D−|e_D|).

## Use the reading, then restore it

Pause the oscillator flow at the turn. On a fresh register with coordinate c and zero momentum, apply −c²P/2 for one unit. Its momentum gains cP and Q changes by −c²/2. Copy the momentum to a receiver with zero conjugate position using the product of the source momentum and the negative receiver position. Undo the first kick. The intermediate momentum and Q return to zero. Continue the original flow for 15π. The reverse crossing removes the probe signal exactly. The launch momenta return, ready to remove by inverse contacts.

At separated sites the earlier [string construction](STRING_RETURN.md) supplies one product of a left and a right observable per slot. The first two slots load D and N separately by pairing each with its own negative oscillator position, frozen at zero during loading. Each source then has zero net recoil before the next contact. The turn, fresh-register kick, local copy, inverse kick, remaining orbit and two inverse loads give nine slots in total if the oscillator and probe are on the right and both fresh registers are on the left. The local copy uses one reserved slot. This schedule assumes synchronization, frozen idle coordinates and the same echo conditions as the earlier contact. It is a composition of ideal maps.

The checks integrate the local differential equations and compose the contact maps. They do not simulate the string or provide a laboratory implementation. Reverse traversal only clears the probe under the prepared conditions. The [offset study](PROBE_RECOIL.md) tests the cost of violating them.
