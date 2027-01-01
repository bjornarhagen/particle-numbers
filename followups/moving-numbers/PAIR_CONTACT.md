# Give the ratio a job before dividing

Experimental · [Smooth phase](SMOOTH_PHASE.md) · [Reciprocal gates](DRIVER_RECOIL.md) · [Contact code](pair_contact.py) · [Nested control](phase_nesting.py)

**A later device can decide which side of a threshold the hidden number lies on without computing a quotient.** The smooth phase construction supplies a pair (N,D)=(bD,D) with D positive. This comparison needs a calibrated reference and two contacts. It produces a signed difference. A separate sign detector is needed for a binary decision.

## Copy the two averages

Let F(u,v)=v f(u), G(u,v)=u f(u), with the calibrated cosine f of the [phase experiment](SMOOTH_PHASE.md). For a source element of mass n and a fresh target of mass m at (x,y), use the generator −mn x H, first for H=F and then on another target for H=G. The target gains nH in y. The source follows the Hamiltonian flow of H for signed time −mx. The quantity H stays fixed. Within a reading, all contacts commute. A target whose weighted horizontal mean is zero restores the source. Its vertical mean, initially zero, now equals the desired average. The two targets need not have point support. Use separate contact windows.

For H=G the source receives a vertical shift mx G′(u). For H=F the equations in q=mx are

    du/dq = −f(u),     dv/dq = v f′(u).

They have complete solutions since f and its derivative are bounded. For the sine with frequency π, tan(πu/2) is multiplied by exp(−πq) on each interval between zeros. The code uses a continuous choice of the change of angle and the corresponding scaling of v. Partial excursions can amplify vertical values by exp(π|q|). The numerical check uses a finite reference stock with exactly the same sine cancellation. The derivation also gives the integrated ideal for a continuous density. No claim is made here of a finite machine for each continuous element.

## Compare and uncompute

Start a third receiver at horizontal value t and zero vertical value. Use N as an upward driver, then D as an inverse shear driver. The resulting vertical value is

    N−tD = D(b−t).

The sign is correct throughout the positive-margin region. To reuse the work use the contacts in reverse order with inverse signs. Reading the sign, retaining a copy of the comparison and resetting any logic that acts on it are separate costs. If each input mean has error η, the comparison error is at most (1+|t|)η. Without dividing we still pay for the same narrow margin near D=0.

## Controls

The 75 discrete tests use nonzero target spreads. The derivative check uses 500 random points. In the nested control a first G lobe gives half a unit of temporary vertical recoil at u=1/2. The F target reports 2.5 instead of 2. The final G lobe restores the source exactly. Correct source recovery fails to certify the copy because the bracket {F,G}=−fG′ is generally nonzero. This is an ordering constraint inside an engineered contact law.

The [scale-pair study](SCALE_PAIR.md) examines how far the same idea carries ordinary arithmetic.
