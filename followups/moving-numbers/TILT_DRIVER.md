# A zero product that can drive a later operation with seven

Experimental · [Fourier criterion](SHEAR_READERS.md) · [Integrated contact](tilt_driver.py) · [Calibration controls](tilt_controls.py) · [Imbalance](LOBE_IMBALANCE.md)

**After 0 × 7 a fresh packet can leave with the value seven and drive the ordinary shear of a two to make fourteen.** The ordinary output still reads zero. The extra output needs its own calibrated interaction. A product-only device has no reason to emit this signal.

## Give the reader its own contact

Use the [three-line multiplier](RETURN_STREAM.md) with the calibrated working blank from the [direct reader](SHEAR_READERS.md). For horizontal offsets ±1/2 with equal weights take k=π. Let f(u)=(1−cos(ku))/u, extended smoothly at zero. Write (u,v) for a source element of mass m and (x,y) for a receiving element of mass n. Add a copy contact with generator −mn x v f(u). During one unit of action,

    u′=−nx f(u),     v′=nx v f′(u),     x′=0,     y′=m v f(u).

The derivative of v f(u) vanishes. All interactions in this reading commute because they use the same invariant on a shared source and only x on a shared target. For each source the cumulative flow parameter is the sum of nx over the receiver. A centered receiver makes that sum zero and restores the source. Each receiver lobe gains the mean of v f(u), which is b. These are [ordinary driver values](DRIVER_RECOIL.md) for a later operation. No division by the measured product or intermediate numerical reconstruction of b occurs.

For all three [necessary readings](ROLE_LIMIT.md), place the ordinary v, u and direct b copy lines at phases c=−0.19, 0 and 0.19. Use scaled positions cos(c)+2(θ−c). Each signed separation has derivative at least one, so the possible contact intervals have radius at most 0.0375. They are disjoint from each other and the incoming bands. Between the copies, the working source returns each time. The outgoing lanes must have distinct fixed couplings. The calculation below applies a later ideal shear to the packet. It does not solve the spatial routing of that later contact.

## Physical cost and controls

Since f(u) is the integral of sin(tu) from t=0 to k, its magnitude is at most |k| and |f′|≤k²/2. The motion exists for every finite action. A partial signed receiver moment r can multiply |v| by up to exp(|r|k²/2), reached at u=0 for positive r. A narrower reference blank needs a higher tuned frequency and can incur a much larger excursion. This is a cost even when the final state returns exactly.

The independently integrated contact uses a spread receiver with three unequal lobes. Across six input pairs the worst error in the copied number, later product or restored state falls from about 0.000011 at four steps per pair to below 2×10⁻¹⁰ at 64. A doubled frequency gives fourteen **instead of seven** on the first output of the direct reader, despite source restoration. A horizontally displaced receiver reads the invariant but changes the source. Altering the relative lobe weights has a [separate cost](LOBE_IMBALANCE.md).

This model places a nonlinear function and a frequency reference in the interaction. Storing both inputs in separate registers would also preserve their information. The point is to identify what the product cloud still contains and what it takes to access it.
