# The smallest number of continuous readings when one must be the product

Experimental · [Four copies](COPY_VIEWS.md) · [Three copies](role_limit.py) · [Independent evolution](mixed_copy.py) · [Direct reading](SHEAR_READERS.md)

**Three real numbers suffice, including the ordinary product. Two cannot do the job continuously near zero.** This counts scalars, not devices, fields or bits. A single packet might carry several scalars. We require recovery of both ordered real inputs on an open neighborhood of (0,0). Every output must depend continuously on the inputs.

## Where a second reading runs out of room

Restrict to ab=0. Four short rays start at (0,0) and the product is constant on all four. A second scalar must take different values at the center and all four endpoints. At least two endpoints lie on the same side of its central value. By continuity, both rays take every value between the center and the nearer endpoint on that side. So two different input pairs have identical readings. Even a discontinuous decoder cannot separate them.

The zero matters. When a is nonzero, a and ab suffice with division. On the integer square from −7 to 7 a single extra scalar a+15b also works if the observer can produce it. That encoding spends precision and range. Neither example solves the continuous four-ray problem.

## A single mixed copy replaces two squares

After [translation and shear](PACKET_VIEWS.md), read P=mean v and U=mean u as before. For a third receiver use the generator −mn x uv for a source of mass m and receiver of mass n at (x,y). One unit crossing sends

    u → u exp(−nx),   v → v exp(nx),   y → y+muv.

Both uv and x stay constant, so all pair contacts inside this reading commute. Summing nx to zero restores each source lobe. Starting with mean y zero gives T=mean uv. With zero initial covariance, zero initial means and known horizontal variance S>0 of the working blank,

    a = U,    b = (T−UP)/S.

An error in T alone is amplified by 1/S. The three readings must occur in separate bands. A centered receiver retains the scalar while the source returns. A displaced receiver still reports the scalar but leaves the source rescaled. The new generator and possible exponential stretches are costs of reducing [four simpler copies](COPY_VIEWS.md) to three.

The verifier chooses receiver offsets whose mass-weighted values are integer multiples of log 2 so the full-step changes are rational. It checks 625 pairs including both axes. A separate integration uses different offsets and tests a deliberately displaced receiver. No exponential unit or variance is forced by the number system.
