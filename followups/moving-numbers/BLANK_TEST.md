# What can a finite calibration actually prove?

Experimental · [Motion classification](MOTION_LAWS.md) · [Hidden gain](blank_test.py) · [Grid control](blank_grid.py)

**A device can multiply perfectly on every input pair for any preselected finite list of blank shapes and still give a different answer on a new shape.** With a bound on curvature, a finite list can instead certify how far wrong an untested shape could be.

## A device that passes every test on the list

Use the internal plane (u,v) and two complete area-preserving flows. First change u by aG(v). Then change v by b times the new u. This is a modified [packet shear](PACKET_SHEAR.md). On any centered unit blank μ its vertical output is

    Kμ(a,b)=ab ∫G(v) dμ.

It always passes exchange and the repeated-input grouping test. A gain that depends on the initial blank remains possible. Even a linear term in G is invisible on every centered blank.

For n chosen blanks find a nonzero polynomial p in 1,v²,…,v^(2n) whose integral is zero on each blank. This homogeneous system has n equations in n+1 unknowns. Set G=1+p. Every calibration reports ab. Yet a symmetric pair of narrow lobes around ±v₀, where p(v₀)≠0, gives a different gain. Such a v₀ exists inside any nontrivial allowed vertical interval around zero. One can scale p by a nonzero small factor to keep G positive on the operating box. The obstruction persists for smooth densities. The test observes only ordinary readings.

For example, take marginal densities proportional to (1−v²/r²)² on |v|≤r, zero elsewhere, for radii 1/4, 1/2, 3/4. These concrete compact profiles are C¹. The normalized even moments are 15r^(2j)/[(2j+1)(2j+3)(2j+5)]. Pick p's coefficients so its mean at radius r equals

    (r²−1/16)(r²−1/4)(r²−9/16).

All three chosen shapes give gain one. At radius one the gain is 1339/1024, about 1.308. The exact fraction check constructs more examples up to ten profiles.

## A finite guarantee under a stated smoothness bound

Assume |G″|≤M on [−1,1]. Use a grid of spacing h=1/n. Test the point zero and every centered pair of grid sites −a and b with a,b positive. The weights are b/(a+b) and a/(a+b). Suppose each of the n²+1 unit-input readings lies within η of one. Then every centered distribution on this interval has

    |gain−1| ≤ η + M h²/8.

To prove this move each original v to the two adjacent grid sites with the linear weights preserving its mean. The expectation of G changes by at most M h²/8 by the linear interpolation remainder. The resulting centered distribution on grid sites is a mixture of the tested ones. Indeed remove the mass at zero. Pick a negative and a positive site, and subtract a centered pair until one site empties. The remaining measure still has zero first moment. Repetition exhausts it. The triangle inequality gives the bound. Multiply by |ab| for general driver inputs.

If point calibrations must use centered smooth lobes of radius ρ around each site, permit that extra room and assume the same derivative bound there. Taylor expansion gives an extra Mρ²/2 in the guarantee, because each lobe has zero offset mean. The horizontal distribution may be any centered shape. The sensor error and the maximum allowed calibration discrepancy must both be included in η.

## Why resolution still matters

Take G(v)=1+(1−cos(2πnv))/(2πn)². Its curvature is at most one. Every grid point and therefore every grid pair reports unit gain. A centered pair halfway to the first neighboring sites gives bias 1/(2π²n²). The order h² is unavoidable for these grid tests. The number 1/8 came from the interpolation remainder, while π here came from constructing a periodic control at the grid spacing.

The finite guarantee uses an independently justified curvature bound and the specified two-stage mechanism. It cannot be applied to arbitrary unknown motions just because a few preferred shapes worked. The next experiment should reserve untested shapes and timing offsets before choosing a calibration.
