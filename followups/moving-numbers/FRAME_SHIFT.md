# A shared unit does not guarantee a shared frame

Experimental control · [Common reader](COMMON_READER.md) · [Difference fit](HIDDEN_PLANE.md) · [Exact shift](frame_shift.py) · [Independent translation](frame_change.py)

**A relative shift of 0.001 can make two gates agree exactly in a fitted direction, with arithmetic defects below one millionth and a reading error close to 0.001.** The missing assumption is independent registration of the two coordinate systems. Agreement on the unit alone cannot supply it.

## Shift one device

Write coefficient vectors as polynomials in e, meaning a formal coordinate, with the constant polynomial 1 as the unit. Use law A with eᵐ=0. The [second law](COMMON_READER.md) originally used eᵐ=e. Now install its same rule in a different coordinate, using

    (e−s)ᵐ=e−s,      0<s<1.

This is a change of basis only for the second apparatus. Translate each input polynomial p to p(e+s), apply the old second law, then translate the output by −s. Both devices still agree on the identity and vector addition. Applying a common invertible coordinate change to both would preserve the existence of a common exact reading. Changing only one device can destroy it.

## A two-coordinate failure

For m=2 the shifted product of e with itself is −s(1+s)+(1+2s)e. The other basis products are unchanged. This table test permits outputs beyond the unit cube. To test entirely inside the cube use e/(1+2s) times e instead, giving the same direction by bilinearity. The [difference method](HIDDEN_PLANE.md) fits just one normalized candidate, evaluation at

    t=s(1+s)/(1+2s).

Indeed its value on the changed basis product is zero, as it is under A. By bilinearity the two products now agree in that view on **all** pairs. Yet both fail arithmetic by the same term. For inputs a+be and c+de, predicted product minus actual reading is bd t². On the unit cube the absolute defect is at most t². At s=1/1000 the false reading on e is 1001/1002000, about 0.000999. The defect is below 0.000001. Exact multiplicativity would reject this fitted direction. A tolerance test can accept it.

## In higher dimensions

Evaluation at s is exact for the shifted second law. Under A the bound from the [truncated coefficients](NEAR_READERS.md) is Σ from j=0 to m−2 of (m−1−j)s^(m+j). At m=12 and s=1/4 this is below one millionth. The same observer passes both local tests and reports one quarter at e. This example concerns approximate tests. It does not assert that a difference fit has exact rank m−1 in higher dimensions.

No exact common unital reading exists on the full algebra. A forces evaluation at zero, while zero is not a root of the shifted relation for 0<s<1. The independent test checks 216 translations against direct polynomial reduction. A translation parameter is not a norm bound on the table change. High coordinates can amplify it.

**Workflow consequence.** Before treating a surviving reading as privileged, verify that a change of internal rule kept the input and output frames aligned. Check a known nonconstant reference across the intervention, then audit the gates separately. In this one-parameter family the image of e fixes the shift. In an unrestricted linear change of basis, a full independent reference set is generally needed.
