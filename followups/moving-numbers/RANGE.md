# How large can the grouping difference be?

Experimental · [Model](GROUPING.md) · [Aperture and budget](aperture_bounds.py) · [Separate checks](budget_check.py)

**An unrestricted test can exaggerate the differences visible in a finite device.** For nonnegative unit-area inputs the discrepancy of a local reading can span its whole range. With restricted launch positions or pulse width the largest possible discrepancy may be much smaller.

Let the reader take the mean of a bounded continuous weight W against the result. In the two groupings a triple of input coordinates (x,y,z) contributes at

    l = a²x+aby+bz,      r = ax+aby+b²z.

For a,b>0, except a=b=1, the two rows are linearly independent. Their equal nonzero middle coefficients force any proportionality factor to be one. Equality would require a=a² and b=b². Thus one can place l and r anywhere independently. Use unit-area boxes narrowing around x,y,z. By continuity their readings tend to W(l) and W(r). The supremum of the discrepancy is exactly sup W−inf W. This concerns a single fixed weight. The result uses arbitrarily broad travel ranges and fine pulses.

## Finite launch positions

Restrict all three profiles to [−R,R] and take |W|≤1 with slope bounded in magnitude by one, in the Lipschitz sense. Averaging the pointwise difference gives

    discrepancy ≤ min(2, R (|a²−a| + |b−b²|)).

This is sharp over the allowed readers. Concentrate the first and last profiles near the two endpoints chosen to maximize |l−r|, and narrow the middle one. Take W(t) to be t−(l+r)/2 clipped to [−1,1]. As the scales approach (1,1) the finite bound tends to zero, even though the unrestricted test can still distinguish them completely.

## Squared-amplitude budget

For a unit-area nonnegative density f supported in [−R,R], impose ∫f²≤E. For a freely traveling velocity profile on a unit linear string with matched strain, this integral is also its energy in normalized units. Other realizations need their own conversion.

The greatest possible center M=∫xf(x) dx is

    E < 1/(2R)                 infeasible
    1/(2R) ≤ E ≤ 2/(3R)        M = sqrt((E−1/(2R)) 2R³/3)
    E ≥ 2/(3R)                 M = R−4/(9E).

Subtract the uniform density and apply Cauchy–Schwarz to the integral against x. The middle line follows, with equality for f(x)=1/(2R)+cx where c is nonnegative and chosen to exhaust the budget. It first touches zero at the left end when E=2/(3R).

For higher budgets take h=4/(3E)≤2R. Use

    M ≤ R−h + ∫ max(0,x−R+h) f(x) dx
      ≤ R−h + sqrt(E h³/3) = R−h/3.

Equality holds for the triangular density 2 max(0,x−R+h)/h² on the interval. Reflection gives the negative extreme. Therefore the maximum distance between output centers for the two groupings, subject to this budget on each input, is exactly

    M (|a²−a| + |b−b²|).

This last formula concerns the centers. It is a different test from optimizing an arbitrary local reader. The budget measures preparation of the input wave. It omits detector energy, timing accuracy, and work to prepare another encounter.
