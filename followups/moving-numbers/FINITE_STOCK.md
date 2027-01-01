# Noise cost of the three-position probe

Experimental · [Exact test](ONE_STOCK.md) · [Local motion](BOUNDED_MOTION.md) · [Grid budget](finite_stock.py) · [Adversarial field](stock_noise.py)

**With a bound on curvature, the three-position test controls departures from an affine response at the square root of the error level.** The exponent is sharp for this test, even with access to every probe location. The check applies to one response function such as a velocity. Inferring it from trajectories adds a separate differentiation cost.

## A finite certificate

On the square [−R,R]² take a real twice continuously differentiable function g with Hessian operator norm at most M. Measure

    T(z) = [g(z)+2g(−z/2)+g(0)]/4 − g(0).

Use a square grid of spacing h=R/n with (2n+1)² nodes. Suppose |T|≤η on the nodes, including any measurement uncertainty. The Hessian of T has norm at most 3M/8. Linear interpolation on each coordinate costs at most its second derivative bound times h²/8. Adding the two contributions gives

    |T| ≤ e = η+3Mh²/32    everywhere.

Subtract the tangent affine function at zero, leaving d. Iterating d(z)=−2d(−z/2)+4T(z) for k steps and using Taylor's inequality on the final small argument gives

    |d(z)| ≤ 4e(2ᵏ−1)+M|z|²/(2·2ᵏ).

Take the smaller bound at the neighboring nonnegative integers around the continuous minimum. This is of order R√(Me) in the small-noise regime. For R=M=1 and η=10⁻⁶, 66,049 grid locations give a bound of about 0.01076. Using 16,785,409 locations brings it only to 0.00404. These are calculated budgets. The code evaluates the formula without simulating millions of preparations.

## A field hiding from every scale

Let M=1, R=1 and d>0 small. With z=(x,y) take

    g(z)=(d/28) x³/(|z|²+d²).

Writing D=|z|²+d², twice differentiating x³/D along any unit vector gives terms bounded by (6+12+2+8)/√D. Thus the Hessian bound holds. Replacing D by |z|² and extending by zero at the origin gives an odd, degree-one homogeneous function. Its T vanishes exactly. The two functions differ by at most d²/56 using |z|d/(|z|²+d²)≤1/2. Hence the smooth function passes **all** probes with η=3d²/224.

Yet any affine approximation has error of order at least d. Odd symmetrization removes its constant without increasing uniform error. For c=1/√2 the remaining linear function must vanish in the difference g(c,c)−c[g(1,0)+g(0,1)]. The magnitude for this g is d/[56√2(1+d²)]. Divide by 1+√2 to lower-bound its distance from every affine function. This gives the matching square-root obstruction. The audit samples the residual and checks the three-point discrepancy. The differentiations and inequalities give the continuous guarantee.

A richer preparation family can have different rates. This result does not by itself bound the error of a finished product or justify estimating a third derivative without a smoothness budget.
