# Can the time of a reading reveal an arrangement?

Experimental theorem · [Separate gate model](COLLECTOR_TIME.md) · [Verifier](order_time.py) · [Control](direct_tree.py)

**For a fixed number of heavy particles, grouping them together gives the greatest probability of finishing by any deadline. Spreading them as evenly as possible gives the least.** Positions are measured in the binary tree, with sibling groups next to one another. The final counts are identical in the two cases.

Use a complete balanced tree. Write 1 for a slot that needs one independent rate-one exponential wait and 0 for an immediate one. Each gate begins an independent rate-one wait after both inputs arrive. Remove the common travel time. Write F(t) for the probability of finishing by t.

| Slots | Mean | Probability by t=3 |
| --- | ---: | ---: |
| 1100 | 11/3 | 0.41004 |
| 1010 | 15/4 | 0.38789 |
| 11110000 | 30169/5400 | 0.06832 |
| 10101010 | 59341/10368 | 0.05567 |

This concerns a distribution of repeated trials. An individual finish time cannot identify the arrangement.

## A gate as an operation on distributions

Independent children with distribution functions F,G both finish by t with probability F(t)G(t). Adding the gate wait transforms that product by

    Kf(t) = exp(−t) ∫₀ᵗ exp(s) f(s) ds.

For four slots, write L and H for the two leaf functions. Before the root wait, grouping gives K(L²) K(H²). Splitting gives K(LH)². Cauchy–Schwarz makes the first at least as large at every t. Applying K preserves the order.

## The fastest arrangement at every height

For a binary leaf assignment x write U(x) for its subtree distribution. Two properties hold simultaneously by induction for t>0.

1. If x≥y coordinatewise, U(x)/U(y) is nondecreasing in time. This holds at the leaves since H/L=1−exp(−t). For a parent, divide its two integrals. The ratio is a weighted average over [0,t] of the product of the child ratios. Extending the interval cannot lower this average.
2. With l the coordinatewise minimum of x,y and u their maximum, U(l)U(u)≥U(x)U(y). The leaf case is equality. At a parent let f denote the product of its two child distributions before the gate wait. By induction f_l f_u≥f_x f_y. Under density proportional to exp(s) f_l(s) on [0,t], the ratios f_x/f_l and f_y/f_l are nondecreasing. Their covariance is nonnegative, since the product of their two differences at any pair of points is nonnegative. Thus the average of f_u/f_l bounds the product of the averages of those two ratios. Clearing denominators proves the claim.

Optimize each child recursively. Mirror the second so its heavy prefix is at the opposite end. Replace these two assignments by their coordinatewise maximum and minimum. By property 2 this can only increase the parent distribution. The first child is now full or the second empty. Repack within each child by induction to obtain a single heavy prefix. Mirroring a complete subtree leaves its law unchanged.

## The slowest arrangement at every height

Write mⱼ(t) for the minimum distribution with j heavy leaves at a given height. These values obey mⱼ²≤mⱼ₋₁ mⱼ₊₁. At the leaves there is no interior index. Assuming this inequality, the ratios of successive entries increase, so a product with a fixed sum of indices is smallest when the indices differ by at most one. The next height therefore has minima

    n₂ⱼ = K(mⱼ²),     n₂ⱼ₊₁ = K(mⱼ mⱼ₊₁).

Cauchy–Schwarz gives the required inequality for odd indices. For even ones, bound mⱼ² by mⱼ times the square root of mⱼ₋₁ mⱼ₊₁ and use Cauchy–Schwarz again. This proves the induction and shows that recursively splitting evenly attains the minimum at every deadline. Neither argument requires a unique optimum.

The verifier uses rational coefficients of powers of t times decaying exponentials. A second method solves the race among unfinished gates directly and obtains the identical rational means on every placement through eight slots. The proofs use independent gates. Shared transport queues, variable path delays and correlated timing can change these comparisons.
