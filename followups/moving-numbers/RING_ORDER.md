# A stronger drift comparison at every deadline

Experimental proof · [Extreme directions](RING_DEADLINE.md) · [Return resolvent](RING_BIAS.md) · [Verifier](ring_order.py) · [Control](ring_transfer.py)

On the n-site ring, n≥3, start the **relative** walk uniformly. Fix its total hop rate and the rate of reaction at gap zero. The probability of reacting before any t>0 increases strictly as the absolute bias increases from zero to one. This compares even two partially biased walks. Reflection lets us use nonnegative biases δ. Rescale the hop rate to one.

The [symmetric interval result of Geng and Markowsky](https://arxiv.org/abs/2408.00277) is a related comparison for exit times. The proof here averages over starting points and handles a finite reaction rate. We make no priority claim.

## First make zero absorbing

Let fₜ(i) be the chance of staying inside 1,…,n−1 up to time t from i. Extend it by zero on the integer line. Every nonempty positive superlevel set is an interval with center ≤n/2.

To see this, start with the interval indicator. Use small Euler steps

    f(i) ← r f(i)+p f(i+1)+q f(i−1)

with p=h(1+δ)/2, q=h(1−δ)/2, r=1−h, 0<h≤1/2. Truncate back to the interval after each step.

1. The sequence stays log-concave with interval support. The kernel satisfies r²≥pq. For a nonnegative sequence with interval support, decreasing adjacent ratios give nonnegative two-by-two minors of the matrix with entries f(i−j), and conversely the adjacent minors give log-concavity. Multiplication corresponds to convolution and preserves the minor inequalities by the two-by-two Cauchy–Binet formula. Truncation preserves them too.
2. The inequality f(i)≥f(n−i) for i≤n/2 persists. Decompose into positive layers of interval indicators. For a layer [a,b] centered at most n/2, the untruncated step has outside edge heights p,q and inside edge heights r+p,r+q, with ones in the interior. Its layers have centers at most (a+b)/2 because r≥p≥q. A singleton has heights p,r,q and works as well. Each layer thus obeys the reflection inequality, which is linear. Symmetric truncation preserves it.

Together these facts give the interval claim by induction and passage to the matrix exponential.

## Compare two nearby biases

Write S∞ for uniform survival including the launch point zero, which is already absorbed. Differentiate the finite matrix exponential by inserting its generator derivative at time u and integrating from 0 to t. The transposed generator is the reflected generator. With ordinary convolution on the integer line this gives

    n ∂δ S∞(t) = ½ ∫₀ᵗ [(fᵤ * fₜ₋ᵤ)(n+1) − (fᵤ * fₜ₋ᵤ)(n−1)] du.

Each convolution is a positive mixture of convolutions of interval indicators. Counting the overlap gives a symmetric trapezoid centered at the sum of the two centers, hence ≤n. The integrand is nonpositive.

For δ>0 and small positive u, fᵤ(1)−fᵤ(n−1)=δu+O(u²). Some layers are [1,b] with b≤n−2. Low positive layers at t−u span [1,n−1], by the positive chance of no hops. Their convolution has values b−1 and b at n+1 and n−1. This gives strict negativity over a positive interval of u.

## Restore the finite contact clock

Let Gⱼ(s) be the return resolvent for bias j, gⱼ=1/Gⱼ, and use a tilde for a time Laplace transform. From the [finite rate formula](RING_BIAS.md), the transform of the reaction time is κgⱼ/[ns(κ+gⱼ)] and at immediate absorption becomes gⱼ/(ns). Survival transforms are one minus the reaction-time transform, divided by s. Subtracting gives

    S̃κ,₁ − S̃κ,₂ = [κ/(κ+g₁)] [κ/(κ+g₂)] (S̃∞,₁ − S̃∞,₂).

Each factor is the transform of a reaction time starting at zero, with a positive density at every positive time from the no-hop paths alone. In time this convolves the absorbing difference with two positive distributions. Strict ordering survives.

This gives the visible order for like versus opposite particles at **any given** nonzero common bias magnitude, by adding their common remaining delay. An arbitrary change of the newborn motion is outside that conclusion. [A correlated launch](RING_START.md) can reverse it.
